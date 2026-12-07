#!/usr/bin/env python3
"""
detect_balanced_translocations.py

Identify balanced reciprocal translocations and balanced insertions
(both interchromosomal and intrachromosomal) from a Manta / DRAGEN SV VCF
using cluster-level analysis.

Approach (see docs/METHODS.md for full details):

  1. Read BND records: SVTYPE=BND, parsable VCFv4.2 BND ALT, both ends on
     primary contigs, an EVENT tag or a MATEID. With --pass-only, FILTER
     must be PASS/"." or consist only of --soft-bnd-flags tokens (MaxDepth).
  2. Initial clusters: by EVENT tag, else by the sorted (ID, MATEID) pair.
     Then a spatial union-find merges clusters on the SAME set of
     chromosomes whose BNDs lie within --cluster-window (1000 bp) of each
     other on a shared chromosome.
  3. Drop clusters with fewer than --min-bnd BNDs (default 4). Orphaned
     2-BND interchromosomal clusters may be re-paired as translocations
     with deletions (TWD) when --cnv-sv is given.
  4. Hard drop: any BND within --region-flank of an assembly gap or
     centromere. Soft flags (cluster kept): ENCODE blacklist, low k24
     mappability, segdup / simple-repeat / repeat endpoints, MaxDepth,
     asymmetric Manta JUNCTION_QUAL.
  5. CRAM annotation per BND (optional): mate chromosomes supported by
     >= --min-reads reads, split-read orientations, MAPQ-0 fraction.
  6. CRAM hard filter: drop the cluster if any BND has mates on a
     chromosome other than its own two (typically segdup/repeat artefacts).
  7. Classify by chromosome count (1 -> INTRACHROM, 2 -> INTERCHROM,
     >2 -> COMPLEX) and kind: INSERTION if BND_MAX_DIST (max per-chromosome
     spread) >= 50 bp, or (2-chromosome clusters) all BNDs share one local
     orientation, or one chromosome has zero spread with a single local
     orientation; otherwise TRANSLOCATION.

Usage:
  python detect_balanced_translocations.py input.vcf[.gz] \\
      [-o translocations.tsv] [--output-insertions insertions.tsv]
      [--pass-only] [--cram reads.cram --reference ref.fa]
      [--blacklist BED] [--gaps BED] [--centromeres BED]
      [--segdups BED] [--repeats BED] [--simple-repeats BED]
      [--mappability bigWig] [--cnv-sv cnv_sv.vcf.gz] [--report-stats]
"""

import argparse
import gzip
import math
import re
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Set, Tuple

try:
    import pysam
    PYSAM_AVAILABLE = True
except ImportError:
    PYSAM_AVAILABLE = False

try:
    import pyBigWig
    PYBIGWIG_AVAILABLE = True
except ImportError:
    PYBIGWIG_AVAILABLE = False


# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

ORIENTATIONS = ('FR', 'RF', 'FF', 'RR')
SOFT_CLIP = 4
INSERTION_THRESHOLD = 50  # BND_MAX_DIST >= this -> INSERTION

# Primary contigs only: chr1-22, chrX, chrY, chrM (with or without "chr" prefix).
# Anything with an underscore in the name (e.g. chr*_alt, chr*_random,
# chrUn_*_decoy) is non-primary and dropped by default.
PRIMARY_CHROM_RE = re.compile(r'^(chr)?(\d+|[XYM]|MT)$', re.IGNORECASE)


def is_primary_chrom(chrom: str) -> bool:
    return bool(PRIMARY_CHROM_RE.match(chrom))

# VCFv4.2 BND ALT forms
ALT_PATTERNS = [
    (re.compile(r'^[A-Za-z]+\[([^:]+):(\d+)\[$'), '+', '-'),  # s[p[
    (re.compile(r'^[A-Za-z]+\]([^:]+):(\d+)\]$'), '+', '+'),  # s]p]
    (re.compile(r'^\]([^:]+):(\d+)\][A-Za-z]+$'), '-', '+'),  # ]p]s
    (re.compile(r'^\[([^:]+):(\d+)\[[A-Za-z]+$'), '-', '-'),  # [p[s
]


def parse_alt(alt: str) -> Optional[Tuple[str, int, str, str]]:
    """Return (mate_chrom, mate_pos, local_orient, mate_orient) or None."""
    for regex, local_o, mate_o in ALT_PATTERNS:
        m = regex.match(alt)
        if m:
            return m.group(1), int(m.group(2)), local_o, mate_o
    return None


def parse_info(info_str: str) -> Dict[str, str]:
    info: Dict[str, str] = {}
    for token in info_str.split(';'):
        if not token:
            continue
        if '=' in token:
            k, v = token.split('=', 1)
            info[k] = v
        else:
            info[token] = ''
    return info


def event_key_from_info(info: Dict[str, str]) -> Optional[str]:
    return info.get('EVENT') or None


def mateid_pair_key(record_id: str, info: Dict[str, str]) -> Optional[str]:
    """
    Canonical key derived from a BND's MATEID: the sorted (id, mate_id) pair.
    Both BNDs of a junction get the same key. Returns None if MATEID absent.
    """
    mateid = info.get('MATEID', '').split(',')[0] if info.get('MATEID') else ''
    if not mateid:
        return None
    a, b = sorted([record_id, mateid])
    return f'MATE:{a}|{b}'


def initial_cluster_key(record_id: str, info: Dict[str, str]) -> Optional[str]:
    """
    Resolve initial cluster key:
      - EVENT tag (preferred, when emitted): groups all BNDs of a complex event
      - MATEID-pair canonical key (fallback): groups exactly the 2 mates of one
        junction. Spatial union-find downstream merges junction-pairs that
        belong to the same multi-junction event.
    Returns None only when neither EVENT nor MATEID is available.
    """
    ev = event_key_from_info(info)
    if ev:
        return f'EVENT:{ev}'
    return mateid_pair_key(record_id, info)


# ---------------------------------------------------------------------------
# Data classes
# ---------------------------------------------------------------------------

@dataclass
class CramAnnotation:
    sr_inward: int
    sr_outward: int
    sr_inward_ratio: Optional[float]
    unexpected_mate_chroms: bool
    mapq0_fraction: Optional[float]


@dataclass
class Breakend:
    chrom: str
    pos: int
    vid: str
    mate_chrom: str
    mate_pos: int
    local_orient: str
    mate_orient: str
    filter_str: str
    alt: str
    info: Dict[str, str]
    cluster_key: str
    cram: Optional[CramAnnotation] = None


@dataclass
class Cluster:
    """BND records grouped by EVENT tag or MATEID pair, after spatial merging."""
    key: str
    bnds: List[Breakend] = field(default_factory=list)

    @property
    def chroms(self) -> List[str]:
        """Distinct chromosomes covered by BND positions in this cluster."""
        return sorted({b.chrom for b in self.bnds})

    @property
    def positions_by_chrom(self) -> Dict[str, List[int]]:
        out: Dict[str, List[int]] = defaultdict(list)
        for b in self.bnds:
            out[b.chrom].append(b.pos)
        return out

    @property
    def bnd_max_dist(self) -> int:
        """max over chromosomes of (max(POS) - min(POS)) for that chromosome."""
        m = 0
        for positions in self.positions_by_chrom.values():
            d = max(positions) - min(positions)
            if d > m:
                m = d
        return m

    @property
    def per_chrom_dist(self) -> Dict[str, int]:
        return {c: max(p) - min(p) for c, p in self.positions_by_chrom.items()}

    @property
    def cram_flagged(self) -> bool:
        return any(b.cram and b.cram.unexpected_mate_chroms for b in self.bnds)

    @property
    def mean_sr_inward_ratio(self) -> Optional[float]:
        ratios = [b.cram.sr_inward_ratio for b in self.bnds
                  if b.cram and b.cram.sr_inward_ratio is not None]
        return sum(ratios) / len(ratios) if ratios else None

    @property
    def max_mapq0_fraction(self) -> Optional[float]:
        """Worst (highest) MAPQ-0 read fraction across this cluster's breakpoints."""
        fractions = [b.cram.mapq0_fraction for b in self.bnds
                      if b.cram and b.cram.mapq0_fraction is not None]
        return max(fractions) if fractions else None


# ---------------------------------------------------------------------------
# Classification
# ---------------------------------------------------------------------------

def classify_cluster(c: Cluster) -> str:
    n_chroms = len(c.chroms)
    is_insertion = c.bnd_max_dist >= INSERTION_THRESHOLD
    # A balanced reciprocal translocation requires two antiparallel junctions:
    # the two junctions connect chromosomes in opposite directions, so the BNDs
    # must carry mixed local orientations (some + and some -). If all BNDs share
    # the same local orientation, both junctions are parallel — the signature of a
    # mobile element insertion (MEI) or unidirectional insertion, not a reciprocal
    # translocation. Apply this correction only to 2-chromosome clusters that would
    # otherwise be called TRANSLOCATION (BND_MAX_DIST < threshold).
    if n_chroms == 2 and not is_insertion:
        local_orients = {b.local_orient for b in c.bnds}
        if len(local_orients) == 1:
            is_insertion = True
    # A balanced reciprocal translocation requires distinct breakpoints on BOTH
    # chromosomes (both junctions must join different positions on each side).
    # If any chromosome has per_chrom_dist == 0, all its BNDs are at the same
    # position — that chromosome is the insertion site, not a translocation partner.
    # Applies to complex insertions (e.g. dup-inv-dup) where BND_MAX_DIST is driven
    # by the donor chromosome alone and the recipient has delta=0.
    #
    # However, 0bp spread also occurs on a genuine reciprocal translocation when
    # one junction has near-zero microhomology: the two independent junction ends
    # just happen to land at the same base, not because that chromosome is an
    # insertion recipient site (confirmed real example: NA20764 t(2;19), DRAGEN
    # EVENT 23059, chr2 BNDs both at 86263976). Distinguish using local_orient of
    # the two BNDs on the zero-spread chromosome: a true dup-inv-dup recipient
    # site shows matching local_orient (consistent local topology), while two
    # independent junction-ends colliding by coincidence show mixed local_orient
    # (as in NA20764: +,-,+,-). Only fire when orientation matches the insertion
    # signature.
    if n_chroms == 2 and not is_insertion:
        for chrom, dist in c.per_chrom_dist.items():
            if dist == 0:
                orients_on_chrom = {b.local_orient for b in c.bnds if b.chrom == chrom}
                if len(orients_on_chrom) == 1:
                    is_insertion = True
                    break
    if n_chroms <= 1:
        topo = 'INTRACHROM'
    elif n_chroms == 2:
        topo = 'INTERCHROM'
    else:
        topo = 'COMPLEX'  # >2 chromosomes (rare; complex rearrangement)
    kind = 'INSERTION' if is_insertion else 'TRANSLOCATION'
    return f'{topo}_{kind}'


# ---------------------------------------------------------------------------
# I/O
# ---------------------------------------------------------------------------

def open_vcf(path: str):
    if path == '-':
        return sys.stdin
    if path.endswith(('.gz', '.bgz')):
        return gzip.open(path, 'rt', encoding='latin-1')
    return open(path, 'r', encoding='latin-1')


def read_breakends(path: str, pass_only: bool,
                   include_alt_contigs: bool,
                   soft_bnd_flag_set: Optional[Set[str]] = None) -> Tuple[List[Breakend], int, int]:
    """Return (kept_breakends, n_dropped_no_clusterkey, n_dropped_non_primary)."""
    bnds: List[Breakend] = []
    n_no_key = 0
    n_non_primary = 0
    with open_vcf(path) as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 8:
                continue
            chrom, pos, vid, _ref, alt, _qual, filt, info_str = fields[:8]
            info = parse_info(info_str)
            if info.get('SVTYPE') != 'BND':
                continue
            if pass_only and filt not in ('PASS', '.'):
                # Allow through BNDs whose FILTER tokens are all in the soft-flag
                # set (e.g. MaxDepth-only BNDs are kept and flagged MAX_DEPTH_END).
                filt_tokens = set(filt.split(';')) - {'PASS', '.', ''}
                if not (soft_bnd_flag_set and filt_tokens <= soft_bnd_flag_set):
                    continue
            parsed = parse_alt(alt)
            if parsed is None:
                continue
            mate_chrom, mate_pos, local_o, mate_o = parsed
            # Primary-contig filter: drop BNDs touching alt/decoy/random/Un_
            # contigs unless explicitly opted in. Both endpoints must be primary
            # since either side on an alt contig usually indicates a paralog
            # alignment artefact.
            if not include_alt_contigs:
                if not (is_primary_chrom(chrom) and is_primary_chrom(mate_chrom)):
                    n_non_primary += 1
                    continue
            ck = initial_cluster_key(vid, info)
            if ck is None:
                n_no_key += 1
                continue
            bnds.append(Breakend(
                chrom=chrom, pos=int(pos), vid=vid,
                mate_chrom=mate_chrom, mate_pos=mate_pos,
                local_orient=local_o, mate_orient=mate_o,
                filter_str=filt, alt=alt, info=info,
                cluster_key=ck,
            ))
    return bnds, n_no_key, n_non_primary


def group_into_clusters(bnds: List[Breakend]) -> Dict[str, Cluster]:
    out: Dict[str, Cluster] = {}
    for b in bnds:
        c = out.get(b.cluster_key)
        if c is None:
            c = Cluster(key=b.cluster_key)
            out[b.cluster_key] = c
        c.bnds.append(b)
    return out


# ---------------------------------------------------------------------------
# Spatial union-find merge (caller-agnostic; bridges EVENT-tagged and
# MATEID-only clusters of the same biological event)
# ---------------------------------------------------------------------------

class _UF:
    def __init__(self, keys):
        self.parent = {k: k for k in keys}

    def find(self, x):
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, x, y):
        rx, ry = self.find(x), self.find(y)
        if rx != ry:
            self.parent[rx] = ry


def _chrom_pair_key(c: Cluster) -> Tuple[str, ...]:
    """Sorted tuple of distinct chromosomes the cluster's BNDs touch."""
    return tuple(sorted({b.chrom for b in c.bnds}))


def _close_on_chrom(ci: Cluster, cj: Cluster, chrom: str, window: int) -> bool:
    """True if some BND of ci on chrom is within window of some BND of cj on chrom."""
    pi = sorted(b.pos for b in ci.bnds if b.chrom == chrom)
    pj = sorted(b.pos for b in cj.bnds if b.chrom == chrom)
    if not pi or not pj:
        return False
    # Two-pointer min-distance over sorted lists.
    i = j = 0
    while i < len(pi) and j < len(pj):
        if abs(pi[i] - pj[j]) <= window:
            return True
        if pi[i] < pj[j]:
            i += 1
        else:
            j += 1
    return False


def spatial_merge_clusters(
    clusters: Dict[str, Cluster], cluster_window: int
) -> Dict[str, Cluster]:
    """
    Union-find merge of clusters that share a chrom_pair AND have BNDs within
    cluster_window on at least one chromosome of that pair.

    Rationale:
      Balanced translocation: BNDs cluster tightly on BOTH chromosomes ->
        any pair of junctions trivially merges.
      Balanced insertion: BNDs cluster tightly at the INSERTION SITE on one
        chromosome but spread across the donor segment on the other ->
        proximity on the insertion-site chromosome is sufficient.
      Unrelated nearby events on the same chrom_pair: BNDs spread on both
        chromosomes and far apart on each -> stay separate.
    """
    keys = list(clusters.keys())
    uf = _UF(keys)

    # Bin clusters by chrom_pair so we only compare clusters that share one.
    by_pair: Dict[Tuple[str, ...], List[str]] = defaultdict(list)
    for k, c in clusters.items():
        by_pair[_chrom_pair_key(c)].append(k)

    for pair, keys_in_pair in by_pair.items():
        if len(keys_in_pair) < 2:
            continue
        # For interchromosomal (2 chroms): merge if close on either chrom.
        # For intrachromosomal (1 chrom):  merge if close on that chrom.
        for i in range(len(keys_in_pair)):
            ci = clusters[keys_in_pair[i]]
            for j in range(i + 1, len(keys_in_pair)):
                cj = clusters[keys_in_pair[j]]
                if any(_close_on_chrom(ci, cj, ch, cluster_window) for ch in pair):
                    uf.union(keys_in_pair[i], keys_in_pair[j])

    # Rebuild clusters by representative.
    merged: Dict[str, Cluster] = {}
    for k, c in clusters.items():
        rep = uf.find(k)
        m = merged.get(rep)
        if m is None:
            m = Cluster(key=rep)
            merged[rep] = m
        m.bnds.extend(c.bnds)
    return merged


# ---------------------------------------------------------------------------
# Region-difficulty filtering (cluster-level OR)
# ---------------------------------------------------------------------------

def _open_maybe_gz(path: str):
    return gzip.open(path, 'rt', encoding='latin-1') if path.endswith(('.gz', '.bgz')) else open(path, 'r', encoding='latin-1')


def load_bed_regions(path: str) -> Dict[str, List[Tuple[int, int]]]:
    regions: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    with _open_maybe_gz(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line[0] in ('#', 't', 'b'):
                continue
            f = line.split('\t')
            if len(f) < 3:
                continue
            regions[f[0]].append((int(f[1]), int(f[2])))
    return {c: sorted(ivs) for c, ivs in regions.items()}


def overlaps_bed(
    regions: Dict[str, List[Tuple[int, int]]], chrom: str, pos: int, flank: int
) -> bool:
    qs, qe = pos - flank, pos + flank
    for s, e in regions.get(chrom, []):
        if s > qe:
            break
        if e >= qs:
            return True
    return False


def fraction_low_mappability(
    bw, chrom: str, pos: int, flank: int, threshold: float
) -> Optional[float]:
    start = max(0, pos - flank - 1)
    end = pos + flank
    try:
        if chrom not in bw.chroms():
            return None
        vals = bw.values(chrom, start, end)
        if not vals:
            return None
        n_low = sum(1 for v in vals if v is None or math.isnan(v) or v < threshold)
        return n_low / len(vals)
    except Exception:
        return None


def cluster_in_bed_region(
    c: Cluster,
    bed_region_list: List[Dict[str, List[Tuple[int, int]]]],
    flank: int,
) -> bool:
    """True if any BND in the cluster overlaps a BED-defined difficult region (hard filter)."""
    for b in c.bnds:
        if any(overlaps_bed(r, b.chrom, b.pos, flank) for r in bed_region_list):
            return True
    return False


def flag_zero_mapq_bnds(clusters: Dict[str, 'Cluster']) -> int:
    """Soft flag: append ZERO_MAPQ_READS to BNDs with at least one MAPQ-0
    read in their breakpoint window (requires CRAM annotation). Indicates
    the breakpoint locus has some multi-mapping reads; mapq0_fraction in the
    output gives the proportion for further triage. Cluster is kept — CRAM
    validation (unexpected mate chroms) is the authoritative hard filter.
    Returns the number of BNDs flagged.
    """
    n = 0
    for c in clusters.values():
        for b in c.bnds:
            if not b.cram or not b.cram.mapq0_fraction:
                continue
            if 'ZERO_MAPQ_READS' in b.filter_str:
                continue
            if b.filter_str in ('PASS', '.', ''):
                b.filter_str = 'ZERO_MAPQ_READS'
            else:
                b.filter_str += ';ZERO_MAPQ_READS'
            n += 1
    return n


def flag_blacklist_bnds(
    clusters: Dict[str, 'Cluster'],
    blacklist_regions: Dict[str, List[Tuple[int, int]]],
    flank: int,
) -> int:
    """Soft flag: append BLACKLIST_REGION to BNDs overlapping the ENCODE blacklist.
    Cluster is kept — CRAM validation is the authoritative hard filter.  The
    blacklist includes High Signal Regions (e.g. IGH at chr14q32) where real
    translocations occur; hard-dropping on blacklist alone would miss them.
    Returns the number of clusters with ≥1 flagged BND.
    """
    n = 0
    for c in clusters.values():
        any_flagged = False
        for b in c.bnds:
            if overlaps_bed(blacklist_regions, b.chrom, b.pos, flank):
                if 'BLACKLIST_REGION' not in b.filter_str:
                    if b.filter_str in ('PASS', '.', ''):
                        b.filter_str = 'BLACKLIST_REGION'
                    else:
                        b.filter_str += ';BLACKLIST_REGION'
                any_flagged = True
        if any_flagged:
            n += 1
    return n


def flag_repeat_driven_endpoints(
    c: Cluster,
    segdup_regions: Optional[Dict[str, List[Tuple[int, int]]]],
    repeat_regions: Optional[Dict[str, List[Tuple[int, int]]]],
    flank: int,
    simple_repeat_regions: Optional[Dict[str, List[Tuple[int, int]]]] = None,
) -> Optional[str]:
    """
    Soft repeat-region flag: annotate all BNDs in a cluster when either or
    both chromosomal endpoints overlap repeat-class regions.

    Each endpoint is classified independently (priority order S > T > R):
      'S' — overlaps a segdup interval (unconditional)
      'T' — overlaps a simple-repeat / low-complexity interval (unconditional;
            short reads at simple repeat boundaries generate chimeric
            alignments even when k24 mappability appears high)
      'R' — overlaps a transposon/TE interval AND has LOW_MAPPABILITY;
            high-mappability TE breakpoints are treated as clean because
            reads map uniquely there and the repeat is not a FP risk
      None — neither (or TE-only with high mappability)

    Flags applied:
      BOTH_ENDS_SEGDUP        — both ends 'S'
      BOTH_ENDS_SIMPLE_REPEAT — both ends 'T'
      BOTH_ENDS_REPEAT        — both ends 'R'
      SEGDUP_REPEAT           — any mixed two-end case (S+T, S+R, T+R)
      ONE_END_SEGDUP          — one end 'S', other end clean;
                                HIGH_MAPQ_ANCHOR is also appended
      ONE_END_SIMPLE_REPEAT   — one end 'T', other end clean;
                                HIGH_MAPQ_ANCHOR is also appended
      HIGH_MAPQ_ANCHOR        — one end 'R', other end clean (LOW_MAPPABILITY
                                marks the problem end; this flag marks the
                                reliable anchor); also co-emitted with
                                ONE_END_SEGDUP / ONE_END_SIMPLE_REPEAT

    For interchromosomal clusters (>= 2 chroms): each chromosome is one
    endpoint, taking the first two chromosomes in set-iteration order (not
    sorted; this only matters for COMPLEX_* clusters with 3+ chromosomes).
    For intrachromosomal clusters (1 chrom): the lowest- and highest-position
    BNDs are the two endpoints.

    Returns the flag string applied, or None if neither endpoint qualifies.
    """
    def _end_class(end_bnds: List[Breakend]) -> Optional[str]:
        if segdup_regions and any(
            overlaps_bed(segdup_regions, b.chrom, b.pos, flank) for b in end_bnds
        ):
            return 'S'
        # Simple repeats and low-complexity regions: unconditional FP drivers ('T').
        # Distinct from segdup ('S') so the flag name reflects the actual cause.
        if simple_repeat_regions and any(
            overlaps_bed(simple_repeat_regions, b.chrom, b.pos, flank) for b in end_bnds
        ):
            return 'T'
        # TE repeats (LINE/SINE/LTR/DNA) are only a FP risk when reads don't map
        # uniquely there. High-mappability TE breakpoints are treated as clean.
        if repeat_regions and any(
            overlaps_bed(repeat_regions, b.chrom, b.pos, flank) for b in end_bnds
        ):
            if any('LOW_MAPPABILITY' in b.filter_str for b in end_bnds):
                return 'R'
        return None

    chroms = list({b.chrom for b in c.bnds})
    if len(chroms) >= 2:
        by_chrom: Dict[str, List[Breakend]] = defaultdict(list)
        for b in c.bnds:
            by_chrom[b.chrom].append(b)
        end_classes = [_end_class(by_chrom[ch]) for ch in chroms[:2]]
    else:
        sorted_bnds = sorted(c.bnds, key=lambda b: b.pos)
        end_classes = [_end_class([sorted_bnds[0]]), _end_class([sorted_bnds[-1]])]

    ea, eb = end_classes[0], end_classes[1]
    if ea is None and eb is None:
        return None

    if ea == 'S' and eb == 'S':
        flag = 'BOTH_ENDS_SEGDUP'
    elif ea == 'T' and eb == 'T':
        flag = 'BOTH_ENDS_SIMPLE_REPEAT'
    elif ea == 'R' and eb == 'R':
        flag = 'BOTH_ENDS_REPEAT'
    elif ea is not None and eb is not None:
        flag = 'SEGDUP_REPEAT'  # any mixed 2-end case (S+T, S+R, T+R, etc.)
    elif ea == 'S' or eb == 'S':
        flag = 'ONE_END_SEGDUP'
    elif ea == 'T' or eb == 'T':
        flag = 'ONE_END_SIMPLE_REPEAT'
    else:
        flag = 'HIGH_MAPQ_ANCHOR'

    for b in c.bnds:
        if b.filter_str in ('PASS', '.', ''):
            b.filter_str = flag
        elif flag not in b.filter_str:
            b.filter_str = b.filter_str + ';' + flag

    # When exactly one end is problematic and the other is clean, also mark
    # HIGH_MAPQ_ANCHOR so the reliable anchor end is visible in the filter string.
    if flag in ('ONE_END_SEGDUP', 'ONE_END_SIMPLE_REPEAT'):
        for b in c.bnds:
            if 'HIGH_MAPQ_ANCHOR' not in b.filter_str:
                b.filter_str = b.filter_str + ';HIGH_MAPQ_ANCHOR'

    return flag


def flag_both_ends_low_mappability(c: Cluster) -> bool:
    """
    If every chromosomal endpoint already carries LOW_MAPPABILITY (set by
    flag_low_mappability_bnds), promote this to a cluster-level
    BOTH_ENDS_LOW_MAPPABILITY flag on all BNDs. Must be called after
    flag_low_mappability_bnds. Returns True if the flag was applied.

    Distinct from BOTH_ENDS_REPEAT (which requires repeat-masker annotation):
    some AT-rich or non-annotated low-complexity regions are missed by
    repeatmasker but still have uniformly low k-mer mappability. When both
    ends show this pattern the call has no reliable anchor and is a strong
    FP indicator.
    """
    chroms = list({b.chrom for b in c.bnds})
    if len(chroms) >= 2:
        by_chrom: Dict[str, List[Breakend]] = defaultdict(list)
        for b in c.bnds:
            by_chrom[b.chrom].append(b)
        endpoints = [by_chrom[ch] for ch in chroms[:2]]
    else:
        sorted_bnds = sorted(c.bnds, key=lambda b: b.pos)
        endpoints = [[sorted_bnds[0]], [sorted_bnds[-1]]]

    if not all(any('LOW_MAPPABILITY' in b.filter_str for b in ep) for ep in endpoints):
        return False

    flag = 'BOTH_ENDS_LOW_MAPPABILITY'
    for b in c.bnds:
        if b.filter_str in ('PASS', '.', ''):
            b.filter_str = flag
        elif flag not in b.filter_str:
            b.filter_str = b.filter_str + ';' + flag
    return True


def flag_low_mappability_bnds(
    c: Cluster,
    bw,
    flank: int,
    min_map: float,
    max_low_fraction: float,
) -> int:
    """
    Soft mappability filter: annotate BNDs in low-mappability windows with
    LOW_MAPPABILITY in their filter_str. Returns the number of BNDs flagged.

    Unlike BED-based hard filtering, this does NOT drop the cluster. CRAM
    validation (steps 5-6) is the authoritative discriminator: real
    translocations at Alu/SINE breakpoints pass CRAM; repeat-driven FPs
    with no genuine chimeric read support do not.
    The k24 Umap track is too conservative for 150 bp WGS reads — breakpoints
    that are non-unique as 24-mers are routinely unique to 150-mer reads.
    """
    n_flagged = 0
    for b in c.bnds:
        frac = fraction_low_mappability(bw, b.chrom, b.pos, flank, min_map)
        if frac is not None and frac > max_low_fraction:
            existing = b.filter_str
            if existing in ('PASS', '.', ''):
                b.filter_str = 'LOW_MAPPABILITY'
            elif 'LOW_MAPPABILITY' not in existing:
                b.filter_str = existing + ';LOW_MAPPABILITY'
            n_flagged += 1
    return n_flagged


# ---------------------------------------------------------------------------
# Junction-quality asymmetry filter
# ---------------------------------------------------------------------------

def flag_asymmetric_junction_qual(c: Cluster, min_ratio: float) -> bool:
    """
    Soft flag for clusters where one junction is much more poorly assembled
    than the other, as measured by Manta's JUNCTION_QUAL INFO field.

    For a genuine balanced translocation both junctions should have comparable
    assembly quality (ratio ≈ 1.0). A repeat-sequence insertion will have one
    junction near the assembly floor (the repeat donor end cannot be uniquely
    assembled) while the clean recipient junction is well-supported — producing
    a ratio close to 0.

    Returns True if the cluster was flagged, False otherwise (including when
    fewer than two distinct JUNCTION_QUAL values are present, e.g. DRAGEN BNDs
    that lack the EVENT tag and therefore do not carry this field).
    """
    jq_vals = []
    for b in c.bnds:
        jq = b.info.get('JUNCTION_QUAL')
        if jq is not None:
            try:
                jq_vals.append(int(jq))
            except ValueError:
                pass
    if len(jq_vals) < 2:
        return False
    lo, hi = min(jq_vals), max(jq_vals)
    if hi == 0:
        return False
    if lo / hi >= min_ratio:
        return False
    for b in c.bnds:
        if 'LOW_JUNCTION_QUAL' not in b.filter_str:
            if b.filter_str in ('PASS', '.', ''):
                b.filter_str = 'LOW_JUNCTION_QUAL'
            else:
                b.filter_str = b.filter_str + ';LOW_JUNCTION_QUAL'
    return True


# ---------------------------------------------------------------------------
# Soft flag: tolerated non-PASS FILTER values (e.g. MaxDepth at IGH)
# ---------------------------------------------------------------------------

def flag_soft_bnd_filters(clusters: Dict[str, 'Cluster'], soft_set: Set[str]) -> int:
    """Add MAX_DEPTH_END to every BND whose VCF FILTER contains a tolerated
    non-PASS value (e.g. MaxDepth).  The BND was already kept in read_breakends
    as an exception to --pass-only; this step replaces its raw FILTER token with
    a standardised soft flag consistent with the rest of the flag vocabulary.

    Returns the number of clusters that contain ≥1 such BND.
    """
    n_clusters = 0
    for c in clusters.values():
        any_flagged = False
        for b in c.bnds:
            filt_tokens = set(b.filter_str.split(';')) - {'PASS', '.', ''}
            if filt_tokens & soft_set:
                if 'MAX_DEPTH_END' not in b.filter_str:
                    if b.filter_str in ('PASS', '.', ''):
                        b.filter_str = 'MAX_DEPTH_END'
                    else:
                        b.filter_str += ';MAX_DEPTH_END'
                any_flagged = True
        if any_flagged:
            n_clusters += 1
    return n_clusters


# ---------------------------------------------------------------------------
# CRAM annotation (per breakend) — single-pass fetch
# ---------------------------------------------------------------------------

def annotate_breakend_cram(
    bnd: Breakend, cram, window: int, min_mapq: int, min_reads: int, clip_tol: int,
    min_unexpected_fraction: float = 0.0,
) -> CramAnnotation:
    """Annotate one breakend with a single cram.fetch() pass.

    Three metrics are accumulated in one traversal of the breakpoint window:
      - mate-chrom counters (unexpected-chrom FP filter)
      - split-read inward/outward orientation counts
      - MAPQ-0 fraction (multi-mapping indicator)

    MAPQ-0 counting uses all primary reads (no mate-unmapped or min_mapq gate)
    so that the fraction reflects the true mapping quality distribution at the
    locus, independent of the caller's MAPQ threshold.
    """
    chrom, pos = bnd.chrom, bnd.pos
    bp0 = pos - 1
    start = max(0, pos - window - 1)
    end = pos + window

    raw_mate: Dict[str, Counter] = {}
    total = 0
    mapq0 = 0
    sr_outward = sr_inward = 0

    try:
        for read in cram.fetch(chrom, start, end):
            if (read.is_unmapped or read.is_duplicate or read.is_secondary
                    or read.is_supplementary or read.is_qcfail):
                continue

            # MAPQ-0 fraction: count all primary reads before any MAPQ gate.
            total += 1
            if read.mapping_quality == 0:
                mapq0 += 1

            if read.mapping_quality < min_mapq:
                continue

            # Mate-chrom collection (requires mapped mate).
            if not read.mate_is_unmapped:
                mate_ref = read.next_reference_name
                if mate_ref and mate_ref != '*':
                    mate_ref = mate_ref.upper()
                    if mate_ref not in raw_mate:
                        raw_mate[mate_ref] = Counter({o: 0 for o in ORIENTATIONS})
                    fwd = not read.is_reverse
                    mfwd = not read.mate_is_reverse
                    if fwd and not mfwd:
                        orient = 'FR'
                    elif not fwd and mfwd:
                        orient = 'RF'
                    elif fwd and mfwd:
                        orient = 'FF'
                    else:
                        orient = 'RR'
                    raw_mate[mate_ref][orient] += 1

            # Split-read orientation.
            if not read.cigartuples:
                continue
            has_left = read.cigartuples[0][0] == SOFT_CLIP
            has_right = read.cigartuples[-1][0] == SOFT_CLIP
            if not has_left and not has_right:
                continue
            read_mid = (read.reference_start + read.reference_end) / 2

            if has_right:
                rj = read.reference_end - 1
                near = abs(rj - bp0) <= clip_tol
                if read_mid < bp0:
                    sr_outward += 1 if near else 0
                    sr_inward += 0 if near else 1
                else:
                    sr_inward += 1 if near else 0
                    sr_outward += 0 if near else 1

            if has_left:
                lj = read.reference_start
                near = abs(lj - bp0) <= clip_tol
                if read_mid > bp0:
                    sr_outward += 1 if near else 0
                    sr_inward += 0 if near else 1
                else:
                    sr_inward += 1 if near else 0
                    sr_outward += 0 if near else 1

    except (ValueError, KeyError):
        pass

    mate_info = {
        c: cnt for c, cnt in raw_mate.items()
        if sum(cnt.values()) >= min_reads
        and (total == 0 or min_unexpected_fraction <= 0.0
             or sum(cnt.values()) / total >= min_unexpected_fraction)
    }
    expected = {bnd.chrom.upper(), bnd.mate_chrom.upper()}
    unexpected = bool(set(mate_info) - expected)

    sr_total = sr_outward + sr_inward
    ratio = sr_inward / sr_total if sr_total > 0 else None
    mapq0_frac = mapq0 / total if total > 0 else None

    return CramAnnotation(
        sr_inward=sr_inward, sr_outward=sr_outward,
        sr_inward_ratio=ratio, unexpected_mate_chroms=unexpected,
        mapq0_fraction=mapq0_frac,
    )


# ---------------------------------------------------------------------------
# Translocation-with-deletion (TWD) detection
#
# DRAGEN sometimes reports one balanced translocation as two separate 2-BND
# clusters instead of one 4-BND cluster, when each side of the translocation
# carries a small deletion at the breakpoint: the two junctions end up too
# far apart spatially to share an EVENT tag or be merged by the spatial
# union-find (spatial_merge_clusters). Because those clusters have only 2
# BNDs each, they are dropped by the --min-bnd cutoff before ever reaching
# classify_cluster(). This section re-examines exactly those dropped 2-BND
# interchromosomal clusters and pairs them back together when independently
# confirmed by CNV deletion calls on both sides.
# ---------------------------------------------------------------------------

@dataclass
class CnvDeletion:
    chrom: str
    start: int
    end: int
    vid: str
    filter_str: str
    svtype: str  # 'CNV' (DRAGEN depth-based CNV caller) or 'DEL' (Manta, CNVpytor, etc.)


def read_cnv_sv_deletions(path: str, include_filtered: bool = True) -> List[CnvDeletion]:
    """
    Parse a CNV/SV VCF for deletion records used to confirm TWD pairs.
    Accepts SVTYPE=CNV with ALT=<DEL> (DRAGEN's depth-based CNV caller) or
    plain SVTYPE=DEL (Manta, CNVpytor, and most other SV/CNV callers).
    include_filtered keeps non-PASS records by default: the depth signal
    remains valid even below a caller's minimum reportable-size threshold.
    """
    dels: List[CnvDeletion] = []
    with open_vcf(path) as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 8:
                continue
            chrom, pos, vid, _ref, alt, _qual, filt, info_str = fields[:8]
            if not is_primary_chrom(chrom):
                continue
            if not include_filtered and filt not in ('PASS', '.'):
                continue
            info = parse_info(info_str)
            svtype = info.get('SVTYPE', '')
            if svtype == 'CNV' and alt != '<DEL>':
                continue
            if svtype not in ('CNV', 'DEL'):
                continue
            end = int(info.get('END', pos))
            dels.append(CnvDeletion(
                chrom=chrom, start=int(pos), end=end,
                vid=vid, filter_str=filt, svtype=svtype,
            ))
    return dels


# Orientation pairs that indicate a translocation-with-deletion topology.
# Junction 1 keeps the left side of BOTH chromosomes (+/+) and junction 2
# keeps the right side of BOTH chromosomes (-/-), or vice versa — the
# deleted segments sit between the two junction positions on each chromosome.
#
# NOT included: (+/-) + (-/+) — that is the standard balanced translocation
# where each junction crosses chromosomes (no deletion on either side).
COMPATIBLE_TWD_ORI_PAIRS = {frozenset([('+', '+'), ('-', '-')])}


def _twd_orientation_signature(bnd_on_chrom_a: Breakend) -> Tuple[str, str]:
    """(local_orient, mate_orient) of the BND on the chrom_a side of a 2-BND
    junction. mate_orient gives this junction's orientation on the chrom_b
    side directly from the chrom_a record's own ALT string, rather than
    relying on the chrom_b BND's local_orient agreeing with it (they should
    agree by VCF BND-grammar symmetry, but this avoids depending on that)."""
    return bnd_on_chrom_a.local_orient, bnd_on_chrom_a.mate_orient


def _cnv_overlaps(d: CnvDeletion, lo: int, hi: int, slop: int) -> bool:
    return d.start <= hi + slop and d.end >= lo - slop


def find_translocation_with_deletion_pairs(
    dropped_2bnd_clusters: List[Cluster],
    deletions: List[CnvDeletion],
    max_gap: int,
    cnv_slop: int,
    bed_region_list: List[Dict[str, List[Tuple[int, int]]]],
    region_flank: int,
) -> List[Tuple[Cluster, Cluster, CnvDeletion, CnvDeletion]]:
    """
    Pair orphaned 2-BND interchromosomal junctions into TWD events. Two
    junctions on the same chromosome pair are paired when: the gap between
    their matching positions on each chromosome is <= max_gap; their
    orientation signature is in COMPATIBLE_TWD_ORI_PAIRS; neither overlaps a
    hard-excluded region in bed_region_list; and each side is independently
    confirmed by an overlapping CnvDeletion within cnv_slop bp. Callers must
    pre-filter dropped_2bnd_clusters to exactly-2-BND, 2-chromosome clusters.

    Returns (cluster_a, cluster_b, deletion_a, deletion_b) tuples.
    """
    del_by_chrom: Dict[str, List[CnvDeletion]] = defaultdict(list)
    for d in deletions:
        del_by_chrom[d.chrom].append(d)

    by_pair: Dict[Tuple[str, str], List[Cluster]] = defaultdict(list)
    for c in dropped_2bnd_clusters:
        chrom_a, chrom_b = c.chroms  # sorted, exactly 2 (caller-guaranteed)
        by_pair[(chrom_a, chrom_b)].append(c)

    results: List[Tuple[Cluster, Cluster, CnvDeletion, CnvDeletion]] = []
    for (chrom_a, chrom_b), clist in by_pair.items():
        if len(clist) < 2:
            continue
        for i in range(len(clist)):
            for k in range(i + 1, len(clist)):
                c1, c2 = clist[i], clist[k]

                bnd1_a = next(b for b in c1.bnds if b.chrom == chrom_a)
                bnd2_a = next(b for b in c2.bnds if b.chrom == chrom_a)
                pos1_a, pos2_a = bnd1_a.pos, bnd2_a.pos
                pos1_b, pos2_b = bnd1_a.mate_pos, bnd2_a.mate_pos

                if abs(pos1_a - pos2_a) > max_gap or abs(pos1_b - pos2_b) > max_gap:
                    continue

                sig1 = _twd_orientation_signature(bnd1_a)
                sig2 = _twd_orientation_signature(bnd2_a)
                if frozenset([sig1, sig2]) not in COMPATIBLE_TWD_ORI_PAIRS:
                    continue

                if bed_region_list and (
                    cluster_in_bed_region(c1, bed_region_list, region_flank)
                    or cluster_in_bed_region(c2, bed_region_list, region_flank)
                ):
                    continue

                lo_a, hi_a = sorted([pos1_a, pos2_a])
                lo_b, hi_b = sorted([pos1_b, pos2_b])

                del_a = next(
                    (d for d in del_by_chrom.get(chrom_a, [])
                     if _cnv_overlaps(d, lo_a, hi_a, cnv_slop)),
                    None,
                )
                del_b = next(
                    (d for d in del_by_chrom.get(chrom_b, [])
                     if _cnv_overlaps(d, lo_b, hi_b, cnv_slop)),
                    None,
                )
                if del_a is not None and del_b is not None:
                    results.append((c1, c2, del_a, del_b))

    return results


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------

def _junction_breakpoint_type(bnd: Optional[Breakend]) -> Tuple[str, str]:
    """Return (type, len_str) describing the junction at a breakend.

    Reads HOMLEN (microhomology) and SVINSLEN (inserted sequence) from the
    BND INFO field. Priority: microhomology > insertion > blunt.
    Both mates of a junction carry the same values so either BND suffices.
    """
    if bnd is None:
        return '.', '.'
    homlen = int(bnd.info.get('HOMLEN', 0) or 0)
    inslen = int(bnd.info.get('SVINSLEN', 0) or 0)
    if homlen > 0:
        return 'microhomology', str(homlen)
    if inslen > 0:
        return 'insertion', str(inslen)
    return 'blunt', '0'


def _decode_intrachrom_insertion_topology(
        bs: List['Breakend'], window: int = 20
) -> Tuple[Optional[List['Breakend']], Optional[List['Breakend']]]:
    """Split BNDs of an INTRACHROM_INSERTION into (donor_bnds, insertion_bnds).

    A balanced insertion on one chromosome has 3 junctions:
      - Gap junction: donor_left ↔ donor_right  (shortest span)
      - Left  junction: donor_left  ↔ insertion_site
      - Right junction: donor_right ↔ insertion_site
    The insertion site is the position shared (within `window` bp) by the two
    longer-span junctions.  Returns (None, None) if the topology does not fit.
    """
    intrachrom = [b for b in bs if b.mate_chrom == b.chrom]
    if not intrachrom:
        return None, None

    all_pos = [b.pos for b in intrachrom] + [b.mate_pos for b in intrachrom]
    sorted_uniq = sorted(set(all_pos))
    reps: List[int] = []
    for p in sorted_uniq:
        if reps and p - reps[-1] <= window:
            continue
        reps.append(p)

    def _canonical(p: int) -> int:
        best = min(reps, key=lambda r: abs(r - p))
        return best if abs(best - p) <= window else p

    seen: set = set()
    junctions: List[Tuple[int, int]] = []
    for b in intrachrom:
        cp = _canonical(b.pos)
        cm = _canonical(b.mate_pos)
        pair = (min(cp, cm), max(cp, cm))
        if pair[0] != pair[1] and pair not in seen:
            seen.add(pair)
            junctions.append(pair)

    if len(junctions) != 3:
        return None, None

    junctions.sort(key=lambda j: j[1] - j[0])
    gap_jxn = junctions[0]
    ins_jxns = junctions[1:]

    ins_site: Optional[int] = None
    for p in ins_jxns[0]:
        for q in ins_jxns[1]:
            if abs(p - q) <= window:
                ins_site = p
                break
        if ins_site is not None:
            break
    if ins_site is None:
        return None, None

    donor_reps = set(gap_jxn)
    donor_bnds = sorted([b for b in bs if _canonical(b.pos) in donor_reps], key=lambda b: b.pos)
    ins_bnds   = sorted([b for b in bs if _canonical(b.pos) == ins_site],   key=lambda b: b.pos)

    if not donor_bnds or not ins_bnds:
        return None, None
    return donor_bnds, ins_bnds


HEADER = [
    'event_id', 'class',
    'chrom1', 'pos1_j1', 'orient1_j1', 'pos1_j2', 'orient1_j2',
    'chrom2', 'pos2_j1', 'orient2_j1', 'pos2_j2', 'orient2_j2',
    'delta_chrom1', 'delta_chrom2',
    'jxn1_type', 'jxn1_len', 'jxn2_type', 'jxn2_len',
    'n_bnds', 'bnd_ids', 'filter_str',
    'sr_inward_ratio', 'mapq0_fraction', 'cram_validated',
    # Populated only for INTERCHROM_TRANSLOCATION_WITH_DELETION rows (see
    # twd_pair_row()); '.' for all other classes.
    'del1_start', 'del1_end', 'del1_len', 'del1_filter',
    'del2_start', 'del2_end', 'del2_len', 'del2_filter',
]

_TWD_NULL_COLS = ['.', '.', '.', '.', '.', '.', '.', '.']

HEADER_WITH_SAMPLE = ['sample'] + HEADER


def cluster_row(c: Cluster, idx: int, cram_used: bool, prefix: str = 'BTRA',
                sample: Optional[str] = None) -> List[str]:
    """
    Render a cluster as a TSV row matching the existing schema. annotate_sv.py
    requires pos1_j1 AND pos2_j1 to be valid integers for translocation rows
    (it queries genes at both), so we always populate those when at least 2
    BNDs are present.

    For INTERCHROM (2 chroms):
      chrom1, chrom2  = sorted distinct chromosomes
      pos*_j1, pos*_j2 = min, max position on that chrom
      delta_chrom1/2  = (max - min) on each chrom

    For INTRACHROM (1 chrom): split sorted positions into two halves so both
    pos1_j1 and pos2_j1 are real positions (annotate_sv.py looks up genes at
    each). Specifically: first ceil(N/2) on chrom1 cols, last floor(N/2) on
    chrom2 cols. delta_chrom1 = full BND_MAX_DIST (cluster spread);
    delta_chrom2 = '.'.
    """
    cls = classify_cluster(c)
    chroms = c.chroms

    by_chrom: Dict[str, List[Breakend]] = defaultdict(list)
    for b in c.bnds:
        by_chrom[b.chrom].append(b)
    for k in by_chrom:
        by_chrom[k].sort(key=lambda b: b.pos)

    def _bracketed(bs: List[Breakend]) -> Tuple[str, str, str, str]:
        """(pos_first, orient_first, pos_last, orient_last) — '.' for absent."""
        if not bs:
            return '.', '.', '.', '.'
        first = bs[0]
        last = bs[-1]
        if first is last:
            return str(first.pos), first.local_orient, '.', '.'
        return str(first.pos), first.local_orient, str(last.pos), last.local_orient

    if len(chroms) == 1:
        ch1 = ch2 = chroms[0]
        bs = by_chrom[ch1]

        donor_bnds, ins_bnds = None, None
        if cls == 'INTRACHROM_INSERTION':
            donor_bnds, ins_bnds = _decode_intrachrom_insertion_topology(bs)

        if donor_bnds is not None:
            # Balanced insertion topology: report donor segment and insertion site
            # separately rather than splitting by coordinate rank.
            p1a, o1a, p1b, o1b = _bracketed(donor_bnds)
            p2a, o2a, p2b, o2b = _bracketed(ins_bnds)
            d1 = str(max(b.pos for b in donor_bnds) - min(b.pos for b in donor_bnds))
            d2 = str(max(b.pos for b in ins_bnds)   - min(b.pos for b in ins_bnds))
            jxn1_type, jxn1_len = _junction_breakpoint_type(donor_bnds[0])
            jxn2_type, jxn2_len = _junction_breakpoint_type(ins_bnds[0])
        else:
            # INTRACHROM: split halves on the same chromosome so both pos*_j1 are real.
            n = len(bs)
            mid = (n + 1) // 2  # first half size (ceil(N/2))
            first_half = bs[:mid]
            last_half = bs[mid:]
            p1a, o1a, p1b, o1b = _bracketed(first_half)
            p2a, o2a, p2b, o2b = _bracketed(last_half)
            # If the second half is empty (N==1), pad pos2_j1 from the first half so
            # downstream consumers don't trip; rare since min-bnd 4 by default.
            if p2a == '.' and p1a != '.':
                p2a, o2a = p1a, o1a
            d1 = str(c.bnd_max_dist)  # full cluster spread
            d2 = '.'
            jxn1_type, jxn1_len = _junction_breakpoint_type(first_half[0] if first_half else None)
            jxn2_type, jxn2_len = _junction_breakpoint_type(last_half[0] if last_half else None)
    else:
        ch1, ch2 = chroms[0], chroms[1]
        p1a, o1a, p1b, o1b = _bracketed(by_chrom[ch1])
        p2a, o2a, p2b, o2b = _bracketed(by_chrom[ch2])
        per_chrom = c.per_chrom_dist
        d1 = str(per_chrom.get(ch1, 0))
        d2 = str(per_chrom.get(ch2, 0))
        bs1 = by_chrom[ch1]
        jxn1_type, jxn1_len = _junction_breakpoint_type(bs1[0])
        jxn2_bnd = bs1[-1] if len(bs1) > 1 else None
        jxn2_type, jxn2_len = _junction_breakpoint_type(jxn2_bnd)

    sr = c.mean_sr_inward_ratio
    sr_str = f'{sr:.3f}' if sr is not None else '.'

    mapq0 = c.max_mapq0_fraction
    mapq0_str = f'{mapq0:.3f}' if mapq0 is not None else '.'

    bnd_ids = ','.join(b.vid for b in c.bnds)
    # Collect individual flag tokens from all BNDs, deduplicate, and suppress
    # PASS when real flags are present (avoids "BOTH_ENDS_SEGDUP;BOTH_ENDS_SEGDUP;
    # LOW_MAPPABILITY" artifacts that arise when BNDs carry different subsets of
    # a compound filter_str).
    all_tokens: set = set()
    for b in c.bnds:
        for tok in b.filter_str.split(';'):
            if tok:
                all_tokens.add(tok)
    non_pass = all_tokens - {'PASS', '.'}
    filt = ';'.join(sorted(non_pass)) if non_pass else 'PASS'

    row = [
        f'{prefix}_{idx:04d}', cls,
        ch1, p1a, o1a, p1b, o1b,
        ch2, p2a, o2a, p2b, o2b,
        d1, d2,
        jxn1_type, jxn1_len, jxn2_type, jxn2_len,
        str(len(c.bnds)), bnd_ids, filt,
        sr_str, mapq0_str, 'yes' if cram_used else '.',
    ] + _TWD_NULL_COLS
    return [sample] + row if sample is not None else row


def twd_pair_row(
    c1: Cluster, c2: Cluster, del1: CnvDeletion, del2: CnvDeletion,
    idx: int, cram_used: bool, prefix: str = 'BTWD',
    sample: Optional[str] = None,
) -> List[str]:
    """
    Render a paired translocation-with-deletion (TWD) event as a TSV row
    matching HEADER. class is deliberately INTERCHROM_TRANSLOCATION_WITH_DELETION
    (NOT containing the substring "INSERTION") so annotate_sv.py routes it
    through the ordinary translocation gene-annotation path rather than the
    insertion-specific donor/recipient path. Do not rename this class to
    anything containing "INSERTION".
    """
    chrom_a, chrom_b = c1.chroms  # same pair as c2.chroms (paired by chrom pair)
    bnd1_a = next(b for b in c1.bnds if b.chrom == chrom_a)
    bnd1_b = next(b for b in c1.bnds if b.chrom == chrom_b)
    bnd2_a = next(b for b in c2.bnds if b.chrom == chrom_a)
    bnd2_b = next(b for b in c2.bnds if b.chrom == chrom_b)

    # Order the two junctions by position on chrom_a so pos*_j1 < pos*_j2.
    if bnd1_a.pos > bnd2_a.pos:
        bnd1_a, bnd2_a = bnd2_a, bnd1_a
        bnd1_b, bnd2_b = bnd2_b, bnd1_b

    # chrom_b positions: use each chrom_a record's own mate_pos rather than
    # the chrom_b BND's own .pos field. DRAGEN's paired mates can disagree by
    # a couple bp when HOMLEN > 0 (each record reports its mate's position
    # from its own breakpoint's homology window) — using mate_pos consistently
    # matches how the pairing/gap check above was computed and keeps this row
    # internally consistent with it. bnd1_b/bnd2_b are still used for their
    # own vid/filter_str (real VCF records, needed for traceability).
    pos1_b, pos2_b = bnd1_a.mate_pos, bnd2_a.mate_pos

    # "Deletion size" is the distance between the two paired junction
    # breakpoints on each chromosome (the deleted segment lies between them),
    # not the confirming CNV record's own start/end span — the CNV call is
    # independent depth-based evidence and its boundaries are only approximate
    # (matched within --twd-cnv-slop). del1_start/end below report the CNV
    # record's own boundaries separately, for traceability.
    del1_len = abs(bnd2_a.pos - bnd1_a.pos)
    del2_len = abs(pos2_b - pos1_b)

    all_bnds = [bnd1_a, bnd1_b, bnd2_a, bnd2_b]
    bnd_ids = ','.join(b.vid for b in all_bnds)
    all_tokens: set = set()
    for b in all_bnds:
        for tok in b.filter_str.split(';'):
            if tok:
                all_tokens.add(tok)
    non_pass = all_tokens - {'PASS', '.'}
    filt = ';'.join(sorted(non_pass)) if non_pass else 'PASS'

    jxn1_type, jxn1_len = _junction_breakpoint_type(bnd1_a)
    jxn2_type, jxn2_len = _junction_breakpoint_type(bnd2_a)

    ratios = [c1.mean_sr_inward_ratio, c2.mean_sr_inward_ratio]
    ratios = [r for r in ratios if r is not None]
    sr_str = f'{sum(ratios) / len(ratios):.3f}' if ratios else '.'

    mapq0s = [c1.max_mapq0_fraction, c2.max_mapq0_fraction]
    mapq0s = [m for m in mapq0s if m is not None]
    mapq0_str = f'{max(mapq0s):.3f}' if mapq0s else '.'

    row = [
        f'{prefix}_{idx:04d}', 'INTERCHROM_TRANSLOCATION_WITH_DELETION',
        chrom_a, str(bnd1_a.pos), bnd1_a.local_orient, str(bnd2_a.pos), bnd2_a.local_orient,
        chrom_b, str(pos1_b), bnd1_b.local_orient, str(pos2_b), bnd2_b.local_orient,
        str(del1_len), str(del2_len),
        jxn1_type, jxn1_len, jxn2_type, jxn2_len,
        '4', bnd_ids, filt,
        sr_str, mapq0_str, 'yes' if cram_used else '.',
        str(del1.start), str(del1.end), str(del1_len), del1.filter_str,
        str(del2.start), str(del2.end), str(del2_len), del2.filter_str,
    ]
    return [sample] + row if sample is not None else row


def write_results(
    clusters: List[Cluster],
    trans_fh,
    ins_fh,
    cram_used: bool,
    sample: Optional[str] = None,
    twd_pairs: Optional[List[Tuple[Cluster, Cluster, CnvDeletion, CnvDeletion]]] = None,
    twd_cram_used: bool = False,
) -> None:
    """Write clusters to separate translocation and insertion output files.

    When ins_fh is None all clusters are written to trans_fh (backward-
    compatible single-file mode). When ins_fh is provided, TRANSLOCATION
    clusters go to trans_fh (event IDs BTRA_NNNN) and INSERTION clusters
    go to ins_fh (event IDs BINS_NNNN), each with independent numbering.
    When sample is provided a leading 'sample' column is added to both files.

    twd_pairs (translocation-with-deletion pairs, see
    find_translocation_with_deletion_pairs) are written to trans_fh after
    the classified-cluster rows, with a separate BTWD_NNNN counter — they
    naturally belong with ordinary translocations since their class,
    INTERCHROM_TRANSLOCATION_WITH_DELETION, does not contain "INSERTION".
    """
    header = HEADER_WITH_SAMPLE if sample is not None else HEADER
    header_line = '\t'.join(header) + '\n'
    trans_fh.write(header_line)
    if ins_fh is not None:
        ins_fh.write(header_line)

    order = {
        'INTERCHROM_TRANSLOCATION': 0,
        'INTERCHROM_INSERTION':     1,
        'INTRACHROM_TRANSLOCATION': 2,
        'INTRACHROM_INSERTION':     3,
        'COMPLEX_TRANSLOCATION':    4,
        'COMPLEX_INSERTION':        5,
    }
    sorted_clusters = sorted(
        clusters,
        key=lambda c: (order.get(classify_cluster(c), 9),
                       c.chroms[0], min(b.pos for b in c.bnds)),
    )
    trans_idx = ins_idx = combined_idx = 0
    for c in sorted_clusters:
        cls = classify_cluster(c)
        if ins_fh is not None:
            if 'INSERTION' in cls:
                ins_idx += 1
                ins_fh.write('\t'.join(cluster_row(c, ins_idx, cram_used, prefix='BINS', sample=sample)) + '\n')
            else:
                trans_idx += 1
                trans_fh.write('\t'.join(cluster_row(c, trans_idx, cram_used, sample=sample)) + '\n')
        else:
            combined_idx += 1
            trans_fh.write('\t'.join(cluster_row(c, combined_idx, cram_used, sample=sample)) + '\n')

    if twd_pairs:
        for twd_idx, (c1, c2, del1, del2) in enumerate(twd_pairs, 1):
            trans_fh.write('\t'.join(
                twd_pair_row(c1, c2, del1, del2, twd_idx, twd_cram_used, sample=sample)
            ) + '\n')


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument('vcf', help='SV VCF (.vcf or .vcf.gz). Use "-" for stdin.')
    ap.add_argument('--sample', default=None,
                    help='Sample identifier. When provided, a leading "sample" column '
                         'is added to all output TSVs — useful for cohort runs where '
                         'outputs from multiple samples are concatenated.')
    ap.add_argument('-o', '--output', default='-',
                    help='Output TSV (default: stdout). When --output-insertions is '
                         'provided this file receives only TRANSLOCATION events.')
    ap.add_argument('--output-insertions', default=None,
                    help='Separate output TSV for insertion events (INTERCHROM_INSERTION, '
                         'INTRACHROM_INSERTION, COMPLEX_INSERTION). Event IDs use the '
                         'BINS_ prefix. When omitted all events go to --output.')
    ap.add_argument('--min-bnd', type=int, default=4,
                    help='Minimum BNDs per EVENT cluster to retain. '
                         '<4 typically indicates an incomplete balanced rearrangement '
                         '(default: 4).')
    ap.add_argument('--pass-only', action='store_true',
                    help='Restrict to records with FILTER=PASS or "."')
    ap.add_argument('--cram', default=None,
                    help='CRAM file for read-level validation (requires pysam).')
    ap.add_argument('--reference', default=None,
                    help='Reference FASTA for CRAM decoding.')
    ap.add_argument('--cram-window', type=int, default=500,
                    help='Window (bp) either side of each breakend (default: 500).')
    ap.add_argument('--min-mapq', type=int, default=0,
                    help='Minimum MAPQ for CRAM reads (default: 0).')
    ap.add_argument('--min-reads', type=int, default=5,
                    help='Min reads supporting a mate chrom to flag it as '
                         'present (default: 5).')
    ap.add_argument('--min-unexpected-fraction', type=float, default=0.0,
                    help='A mate chromosome is only counted as unexpectedly present if it '
                         'also represents at least this fraction of all primary reads in '
                         'the breakpoint window (default: 0.0 = disabled). Prevents '
                         'near-telomeric or high-depth loci from being dropped due to a '
                         'handful of background reads mapping to a third chromosome. '
                         'Suggested evaluation value: 0.03.')
    ap.add_argument('--clip-tol', type=int, default=50,
                    help='Max bp between clip junction and breakpoint for OUTWARD '
                         '(default: 50).')
    ap.add_argument('--cluster-window', type=int, default=1000,
                    help='Spatial merge window (bp): clusters on the same chrom_pair '
                         'with BNDs within this many bp on at least one chromosome are '
                         'merged. Bridges EVENT-tagged and MATEID-only fragments of the '
                         'same biological event (default: 1000).')
    ap.add_argument('--include-alt-contigs', action='store_true',
                    help='Keep BNDs touching alt/decoy/random/Un_ contigs. By default '
                         'these are dropped because they typically represent paralog '
                         'alignment artefacts; primary contigs are chr1-22, X, Y, M.')
    ap.add_argument('--report-stats', action='store_true',
                    help='Print parse / filter stats to stderr.')

    # Region-difficulty filtering
    ap.add_argument('--mappability', default=None,
                    help='bigWig mappability track. Requires pyBigWig.')
    ap.add_argument('--blacklist', default=None,
                    help='ENCODE blacklist BED. Applied as a soft flag (BLACKLIST_REGION) '
                         'rather than a hard drop — the blacklist includes High Signal '
                         'Regions (e.g. IGH at chr14q32) where real translocations occur; '
                         'CRAM validation is the authoritative hard filter.')
    ap.add_argument('--gaps', default=None, help='Assembly gaps BED (hard drop).')
    ap.add_argument('--centromeres', default=None, help='Centromere regions BED (hard drop).')
    ap.add_argument('--segdups', default=None,
                    help='Segmental duplications BED (.bed or .bed.gz).')
    ap.add_argument('--repeats', default=None,
                    help='Repeat/transposon regions BED (.bed or .bed.gz). Used together '
                         'with --segdups to soft-flag clusters by endpoint repeat context: '
                         'BOTH_ENDS_SEGDUP (both in segdup), BOTH_ENDS_REPEAT (both in '
                         'repeat/transposon), SEGDUP_REPEAT (one segdup + one repeat), '
                         'ONE_END_SEGDUP (one end in segdup, other clean), HIGH_MAPQ_ANCHOR '
                         '(one end repeat+low-mapq, other end uniquely mapping — LOW_MAPPABILITY '
                         'flags the problem end, HIGH_MAPQ_ANCHOR signals the reliable anchor). '
                         'All are soft flags — CRAM validation is the authoritative hard filter.')
    ap.add_argument('--simple-repeats', default=None,
                    help='Simple tandem repeats / low-complexity / satellite BED (.bed or .bed.gz). '
                         'Treated unconditionally like segdups (no LOW_MAPPABILITY gate) because '
                         'short reads at simple repeat boundaries produce chimeric alignments even '
                         'when k24 mappability appears high. Generates BOTH_ENDS_SIMPLE_REPEAT / '
                         'ONE_END_SIMPLE_REPEAT (or SEGDUP_REPEAT when mixed with another class).')
    ap.add_argument('--region-flank', type=int, default=100,
                    help='Flanking bp around each breakpoint for region checks '
                         '(default: 100).')
    ap.add_argument('--min-mappability', type=float, default=0.7,
                    help='Per-base mappability threshold defining "low mappability" '
                         '(default: 0.7).')
    ap.add_argument('--max-low-mapq-fraction', type=float, default=0.75,
                    help='Soft-flag a BND as LOW_MAPPABILITY when more than this fraction '
                         'of bases in its flanking window are below --min-mappability or '
                         'unscored; the cluster is kept (default: 0.75).')
    ap.add_argument('--hard-bnd-filters', default='NoPairSupport',
                    help='Comma-separated list of Manta FILTER values that trigger a '
                         'hard cluster drop when present on any BND in the cluster. '
                         'Default: NoPairSupport (no paired-read support for the alt '
                         'allele — strong Manta-level FP indicator for large SVs). '
                         'Set to "" to disable.')
    ap.add_argument('--soft-bnd-flags', default='MaxDepth',
                    help='Comma-separated Manta FILTER values that are tolerated as '
                         'soft flags rather than causing the BND to be dropped by '
                         '--pass-only.  Affected BNDs are kept and annotated '
                         'MAX_DEPTH_END in the cluster filter_str so reviewers know '
                         'one breakend falls in a high-coverage region (e.g. IGH). '
                         'CRAM validation remains the authoritative hard filter. '
                         'Default: MaxDepth.  Set to "" to disable.')
    ap.add_argument('--min-junction-qual-ratio', type=float, default=None,
                    help='Soft flag: apply LOW_JUNCTION_QUAL to clusters where '
                         'min(JUNCTION_QUAL) / max(JUNCTION_QUAL) across all BNDs '
                         'is below this ratio. A balanced translocation should have '
                         'comparable assembly quality at both junctions (ratio ≈ 1); '
                         'a repeat-sequence insertion will have one near-zero junction. '
                         'Only applies to Manta EVENT-tagged BNDs that carry '
                         'JUNCTION_QUAL. Suggested starting point: 0.2.')

    # Translocation-with-deletion (TWD) detection
    ap.add_argument('--cnv-sv', default=None,
                    help='CNV/SV VCF (DRAGEN cnv_sv.vcf.gz, or any caller emitting '
                         'SVTYPE=DEL / SVTYPE=CNV+ALT=<DEL> records) used to confirm '
                         'translocation-with-deletion (TWD) events: pairs of 2-BND '
                         'interchromosomal junctions that would otherwise be dropped '
                         'by --min-bnd because each side carries a small deletion at '
                         'the breakpoint. Omitting this flag disables TWD detection '
                         'entirely; all other behavior is unchanged.')
    ap.add_argument('--twd-max-gap', type=int, default=500_000,
                    help='Max distance (bp) between two dropped junctions\' matching '
                         'positions on each chromosome to consider them a TWD pair '
                         '(default: 500000).')
    ap.add_argument('--twd-cnv-slop', type=int, default=2000,
                    help='Slop (bp) when matching a CNV deletion boundary to the '
                         'inter-junction interval on each chromosome (default: 2000).')
    ap.add_argument('--twd-include-cnv-filtered', dest='twd_include_cnv_filtered',
                    action='store_true', default=True,
                    help='Include non-PASS CNV/DEL records from --cnv-sv when '
                         'confirming TWD pairs (default: on — depth signal is valid '
                         'even below a caller\'s minimum reportable size).')
    ap.add_argument('--no-twd-include-cnv-filtered', dest='twd_include_cnv_filtered',
                    action='store_false',
                    help='Restrict --cnv-sv records used for TWD confirmation to PASS/".".')

    args = ap.parse_args()

    use_cram = bool(args.cram)
    if use_cram and not PYSAM_AVAILABLE:
        sys.stderr.write('WARNING: pysam not available; CRAM validation disabled.\n')
        use_cram = False
    if use_cram and not args.reference:
        sys.stderr.write('WARNING: --reference not provided; CRAM validation disabled.\n')
        use_cram = False

    soft_bnd_flag_set: Set[str] = {
        f.strip() for f in (args.soft_bnd_flags or '').split(',') if f.strip()
    }

    # ── Step 1+2: read BNDs, initial clusters (EVENT or MATEID-pair) ─────────
    bnds, n_no_key, n_non_primary = read_breakends(
        args.vcf, pass_only=args.pass_only,
        include_alt_contigs=args.include_alt_contigs,
        soft_bnd_flag_set=soft_bnd_flag_set if soft_bnd_flag_set else None,
    )
    initial_clusters = group_into_clusters(bnds)
    n_initial_clusters = len(initial_clusters)

    # ── Step 2b: spatial union-find merge (caller-agnostic) ──────────────────
    clusters = spatial_merge_clusters(initial_clusters, args.cluster_window)
    n_after_merge = len(clusters)

    # ── Step 3: filter clusters by min size ─────────────────────────────────
    small_dropped_clusters = [c for c in clusters.values() if len(c.bnds) < args.min_bnd]
    small_dropped = len(small_dropped_clusters)
    clusters = {k: c for k, c in clusters.items() if len(c.bnds) >= args.min_bnd}
    # Candidate pool for translocation-with-deletion (TWD) pairing: orphaned
    # 2-BND interchromosomal junctions dropped here for being below --min-bnd.
    # See find_translocation_with_deletion_pairs().
    twd_candidate_clusters = [
        c for c in small_dropped_clusters
        if len(c.bnds) == 2 and len(c.chroms) == 2
    ]

    # Hard drop: clusters containing any BND with a bad Manta FILTER value.
    hard_bnd_filter_set = {
        f.strip() for f in (args.hard_bnd_filters or '').split(',') if f.strip()
    }
    bnd_filter_dropped = 0
    if hard_bnd_filter_set:
        def _cluster_has_bad_filter(c: Cluster) -> bool:
            for b in c.bnds:
                for tok in b.filter_str.split(';'):
                    if tok in hard_bnd_filter_set:
                        return True
            return False
        bnd_filter_dropped = sum(1 for c in clusters.values() if _cluster_has_bad_filter(c))
        clusters = {k: c for k, c in clusters.items() if not _cluster_has_bad_filter(c)}

    # Soft flag: BNDs with tolerated non-PASS FILTER values (e.g. MaxDepth at IGH)
    # get MAX_DEPTH_END appended to their filter_str; cluster is kept.
    max_depth_flagged = 0
    if soft_bnd_flag_set:
        max_depth_flagged = flag_soft_bnd_filters(clusters, soft_bnd_flag_set)

    # ── Step 4: region-difficulty filter (BED + bigWig) ─────────────────────
    # Blacklist is soft-flagged (BLACKLIST_REGION); gaps + centromeres are hard drops.
    blacklist_regions: Optional[Dict[str, List[Tuple[int, int]]]] = None
    if args.blacklist:
        try:
            blacklist_regions = load_bed_regions(args.blacklist)
        except Exception as e:
            sys.stderr.write(f'WARNING: could not load blacklist BED {args.blacklist}: {e}\n')

    bed_region_list: List[Dict[str, List[Tuple[int, int]]]] = []
    for bed_path in filter(None, [args.gaps, args.centromeres]):
        try:
            bed_region_list.append(load_bed_regions(bed_path))
        except Exception as e:
            sys.stderr.write(f'WARNING: could not load BED {bed_path}: {e}\n')

    # ── TWD (translocation-with-deletion) detection ──────────────────────────
    # Reuses the dropped 2-BND clusters captured at the --min-bnd filter above
    # (twd_candidate_clusters) and the gaps/centromeres BED already loaded for
    # bed_region_list, plus --segdups as an additional hard exclusion specific
    # to TWD pairing (TWD calls have weaker intrinsic evidence than ordinary
    # EVENT-tagged clusters, so segdup overlap is treated more conservatively
    # here than the soft flag it gets elsewhere in this script). Pairing does
    # not require CRAM; CRAM annotation of only the surviving candidate pairs
    # happens after pairing (see Steps 5+6 below).
    twd_deletions: List[CnvDeletion] = []
    twd_pairs_raw: List[Tuple[Cluster, Cluster, CnvDeletion, CnvDeletion]] = []
    if args.cnv_sv:
        twd_deletions = read_cnv_sv_deletions(
            args.cnv_sv, include_filtered=args.twd_include_cnv_filtered,
        )
        bed_region_list_twd = list(bed_region_list)
        if args.segdups:
            try:
                bed_region_list_twd.append(load_bed_regions(args.segdups))
            except Exception as e:
                sys.stderr.write(f'WARNING: could not load segdups BED for TWD: {e}\n')
        twd_pairs_raw = find_translocation_with_deletion_pairs(
            twd_candidate_clusters, twd_deletions,
            args.twd_max_gap, args.twd_cnv_slop,
            bed_region_list_twd, args.region_flank,
        )

    bw_obj = None
    if args.mappability:
        if not PYBIGWIG_AVAILABLE:
            sys.stderr.write('WARNING: pyBigWig not available; mappability filtering skipped.\n')
        else:
            try:
                bw_obj = pyBigWig.open(args.mappability)
            except Exception as e:
                sys.stderr.write(f'WARNING: could not open mappability bigWig: {e}\n')

    # Hard drop: clusters touching assembly-level difficult regions (gaps/centromeres)
    region_dropped = 0
    if bed_region_list:
        kept = {}
        for k, c in clusters.items():
            if cluster_in_bed_region(c, bed_region_list, args.region_flank):
                region_dropped += 1
            else:
                kept[k] = c
        clusters = kept

    # Soft flag: BNDs overlapping the ENCODE blacklist get BLACKLIST_REGION; cluster kept.
    # Blacklist High Signal Regions (e.g. IGH at chr14q32) can harbour real translocations;
    # CRAM validation is the authoritative discriminator.
    blacklist_flagged = 0
    if blacklist_regions:
        blacklist_flagged = flag_blacklist_bnds(clusters, blacklist_regions, args.region_flank)

    # Soft flag: low-mappability BNDs get LOW_MAPPABILITY in filter_str; cluster kept
    mapq_flagged = 0
    both_ends_mapq_flagged = 0
    if bw_obj is not None:
        for c in clusters.values():
            mapq_flagged += flag_low_mappability_bnds(
                c, bw_obj, args.region_flank,
                args.min_mappability, args.max_low_mapq_fraction,
            )
        bw_obj.close()
        for c in clusters.values():
            if flag_both_ends_low_mappability(c):
                both_ends_mapq_flagged += 1

    # Soft flag: clusters whose both endpoints fall in repeat-class regions
    # (segdup, transposon, or one of each) get a descriptive flag in filter_str.
    # Clusters are kept — CRAM is the authoritative hard filter.
    repeat_flagged: Counter = Counter()
    if args.segdups or args.repeats or args.simple_repeats:
        try:
            segdup_regions = load_bed_regions(args.segdups) if args.segdups else None
            repeat_regions = load_bed_regions(args.repeats) if args.repeats else None
            simple_repeat_regions = load_bed_regions(args.simple_repeats) if args.simple_repeats else None
            for c in clusters.values():
                applied = flag_repeat_driven_endpoints(
                    c, segdup_regions, repeat_regions, args.region_flank,
                    simple_repeat_regions=simple_repeat_regions,
                )
                if applied:
                    repeat_flagged[applied] += 1
        except Exception as e:
            sys.stderr.write(f'WARNING: could not apply repeat-region filter: {e}\n')

    # Soft flag: asymmetric junction quality (one junction much weaker than the other).
    jq_flagged = 0
    if args.min_junction_qual_ratio is not None:
        for c in clusters.values():
            if flag_asymmetric_junction_qual(c, args.min_junction_qual_ratio):
                jq_flagged += 1

    # ── Steps 5+6: CRAM annotate and cluster-level CRAM filter ──────────────
    cram_dropped = 0
    twd_dropped_cram = 0
    twd_pairs: List[Tuple[Cluster, Cluster, CnvDeletion, CnvDeletion]] = []
    if use_cram:
        cram_obj = pysam.AlignmentFile(args.cram, 'rc', reference_filename=args.reference)
        try:
            for c in clusters.values():
                for b in c.bnds:
                    b.cram = annotate_breakend_cram(
                        b, cram_obj, args.cram_window,
                        args.min_mapq, args.min_reads, args.clip_tol,
                        args.min_unexpected_fraction,
                    )
            # Only CRAM-annotate the specific clusters involved in a TWD
            # candidate pair, not every dropped 2-BND cluster (there can be
            # 1000+ per sample) — see the "TWD detection" block above.
            twd_clusters_to_annotate = {
                id(c): c for pair in twd_pairs_raw for c in (pair[0], pair[1])
            }
            for c in twd_clusters_to_annotate.values():
                for b in c.bnds:
                    b.cram = annotate_breakend_cram(
                        b, cram_obj, args.cram_window,
                        args.min_mapq, args.min_reads, args.clip_tol,
                        args.min_unexpected_fraction,
                    )
        finally:
            cram_obj.close()

        cram_dropped = sum(1 for c in clusters.values() if c.cram_flagged)
        clusters = {k: c for k, c in clusters.items() if not c.cram_flagged}

        for c1, c2, del1, del2 in twd_pairs_raw:
            if c1.cram_flagged or c2.cram_flagged:
                twd_dropped_cram += 1
            else:
                twd_pairs.append((c1, c2, del1, del2))
    else:
        twd_pairs = twd_pairs_raw

    # Soft flag: BNDs with any MAPQ-0 reads in their breakpoint window get
    # ZERO_MAPQ_READS in filter_str (mapq0_fraction column gives the proportion).
    mapq0_flagged = 0
    if use_cram:
        mapq0_flagged = flag_zero_mapq_bnds(clusters)

    # ── Step 7+8: classify and write ────────────────────────────────────────
    cluster_list = list(clusters.values())

    trans_fh = sys.stdout if args.output == '-' else open(args.output, 'w')
    ins_fh = open(args.output_insertions, 'w') if args.output_insertions else None
    try:
        write_results(
            cluster_list, trans_fh, ins_fh, cram_used=use_cram, sample=args.sample,
            twd_pairs=twd_pairs, twd_cram_used=use_cram,
        )
    finally:
        if trans_fh is not sys.stdout:
            trans_fh.close()
        if ins_fh is not None:
            ins_fh.close()

    if args.report_stats:
        class_counts: Dict[str, int] = Counter(classify_cluster(c) for c in cluster_list)
        sys.stderr.write(
            f'BND records parsed (kept):              {len(bnds)}\n'
            f'BND records dropped (alt/decoy contig): {n_non_primary}\n'
            f'BND records dropped (no EVENT/MATEID):  {n_no_key}\n'
            f'Initial clusters (EVENT or MATEID):     {n_initial_clusters}\n'
            f'After spatial merge ({args.cluster_window}bp):           {n_after_merge}\n'
            f'Dropped (< {args.min_bnd} BNDs):                  {small_dropped}\n'
            f'Dropped (bad BND FILTER flags):         {bnd_filter_dropped}\n'
            f'Flagged (MAX_DEPTH_END, soft):          {max_depth_flagged} clusters\n'
            f'Dropped (gaps/centromeres BED):         {region_dropped}\n'
            f'Flagged (BLACKLIST_REGION, soft):       {blacklist_flagged} clusters\n'
            f'Flagged (low mappability, soft):        {mapq_flagged} BNDs\n'
            f'Flagged (BOTH_ENDS_LOW_MAPPABILITY, soft): {both_ends_mapq_flagged} clusters\n'
            f'Flagged (BOTH_ENDS_SEGDUP, soft):       {repeat_flagged["BOTH_ENDS_SEGDUP"]} clusters\n'
            f'Flagged (BOTH_ENDS_REPEAT, soft):       {repeat_flagged["BOTH_ENDS_REPEAT"]} clusters\n'
            f'Flagged (SEGDUP_REPEAT, soft):          {repeat_flagged["SEGDUP_REPEAT"]} clusters\n'
            f'Flagged (BOTH_ENDS_SIMPLE_REPEAT, soft): {repeat_flagged["BOTH_ENDS_SIMPLE_REPEAT"]} clusters\n'
            f'Flagged (ONE_END_SEGDUP, soft):         {repeat_flagged["ONE_END_SEGDUP"]} clusters\n'
            f'Flagged (ONE_END_SIMPLE_REPEAT, soft):  {repeat_flagged["ONE_END_SIMPLE_REPEAT"]} clusters\n'
            f'Flagged (HIGH_MAPQ_ANCHOR, soft):       {repeat_flagged["HIGH_MAPQ_ANCHOR"]} clusters\n'
            f'Flagged (LOW_JUNCTION_QUAL, soft):      {jq_flagged} clusters\n'
            f'Flagged (ZERO_MAPQ_READS, soft):        {mapq0_flagged} BNDs\n'
            f'Dropped (CRAM unexpected mate chroms):  {cram_dropped}\n'
            f'Clean clusters classified:              {len(cluster_list)}\n'
        )
        for cls in sorted(class_counts):
            sys.stderr.write(f'  {cls:<28s} {class_counts[cls]}\n')
        if args.cnv_sv:
            sys.stderr.write(
                f'--- Translocation-with-deletion (TWD) ---\n'
                f'Dropped 2-BND clusters eligible for TWD pairing: {len(twd_candidate_clusters)}\n'
                f'CNV/DEL deletion records loaded (--cnv-sv):      {len(twd_deletions)}\n'
                f'TWD pairs found (pre-CRAM):                      {len(twd_pairs_raw)}\n'
                f'TWD pairs dropped (CRAM unexpected mate chroms): {twd_dropped_cram}\n'
                f'TWD pairs written:                               {len(twd_pairs)}\n'
            )


if __name__ == '__main__':
    main()
