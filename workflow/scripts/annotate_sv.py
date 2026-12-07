#!/usr/bin/env python3
"""
annotate_sv.py

Annotate SV pipeline TSV outputs (or exonic_del / exonic_ins VCFs) with gene
context, GenCC disease associations, GC content, repeat context and ISCN
cytoband strings. The Snakemake workflow uses only the translocations /
insertions TSV path; the VCF and inversions paths are for standalone use.

Input format is auto-detected from the .vcf/.vcf.gz extension or the TSV header:

  translocations / insertions
      (*.balanced_translocations.tsv, *.balanced_insertions.tsv)
    Required columns: chrom1, pos1_j1, chrom2, pos2_j1
    Genes are identified by GTF overlap within --window bp of pos1_j1 and pos2_j1.
    The following insertion-context columns are always appended (populated for
    *INSERTION* rows; '.' for TRANSLOCATION and COMPLEX_* rows):
      insertion_size            — donor segment size in bp (max of delta_chrom1/2)
      donor_genes               — genes within --window bp of the donor endpoints
      segment_genes             — genes whose body overlaps the donor segment
      insertion_site_genes      — genes within --window bp of the insertion site
      insertion_site_context    — genic/coding (exon overlap), genic/noncoding
                                  (gene body), nongenic/regulatory (overlaps an
                                  ENCODE cCRE or FANTOM5 enhancer, or within
                                  --regulatory-window of a gene), or
                                  nongenic/no-regulatory
      insertion_site_ccre_types — ENCODE cCRE label(s) at the insertion site
                                  (PLS, pELS, dELS, CA-CTCF, CA-TF, CA,
                                  CA-H3K4me3), comma-separated, or '.'
      gh_element_types          — GeneHancer element type(s) at the site, or '.'
      gh_element_ids            — GeneHancer element ID(s) at the site, or '.'
      gh_element_score          — max GeneHancer element confidence score, or '.'
      gh_connected_genes        — GENE:score for genes linked to the overlapping
                                  element(s) with score >= --gh-score-min, or '.'
      gh_disrupted_loops        — GH_ID:GENE:score (top 5) for elements within
                                  2 Mb of the site, not overlapping it, where
                                  the site lies between element and gene, or '.'
    For INTERCHROM_INSERTION the donor is the chromosome with the larger
    delta_chromN (it spans the inserted segment), regardless of chrom1/chrom2
    order. For INTRACHROM_INSERTION the donor segment is pos1_j1..pos1_j2 and
    the insertion site is pos2_j1.

  inversions   (legacy standalone format: chrom, start_1based, end_1based, description)
    Genes are parsed directly from the 'description' column (no GTF lookup).

  exonic_del / exonic_ins VCFs
    Genes by GTF overlap of the variant span (deletions) or site (insertions);
    written with their own fixed column set.

Columns appended to TSV inputs:
  genes               comma-separated gene symbols (union of breakpoints)
  gencc_hits          ' | '-separated GENE:Disease(MOI)[Class] entries passing
                      --min-classification (default: Moderate), or '.'
  (insertion columns) listed above (translocations / insertions format only)
  gc_bp1, gc_bp2      GC fraction in pos +/- --gc-window (when --ref is given)
  bp1_repeat,         raw BED overlap within --region-flank: 'segdup',
  bp2_repeat          'simple_repeat', 'repeat', ';'-joined, or '.'
  repeat_risk         'yes' if both ends have a repeat label but filter_str has
                      no repeat-driven flag, else 'no'
                      (repeat columns when any of --segdups, --repeats or
                      --simple-repeats is given)
  iscn                ISCN nomenclature string (when --cytoband is given)

Usage:
  python annotate_sv.py input.tsv -o output.tsv \\
      [--gtf  MANE.GRCh38.v1.5.refseq_genomic.gtf.gz] \\
      [--gencc gencc.csv.gz] \\
      [--window 200000] \\
      [--min-classification Moderate]
"""

import argparse
import csv
import gzip
import os
import re
import sys
from collections import defaultdict
from typing import Dict, List, Optional, Set, Tuple

try:
    from intervaltree import IntervalTree
    INTERVALTREE_OK = True
except ImportError:
    INTERVALTREE_OK = False

try:
    import pysam
    PYSAM_OK = True
except ImportError:
    PYSAM_OK = False


# ---------------------------------------------------------------------------
# Repeat-region BED helpers (segdup / transposon)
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


def load_ccre_bed(path: str) -> Dict[str, List[Tuple[int, int, str]]]:
    """Load a labeled regulatory BED (e.g. ENCODE cCREs V4).

    Column layout: chrom, start, end, [rDHS_id, cCRE_id, encodeLabel, ...]
    The label is taken from column 5 (0-indexed); falls back to column 3 for
    4-column BEDs (FANTOM5 style), or 'regulatory' if fewer columns.
    Returns {chrom: [(start0, end0, label), ...]} sorted by start.
    """
    regions: Dict[str, List[Tuple[int, int, str]]] = defaultdict(list)
    with _open_maybe_gz(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line[0] in ('#', 't', 'b'):
                continue
            f = line.split('\t')
            if len(f) < 3:
                continue
            label = f[5].strip() if len(f) >= 6 else (f[3].strip() if len(f) >= 4 else 'regulatory')
            regions[f[0]].append((int(f[1]), int(f[2]), label))
    return {c: sorted(ivs) for c, ivs in regions.items()}


def ccre_labels_at(
    ccre_regions: Dict[str, List[Tuple[int, int, str]]],
    chrom: str,
    pos: int,
) -> List[str]:
    """Return cCRE labels overlapping a 1-based position (sorted, deduplicated)."""
    pos0 = pos - 1
    labels = []
    seen: set = set()
    for s, e, lbl in ccre_regions.get(chrom, []) + ccre_regions.get(chrom.lstrip('chr'), []):
        if s > pos0:
            break
        if e > pos0 and lbl not in seen:
            labels.append(lbl)
            seen.add(lbl)
    return sorted(labels)


def _overlaps_bed(regions: Dict[str, List[Tuple[int, int]]], chrom: str, pos: int) -> bool:
    """True if 1-based pos falls within any interval on chrom (0-based half-open BED)."""
    pos0 = pos - 1  # convert to 0-based
    for s, e in regions.get(chrom, []):
        if s > pos0:
            break
        if e > pos0:
            return True
    return False


# ---------------------------------------------------------------------------
# GeneHancer enhancer-gene loop annotation
# ---------------------------------------------------------------------------

# GHEntry: (start0, end0, gh_id, elem_type, elem_score, [(gene, gscore), ...])
GHEntry = Tuple[int, int, str, str, float, List[Tuple[str, float]]]
GH_MAX_LOOP_DIST = 2_000_000  # bp; GeneHancer loops rarely exceed 1 Mb


def load_genehancer_bed(path: str) -> Dict[str, List[GHEntry]]:
    """Load pre-processed GeneHancer BED (genehancer_v5.19.bed.gz).

    Expected columns (0-based start, tab-sep):
      chrom  start0  end  gh_id  elem_type  elem_score  GENE:score|GENE:score|...

    Returns {chrom: [GHEntry, ...]} sorted by start0.
    No gene-score filter is applied here — filtering at annotation time.
    """
    regions: Dict[str, List] = defaultdict(list)
    with _open_maybe_gz(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            cols = line.split('\t')
            if len(cols) < 7:
                continue
            chrom, s, e, gh_id, etype, score_s, conn_s = cols[:7]
            try:
                start0, end0 = int(s), int(e)
                escore = float(score_s)
            except ValueError:
                continue
            cgenes: List[Tuple[str, float]] = []
            if conn_s != '.':
                for pair in conn_s.split('|'):
                    if ':' not in pair:
                        continue
                    gene, sc = pair.rsplit(':', 1)
                    try:
                        cgenes.append((gene, float(sc)))
                    except ValueError:
                        pass
            regions[chrom].append((start0, end0, gh_id, etype, escore, cgenes))
    return {c: sorted(ivs) for c, ivs in regions.items()}


def _gh_chrom_entries(gh_regions: Dict[str, List[GHEntry]], chrom: str) -> List[GHEntry]:
    return gh_regions.get(chrom) or gh_regions.get(chrom.lstrip('chr')) or []


def gh_annotate_insertion(
    gh_regions: Dict[str, List[GHEntry]],
    gene_pos_map: Dict[str, Tuple[str, int, int]],
    chrom: str,
    pos: int,
    min_gene_score: float = 1.0,
) -> Tuple[str, str, str, str, str]:
    """Annotate an insertion site against GeneHancer elements.

    Returns a 5-tuple:
      gh_element_types   — comma-sep unique element types at site, or '.'
      gh_element_ids     — comma-sep GH IDs overlapping site, or '.'
      gh_element_score   — max element confidence score at site, or '.'
      gh_connected_genes — GENE:score for genes linked to overlapping elements
                           (score >= min_gene_score), comma-sep, or '.'
      gh_disrupted_loops — GH_ID:GENE:score for loops whose linear arc spans the
                           insertion site but whose element does NOT overlap it,
                           comma-sep (top 5 by gene score), or '.'

    pos is 1-based. GH coordinates are 0-based half-open.
    """
    pos0 = pos - 1
    entries = _gh_chrom_entries(gh_regions, chrom)

    # --- Direct element overlap ---
    hit_types: List[str] = []
    hit_ids: List[str] = []
    hit_scores: List[float] = []
    hit_genes: Dict[str, float] = {}  # gene -> max interaction score

    for s, e, gh_id, etype, escore, cgenes in entries:
        if s > pos0:
            break
        if e > pos0:
            hit_types.append(etype)
            hit_ids.append(gh_id)
            hit_scores.append(escore)
            for gene, gscore in cgenes:
                if gscore >= min_gene_score:
                    if gene not in hit_genes or hit_genes[gene] < gscore:
                        hit_genes[gene] = gscore

    elem_types_str = ','.join(dict.fromkeys(hit_types)) if hit_types else '.'
    elem_ids_str   = ','.join(hit_ids) if hit_ids else '.'
    elem_score_str = f'{max(hit_scores):.2f}' if hit_scores else '.'
    conn_genes_str = (','.join(f'{g}:{s:.2f}'
                                for g, s in sorted(hit_genes.items(), key=lambda x: -x[1]))
                      if hit_genes else '.')

    # --- Loop span disruption ---
    # For each GH element on this chrom whose connected genes (score >= threshold)
    # are ALSO on this chrom: if the insertion pos is linearly between the element
    # and the gene body (neither within the element nor within the gene), report it.
    disrupted: List[Tuple[str, str, float]] = []  # (gh_id, gene, gscore)

    for s, e, gh_id, etype, escore, cgenes in entries:
        # Restrict search to elements within GH_MAX_LOOP_DIST of the insertion
        if e < pos0 - GH_MAX_LOOP_DIST:
            continue
        if s > pos0 + GH_MAX_LOOP_DIST:
            break
        # Skip elements that directly overlap (already captured above)
        if s <= pos0 < e:
            continue
        for gene, gscore in cgenes:
            if gscore < min_gene_score:
                continue
            gpos = gene_pos_map.get(gene)
            if gpos is None:
                continue
            gchrom, gstart, gend = gpos
            if gchrom != chrom and gchrom != ('chr' + chrom.lstrip('chr')):
                continue
            # Gap between element and gene; pos must fall strictly inside the gap
            left_boundary  = min(e, gend)   # rightmost end of the leftmost feature
            right_boundary = max(s, gstart) # leftmost start of the rightmost feature
            if left_boundary <= pos0 < right_boundary:
                disrupted.append((gh_id, gene, gscore))

    # Deduplicate (same gh_id+gene from multiple cgene entries), cap at top 5 by gene score
    seen_pairs: set = set()
    disrupted_unique = []
    for gh_id_d, gene, gscore in sorted(disrupted, key=lambda x: -x[2]):
        key = (gh_id_d, gene)
        if key not in seen_pairs:
            disrupted_unique.append((gh_id_d, gene, gscore))
            seen_pairs.add(key)
        if len(disrupted_unique) >= 5:
            break
    disrupted_str = (','.join(f'{gid}:{g}:{s:.2f}' for gid, g, s in disrupted_unique)
                     if disrupted_unique else '.')

    return elem_types_str, elem_ids_str, elem_score_str, conn_genes_str, disrupted_str


def _overlaps_bed_flank(regions: Dict[str, List[Tuple[int, int]]], chrom: str, pos: int, flank: int) -> bool:
    """True if [pos-flank, pos+flank] (1-based pos) overlaps any interval on chrom."""
    pos0 = pos - 1
    lo, hi = pos0 - flank, pos0 + flank
    for s, e in regions.get(chrom, []):
        if s > hi:
            break
        if e > lo:
            return True
    return False


def breakend_repeat_context(
    chrom: str,
    pos_1based: int,
    segdup_regions: Optional[Dict[str, List[Tuple[int, int]]]],
    repeat_regions: Optional[Dict[str, List[Tuple[int, int]]]],
    simple_repeat_regions: Optional[Dict[str, List[Tuple[int, int]]]] = None,
    flank: int = 100,
) -> str:
    """Return the repeat-class label for a single breakpoint.

    Raw BED overlap (within `flank` bp), independent of filter_str / mappability —
    this column is context ("what's here"), not an FP-risk judgment. filter_str's
    repeat flags (from flag_repeat_driven_endpoints() in
    detect_balanced_translocations.py) additionally gate TE overlap on
    LOW_MAPPABILITY per-BND; that judgment is deliberately not reproduced here.
    See repeat_risk_flag() for the derived high-FP-risk assessment.

    Returns 'segdup', 'simple_repeat', 'repeat', any ';'-joined combination of
    those that both apply, or '.'.
    """
    labels = []
    if segdup_regions is not None and _overlaps_bed_flank(segdup_regions, chrom, pos_1based, flank):
        labels.append('segdup')
    if simple_repeat_regions is not None and _overlaps_bed_flank(simple_repeat_regions, chrom, pos_1based, flank):
        labels.append('simple_repeat')
    if repeat_regions is not None and _overlaps_bed_flank(repeat_regions, chrom, pos_1based, flank):
        labels.append('repeat')
    return ';'.join(labels) if labels else '.'


def repeat_risk_flag(bp1_repeat: str, bp2_repeat: str, filter_str: str) -> str:
    """'yes' if both breakpoints sit in repeat-class BED regions but filter_str
    doesn't already carry a repeat-driven flag from the detect step.

    Catches events where high mappability suppressed detect's TE/LOW_MAPPABILITY
    gate (or a repeat category wasn't wired into detection at all) even though
    both ends land in an annotated repeat/segdup/simple-repeat interval — a
    context that's still a plausible FP driver worth surfacing, without altering
    the detect-step filter_str itself.
    """
    both_repeat = bp1_repeat not in ('', '.') and bp2_repeat not in ('', '.')
    already_flagged = any(tag in filter_str for tag in
                           ('SEGDUP', 'REPEAT', 'ONE_END', 'BOTH_ENDS'))
    return 'yes' if (both_repeat and not already_flagged) else 'no'


def gc_fraction(fasta, chrom: str, pos_1based: int, window: int):
    """GC fraction in [pos-window, pos+window] around a 1-based position.

    Tries chr-prefix toggling if the contig is not found. Returns None on failure.
    """
    def _fetch(ch):
        length = fasta.get_reference_length(ch)
        start  = max(0, pos_1based - 1 - window)
        end    = min(length, pos_1based + window)
        return fasta.fetch(ch, start, end).upper()

    try:
        seq = _fetch(chrom)
    except (KeyError, ValueError):
        alt = chrom[3:] if chrom.startswith('chr') else 'chr' + chrom
        try:
            seq = _fetch(alt)
        except (KeyError, ValueError):
            return None

    non_n = sum(1 for b in seq if b in 'ACGT')
    if non_n == 0:
        return None
    return round(sum(1 for b in seq if b in 'GC') / non_n, 3)

# ---------------------------------------------------------------------------
# Cytoband (UCSC cytoBand.txt) — for ISCN nomenclature
# ---------------------------------------------------------------------------

def load_cytoband(path: str) -> Dict[str, List[Tuple[int, int, str]]]:
    """Load UCSC cytoBand file. Returns {chrom: [(start0, end0, band_name), ...]}."""
    bands: Dict[str, List[Tuple[int, int, str]]] = defaultdict(list)
    opener = gzip.open if path.endswith('.gz') else open
    with opener(path, 'rt', encoding='latin-1') as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            cols = line.split('\t')
            if len(cols) < 4:
                continue
            bands[cols[0]].append((int(cols[1]), int(cols[2]), cols[3]))
    return {c: sorted(ivs) for c, ivs in bands.items()}


def pos_to_band(cytoband: Dict, chrom: str, pos_1based: int) -> str:
    """Return cytogenetic band name (e.g. 'q22.3') for a 1-based position."""
    pos0 = pos_1based - 1
    # Try chrom as given, then toggle chr prefix
    alts = [chrom]
    if chrom.startswith('chr'):
        alts.append(chrom[3:])
    else:
        alts.append('chr' + chrom)
    for ch in alts:
        for start, end, band in cytoband.get(ch, []):
            if start <= pos0 < end:
                return band
    return '?'


def _chrom_iscn(chrom: str) -> str:
    """Strip 'chr' prefix for ISCN notation (e.g. 'chr10' → '10', 'chrX' → 'X')."""
    c = chrom.upper()
    return c[3:] if c.startswith('CHR') else c


def _chrom_sort_key(chrom: str) -> int:
    c = _chrom_iscn(chrom)
    if c == 'X':  return 23
    if c == 'Y':  return 24
    if c in ('M', 'MT'): return 25
    try: return int(c)
    except: return 99


def _interchrom_insertion_sides(row: Dict[str, str]) -> Tuple[str, str, str, str, str]:
    """
    Resolve recipient vs. donor for an INTERCHROM_INSERTION row.

    chrom1/chrom2 are assigned by chromosome sort order upstream, not by role,
    so the donor can be on either side. Recipient = chromosome with delta 0
    (single insertion site); donor = chromosome with delta > 0 (spans the
    inserted segment). If both are non-zero, the larger delta is the donor.

    Returns (recip_chrom, recip_pos, donor_chrom, donor_pos_a, donor_pos_b),
    positions as the raw TSV strings ('.' if missing).
    """
    c1, c2 = row['chrom1'], row['chrom2']
    d1_s = row.get('delta_chrom1', '0') or '0'
    d2_s = row.get('delta_chrom2', '.') or '.'
    d1 = int(d1_s) if d1_s not in ('.', '') else 0
    d2 = int(d2_s) if d2_s not in ('.', '') else 0
    if d1 == 0 and d2 > 0:
        donor_is_chrom1 = False
    elif d2 == 0 and d1 > 0:
        donor_is_chrom1 = True
    else:
        donor_is_chrom1 = d1 >= d2
    if donor_is_chrom1:
        return (c2, row.get('pos2_j1', '.'),
                c1, row.get('pos1_j1', '.'), row.get('pos1_j2', '.'))
    return (c1, row.get('pos1_j1', '.'),
            c2, row.get('pos2_j1', '.'), row.get('pos2_j2', '.'))


def make_iscn(row: Dict[str, str], cytoband: Dict) -> str:
    """Generate ISCN nomenclature string for a translocation, insertion, or inversion row.

    Translocation:  t(10;12)(q22.3;q22.1)
    Interchromosomal insertion:  ins(2;1)(q13;p22.1p23.3)
    Intrachromosomal insertion:  ins(5)(q13;p22.1p23.3)
    Inversion:      inv(5)(p21q23)
    Complex:        complex (band resolution not applicable)
    """
    cls = row.get('class', '')

    def band(chrom: str, pos_str: str) -> str:
        if not pos_str or pos_str in ('.', ''):
            return '?'
        try:
            return pos_to_band(cytoband, chrom, int(pos_str))
        except ValueError:
            return '?'

    if cls in ('INTERCHROM_TRANSLOCATION', 'INTERCHROM_TRANSLOCATION_WITH_DELETION'):
        # TWD rows carry one real junction position per chromosome in
        # pos1_j1/pos2_j1 (see twd_pair_row() in detect_balanced_translocations.py),
        # semantically identical to what INTERCHROM_TRANSLOCATION provides here.
        c1, c2 = row['chrom1'], row['chrom2']
        b1 = band(c1, row.get('pos1_j1', '.'))
        b2 = band(c2, row.get('pos2_j1', '.'))
        if _chrom_sort_key(c1) <= _chrom_sort_key(c2):
            return f't({_chrom_iscn(c1)};{_chrom_iscn(c2)})({b1};{b2})'
        return f't({_chrom_iscn(c2)};{_chrom_iscn(c1)})({b2};{b1})'

    elif cls == 'INTERCHROM_INSERTION':
        recip_ch, recip_pos, donor_ch, donor_pos_a, donor_pos_b = \
            _interchrom_insertion_sides(row)
        recip_b = band(recip_ch, recip_pos)
        don_b1  = band(donor_ch, donor_pos_a)
        don_b2  = band(donor_ch, donor_pos_b)
        donor_bands = don_b1 if (don_b1 == don_b2 or don_b2 == '?') else f'{don_b1}{don_b2}'
        return f'ins({_chrom_iscn(recip_ch)};{_chrom_iscn(donor_ch)})({recip_b};{donor_bands})'

    elif cls in ('INTRACHROM_INSERTION', 'INTRACHROM_TRANSLOCATION'):
        c1 = row.get('chrom1', row.get('chrom', '.'))
        cn = _chrom_iscn(c1)
        b1  = band(c1, row.get('pos1_j1', '.'))
        b1b = band(c1, row.get('pos1_j2', '.'))
        b2  = band(c1, row.get('pos2_j1', '.'))
        if cls == 'INTRACHROM_TRANSLOCATION':
            return f't({cn};{cn})({b1};{b2})'
        # ins: donor segment = pos1_j1..pos1_j2 half; insertion site = pos2_j1 half
        # ISCN: ins(chrom)(insertion_site;donor_start donor_end)
        donor_bands = b1 if (b1 == b1b or row.get('pos1_j2', '.') in ('.', '')) else f'{b1}{b1b}'
        return f'ins({cn})({b2};{donor_bands})'

    elif cls.startswith('COMPLEX_'):
        return 'complex'

    # Inversion format (from classify_inversions.py output)
    elif 'chrom' in row and 'start_1based' in row and 'end_1based' in row:
        chrom = row['chrom']
        b1 = band(chrom, row.get('start_1based', '.'))
        b2 = band(chrom, row.get('end_1based', '.'))
        return f'inv({_chrom_iscn(chrom)})({b1}{b2})'

    return '.'


# ---------------------------------------------------------------------------
# GenCC classification rank (higher = stronger evidence)
# ---------------------------------------------------------------------------

CLASSIFICATION_RANK = {
    'Definitive':                  6,
    'Strong':                      5,
    'Moderate':                    4,
    'Limited':                     3,
    'Animal Model Only':           2,
    'No Known Disease Relationship': 1,
    'Disputed Evidence':           0,
    'Refuted Evidence':            0,
}


# ---------------------------------------------------------------------------
# Load GenCC
# ---------------------------------------------------------------------------

def load_gencc(
    path: str, min_classification: str = 'Moderate'
) -> Dict[str, List[Tuple[str, str, str]]]:
    """Return {gene_symbol: [(disease_title, moi_title, classification_title), ...]}.

    Only entries at or above min_classification rank are retained.
    Entries are deduplicated by (gene, disease, moi, classification).
    """
    min_rank = CLASSIFICATION_RANK.get(min_classification, 0)
    db: Dict[str, List[Tuple[str, str, str]]] = defaultdict(list)
    seen: Set[Tuple[str, str, str, str]] = set()

    # GenCC exports are UTF-8; reading them as latin-1 garbles accented
    # disease names (e.g. "Sjögren").
    opener = gzip.open if path.endswith('.gz') else open
    with opener(path, 'rt', newline='', encoding='utf-8') as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            gene  = row.get('gene_symbol', '').strip().strip('"')
            dis   = row.get('disease_title', '').strip().strip('"')
            moi   = row.get('moi_title', '').strip().strip('"')
            cls   = row.get('classification_title', '').strip().strip('"')
            if not gene or not dis:
                continue
            if CLASSIFICATION_RANK.get(cls, -1) < min_rank:
                continue
            key = (gene, dis, moi, cls)
            if key in seen:
                continue
            seen.add(key)
            db[gene].append((dis, moi, cls))

    return dict(db)


# ---------------------------------------------------------------------------
# Load MANE GTF gene intervals (for translocations)
# ---------------------------------------------------------------------------

def load_gtf_intervals(
    path: str,
) -> Tuple[Dict[str, 'IntervalTree'], Dict[str, 'IntervalTree']]:
    """Single-pass GTF load. Returns (gene_trees, exon_trees).

    gene_trees: gene-body envelope (min start, max end) per gene per chromosome.
    exon_trees: exon-level intervals, used for insertion-site context queries.
    """
    if not INTERVALTREE_OK:
        sys.exit('ERROR: intervaltree is required for translocation annotation.\n'
                 '       Install with:  pip install intervaltree')

    gene_bounds: Dict[str, Dict[str, Tuple[int, int]]] = defaultdict(dict)
    exon_ivals:  Dict[str, List[Tuple[int, int, str]]] = defaultdict(list)

    GENE_RE    = re.compile(r'gene(?:_name)?\s+"([^"]+)"')
    GENE_ID_RE = re.compile(r'gene_id\s+"([^"]+)"')

    opener = gzip.open if path.endswith('.gz') else open
    sys.stderr.write(f'Loading GTF intervals: {path}\n')
    with opener(path, 'rt', encoding='latin-1') as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            cols = line.rstrip('\n').split('\t')
            if len(cols) < 9:
                continue
            chrom, _, feat, s, e, _, _, _, attrs = cols
            if feat not in ('gene', 'transcript', 'exon'):
                continue
            m = GENE_RE.search(attrs) or GENE_ID_RE.search(attrs)
            if not m:
                continue
            gene = m.group(1)
            s0, e0 = int(s) - 1, int(e)
            if feat in ('gene', 'transcript'):
                bounds = gene_bounds[chrom]
                if gene not in bounds:
                    bounds[gene] = (s0, e0)
                else:
                    prev = bounds[gene]
                    bounds[gene] = (min(prev[0], s0), max(prev[1], e0))
            else:
                exon_ivals[chrom].append((s0, e0, gene))

    gene_trees: Dict[str, IntervalTree] = {}
    n_genes = 0
    for chrom, genes in gene_bounds.items():
        tree = IntervalTree()
        for gene, (start, end) in genes.items():
            if start < end:
                tree[start:end] = gene
        gene_trees[chrom] = tree
        n_genes += len(genes)

    exon_trees: Dict[str, IntervalTree] = {}
    n_exons = 0
    for chrom, ivals in exon_ivals.items():
        tree = IntervalTree()
        for s0, e0, gene in ivals:
            if s0 < e0:
                tree[s0:e0] = gene
                n_exons += 1
        exon_trees[chrom] = tree

    sys.stderr.write(f'  {n_genes} gene intervals, {n_exons} exon intervals '
                     f'on {len(gene_trees)} chromosomes\n')
    return gene_trees, exon_trees


def load_gtf_gene_intervals(path: str) -> Dict[str, 'IntervalTree']:
    """Return gene-body interval trees (wrapper around load_gtf_intervals)."""
    gene_trees, _ = load_gtf_intervals(path)
    return gene_trees


def genes_at_locus(
    trees: Dict[str, 'IntervalTree'], chrom: str, pos: int, window: int
) -> List[str]:
    """Return sorted gene symbols within [pos-window, pos+window] (1-based pos)."""
    tree = trees.get(chrom) or trees.get(chrom.lstrip('chr'))
    if tree is None:
        return []
    start = max(0, pos - 1 - window)
    end = pos + window
    hits = tree.overlap(start, end)
    return sorted({iv.data for iv in hits})


def genes_in_interval(
    trees: Dict[str, 'IntervalTree'], chrom: str, start0: int, end0: int
) -> List[str]:
    """Return sorted gene symbols overlapping [start0, end0) (0-based half-open)."""
    tree = trees.get(chrom) or trees.get(chrom.lstrip('chr'))
    if tree is None:
        return []
    return sorted({iv.data for iv in tree.overlap(start0, end0)})


def _insertion_site_context(
    gene_trees: Dict[str, 'IntervalTree'],
    exon_trees: Dict[str, 'IntervalTree'],
    chrom: str,
    pos: int,
    ccre_regions: Optional[Dict[str, List[Tuple[int, int, str]]]] = None,
    extra_regulatory: Optional[Dict[str, List[Tuple[int, int]]]] = None,
    regulatory_window: int = 50_000,
) -> str:
    """Return genic/coding, genic/noncoding, nongenic/regulatory, or nongenic/no-regulatory.

    Regulatory is determined by (in order):
      1. Overlap with cCRE regions (ENCODE cCREs, loaded via --regulatory).
      2. Overlap with extra regulatory BED (FANTOM5, loaded via --regulatory-extra).
      3. Proximity within --regulatory-window bp of any gene body (default 50 kb).
    """
    pos0 = pos - 1
    etree = exon_trees.get(chrom) or exon_trees.get(chrom.lstrip('chr'))
    if etree:
        if etree.overlap(pos0, pos0 + 1):
            return 'genic/coding'
    gtree = gene_trees.get(chrom) or gene_trees.get(chrom.lstrip('chr'))
    if gtree:
        if gtree.overlap(pos0, pos0 + 1):
            return 'genic/noncoding'
    # Intergenic: check cCREs
    if ccre_regions is not None and ccre_labels_at(ccre_regions, chrom, pos):
        return 'nongenic/regulatory'
    # Check extra regulatory BED (FANTOM5 etc.)
    if extra_regulatory is not None and _overlaps_bed(extra_regulatory, chrom, pos):
        return 'nongenic/regulatory'
    # Gene proximity fallback
    if regulatory_window > 0 and gtree:
        w_start = max(0, pos0 - regulatory_window)
        w_end = pos0 + regulatory_window + 1
        if gtree.overlap(w_start, w_end):
            return 'nongenic/regulatory'
    return 'nongenic/no-regulatory'


def _compute_insertion_size(row: Dict[str, str]) -> str:
    """Return donor segment size in bp, or '.' if not determinable."""
    def _int(s: str) -> int:
        try:
            return int(s) if s not in ('.', '', None) else 0
        except (ValueError, TypeError):
            return 0
    d1 = _int(row.get('delta_chrom1', '.'))
    d2 = _int(row.get('delta_chrom2', '.'))
    size = max(d1, d2)
    return str(size) if size > 0 else '.'


def _parse_info(info_str: str) -> Dict[str, str]:
    """Parse a VCF INFO string into a dict (flags map to the string 'True')."""
    d: Dict[str, str] = {}
    for item in info_str.split(';'):
        if '=' in item:
            k, v = item.split('=', 1)
            d[k] = v
        else:
            d[item] = 'True'
    return d


# ---------------------------------------------------------------------------
# Parse genes from inversions description column
# ---------------------------------------------------------------------------

# Description examples from classify_inversions.py:
#   "gene-breaking (CDS): NIPBL,ANKRD11"
#   "intronic: SUGCT"
#   "near-gene (within 500kb): DOCK2,FOXI1"
#   "intergenic"
_DESC_GENE_RE = re.compile(r':\s*(.+)$')


def genes_from_description(description: str) -> List[str]:
    """Extract gene symbols from a classify_inversions.py description string."""
    if not description or description.strip() == 'intergenic':
        return []
    m = _DESC_GENE_RE.search(description)
    if not m:
        return []
    return [g.strip() for g in m.group(1).split(',') if g.strip()]


# ---------------------------------------------------------------------------
# Format GenCC hits
# ---------------------------------------------------------------------------

def format_gencc(genes: List[str], gencc_db: Dict[str, List]) -> str:
    """Return pipe-separated 'GENE:Disease(MOI)[Class]' strings, or '.'."""
    parts = []
    for gene in genes:
        for dis, moi, cls in gencc_db.get(gene, []):
            parts.append(f'{gene}:{dis}({moi})[{cls}]')
    return ' | '.join(parts) if parts else '.'


# ---------------------------------------------------------------------------
# VCF annotation (exonic_del / exonic_ins)
# ---------------------------------------------------------------------------

def _annotate_vcf(
    in_path: str,
    out_path: str,
    gencc_db: Dict,
    gtf_path: Optional[str],
    gc_window: int,
    segdup_regions: Optional[Dict] = None,
    repeat_regions: Optional[Dict] = None,
    simple_repeat_regions: Optional[Dict] = None,
    region_flank: int = 100,
) -> None:
    """Annotate an exonic_del or exonic_ins VCF with genes and GenCC hits.

    Genes are identified by GTF interval overlap of the variant span (deletions)
    or insertion site (insertions). GC fractions are taken directly from the
    GC_BP1/GC_BP2 (deletions) or GC_BP (insertions) INFO fields written by the
    filter scripts — no reference FASTA needed here.
    """
    if not INTERVALTREE_OK:
        sys.exit('ERROR: intervaltree is required for VCF annotation.\n'
                 '       Install with:  pip install intervaltree')
    if not gtf_path or not os.path.exists(gtf_path):
        sys.exit('ERROR: --gtf is required for VCF annotation.')
    gene_trees = load_gtf_gene_intervals(gtf_path)

    opener = gzip.open if in_path.endswith('.gz') else open
    records = []
    svtype = None

    with opener(in_path, 'rt', encoding='latin-1') as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            cols = line.rstrip('\n').split('\t')
            if len(cols) < 8:
                continue
            chrom, pos_str, vid, _ref, _alt, qual, filt, info_str = cols[:8]
            info = _parse_info(info_str)
            if svtype is None:
                svtype = info.get('SVTYPE', 'DEL')
            records.append((chrom, int(pos_str), vid, qual, filt, info))

    if not records:
        sys.stderr.write('WARNING: No VCF records found.\n')
        return

    is_ins = (svtype == 'INS')
    add_repeat = segdup_regions is not None or repeat_regions is not None or simple_repeat_regions is not None

    if is_ins:
        fieldnames = ['chrom', 'pos', 'svlen', 'vcf_id', 'qual', 'filter',
                      'exon_num', 'exon_position', 'gc_bp', 'genes', 'gencc_hits']
    else:
        fieldnames = ['chrom', 'pos', 'end', 'svlen', 'vcf_id', 'qual', 'filter',
                      'exon_num', 'exon_position', 'gc_bp1', 'gc_bp2', 'genes', 'gencc_hits']
    if add_repeat:
        fieldnames += ['bp1_repeat', 'bp2_repeat']

    out_fh = open(out_path, 'w', newline='', encoding='utf-8') if out_path != '-' else sys.stdout
    writer = csv.DictWriter(out_fh, fieldnames=fieldnames, delimiter='\t',
                            lineterminator='\n', extrasaction='ignore')
    writer.writeheader()

    n_total = n_hit = 0
    for chrom, pos, vid, qual, filt, info in records:
        n_total += 1
        exon_num = info.get('EXON_NUM', '.')
        exon_position = info.get('EXON_POSITION', '.')

        if is_ins:
            genes = genes_in_interval(gene_trees, chrom, pos - 1, pos)
            row: Dict[str, str] = {
                'chrom': chrom, 'pos': str(pos),
                'svlen': info.get('SVLEN', '.'),
                'vcf_id': vid, 'qual': qual, 'filter': filt,
                'exon_num': exon_num, 'exon_position': exon_position,
                'gc_bp': info.get('GC_BP', '.'),
            }
            if add_repeat:
                row['bp1_repeat'] = breakend_repeat_context(
                    chrom, pos, segdup_regions, repeat_regions,
                    simple_repeat_regions=simple_repeat_regions, flank=region_flank)
                row['bp2_repeat'] = '.'
        else:
            end = int(info.get('END', pos))
            genes = genes_in_interval(gene_trees, chrom, pos - 1, end)
            row = {
                'chrom': chrom, 'pos': str(pos), 'end': str(end),
                'svlen': info.get('SVLEN', '.'),
                'vcf_id': vid, 'qual': qual, 'filter': filt,
                'exon_num': exon_num, 'exon_position': exon_position,
                'gc_bp1': info.get('GC_BP1', '.'),
                'gc_bp2': info.get('GC_BP2', '.'),
            }
            if add_repeat:
                row['bp1_repeat'] = breakend_repeat_context(
                    chrom, pos, segdup_regions, repeat_regions,
                    simple_repeat_regions=simple_repeat_regions, flank=region_flank)
                row['bp2_repeat'] = breakend_repeat_context(
                    chrom, end, segdup_regions, repeat_regions,
                    simple_repeat_regions=simple_repeat_regions, flank=region_flank)

        hits = format_gencc(genes, gencc_db)
        if hits != '.':
            n_hit += 1
        row['genes'] = ','.join(genes) if genes else '.'
        row['gencc_hits'] = hits
        writer.writerow(row)

    if out_fh is not sys.stdout:
        out_fh.close()
    sys.stderr.write(f'Annotated {n_total} variants; {n_hit} have GenCC hits.\n')


# ---------------------------------------------------------------------------
# Format detection
# ---------------------------------------------------------------------------

INVERSIONS_COLS  = {'chrom', 'start_1based', 'end_1based', 'description'}
TRANSLOC_COLS    = {'chrom1', 'pos1_j1', 'chrom2', 'pos2_j1'}


def detect_format(header: List[str]) -> str:
    cols = set(header)
    if INVERSIONS_COLS.issubset(cols):
        return 'inversions'
    if TRANSLOC_COLS.issubset(cols):
        return 'translocations'
    sys.exit(
        'ERROR: Could not detect input format.\n'
        f'  Header columns: {header}\n'
        f'  Expected for inversions:     {sorted(INVERSIONS_COLS)}\n'
        f'  Expected for translocations: {sorted(TRANSLOC_COLS)}'
    )


# ---------------------------------------------------------------------------
# Main annotation logic
# ---------------------------------------------------------------------------

def annotate(
    in_path: str,
    out_path: str,
    gencc_db: Dict,
    gtf_path: Optional[str],
    window: int,
    ref_path: Optional[str] = None,
    gc_window: int = 100,
    segdup_regions: Optional[Dict] = None,
    repeat_regions: Optional[Dict] = None,
    simple_repeat_regions: Optional[Dict] = None,
    region_flank: int = 100,
    cytoband: Optional[Dict] = None,
    ccre_regions: Optional[Dict[str, List[Tuple[int, int, str]]]] = None,
    extra_regulatory: Optional[Dict[str, List[Tuple[int, int]]]] = None,
    regulatory_window: int = 50_000,
    gh_regions: Optional[Dict[str, List[GHEntry]]] = None,
    gh_min_gene_score: float = 1.0,
) -> None:
    if in_path.endswith(('.vcf', '.vcf.gz')):
        _annotate_vcf(in_path, out_path, gencc_db, gtf_path, gc_window,
                      segdup_regions=segdup_regions, repeat_regions=repeat_regions,
                      simple_repeat_regions=simple_repeat_regions, region_flank=region_flank)
        return

    opener = gzip.open if in_path.endswith('.gz') else open

    fasta = None
    if ref_path and PYSAM_OK:
        try:
            fasta = pysam.FastaFile(ref_path)
        except Exception as exc:
            sys.stderr.write(f'WARNING: Could not open reference for GC annotation: {exc}\n')
    elif ref_path and not PYSAM_OK:
        sys.stderr.write('WARNING: pysam not available — GC annotation skipped.\n')

    add_repeat = segdup_regions is not None or repeat_regions is not None or simple_repeat_regions is not None

    with opener(in_path, 'rt', newline='', encoding='latin-1') as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        header = reader.fieldnames or []
        fmt = detect_format(header)
        sys.stderr.write(f'Detected format: {fmt}\n')

        # Load GTF only if needed
        gene_trees = None
        exon_trees = None
        if fmt == 'translocations':
            if not gtf_path or not os.path.exists(gtf_path):
                sys.exit('ERROR: --gtf is required for translocation annotation.')
            gene_trees, exon_trees = load_gtf_intervals(gtf_path)

        gc_cols = ['gc_bp1', 'gc_bp2'] if fasta else []
        repeat_cols = ['bp1_repeat', 'bp2_repeat', 'repeat_risk'] if add_repeat else []
        iscn_cols = ['iscn'] if cytoband is not None else []
        insertion_cols = (
            ['insertion_size', 'donor_genes', 'segment_genes', 'insertion_site_genes',
             'insertion_site_context', 'insertion_site_ccre_types',
             'gh_element_types', 'gh_element_ids', 'gh_element_score',
             'gh_connected_genes', 'gh_disrupted_loops']
            if fmt == 'translocations' else []
        )

        # Build gene position map for GeneHancer loop disruption lookups (O(1) per gene)
        gene_pos_map: Dict[str, Tuple[str, int, int]] = {}
        if gh_regions and gene_trees:
            for g_chrom, tree in gene_trees.items():
                for iv in tree:
                    if iv.data not in gene_pos_map:
                        gene_pos_map[iv.data] = (g_chrom, iv.begin, iv.end)
        out_header = header + ['genes', 'gencc_hits'] + insertion_cols + gc_cols + repeat_cols + iscn_cols

        out_fh = open(out_path, 'w', newline='', encoding='utf-8') if out_path != '-' else sys.stdout
        writer = csv.DictWriter(out_fh, fieldnames=out_header, delimiter='\t',
                                lineterminator='\n')
        writer.writeheader()

        n_total = n_hit = 0
        for row in reader:
            n_total += 1

            if fmt == 'inversions':
                genes = genes_from_description(row.get('description', ''))
                chrom = row['chrom']
                bp1, bp2 = int(row['start_1based']), int(row['end_1based'])
                if fasta:
                    gc1 = gc_fraction(fasta, chrom, bp1, gc_window)
                    gc2 = gc_fraction(fasta, chrom, bp2, gc_window)
                if add_repeat:
                    row['bp1_repeat'] = breakend_repeat_context(
                        chrom, bp1, segdup_regions, repeat_regions,
                        simple_repeat_regions=simple_repeat_regions, flank=region_flank)
                    row['bp2_repeat'] = breakend_repeat_context(
                        chrom, bp2, segdup_regions, repeat_regions,
                        simple_repeat_regions=simple_repeat_regions, flank=region_flank)
                    row['repeat_risk'] = repeat_risk_flag(
                        row['bp1_repeat'], row['bp2_repeat'], row.get('filter_str', ''))
            else:
                # translocations: genes at both breakpoints
                c1, p1 = row['chrom1'], int(row['pos1_j1'])
                c2, p2 = row['chrom2'], int(row['pos2_j1'])
                g1 = genes_at_locus(gene_trees, c1, p1, window)
                g2 = genes_at_locus(gene_trees, c2, p2, window)
                # deduplicate while preserving chrom1-first order
                seen_g: Set[str] = set()
                genes = []
                for g in g1 + g2:
                    if g not in seen_g:
                        genes.append(g)
                        seen_g.add(g)
                if fasta:
                    gc1 = gc_fraction(fasta, c1, p1, gc_window)
                    gc2 = gc_fraction(fasta, c2, p2, gc_window)
                if add_repeat:
                    row['bp1_repeat'] = breakend_repeat_context(
                        c1, p1, segdup_regions, repeat_regions,
                        simple_repeat_regions=simple_repeat_regions, flank=region_flank)
                    row['bp2_repeat'] = breakend_repeat_context(
                        c2, p2, segdup_regions, repeat_regions,
                        simple_repeat_regions=simple_repeat_regions, flank=region_flank)
                    row['repeat_risk'] = repeat_risk_flag(
                        row['bp1_repeat'], row['bp2_repeat'], row.get('filter_str', ''))
                # Insertion-specific columns
                sv_class = row.get('class', '')
                if 'INSERTION' in sv_class:
                    # Donor segment and insertion site. For INTERCHROM_INSERTION
                    # the donor may be chrom1 or chrom2 (see
                    # _interchrom_insertion_sides); otherwise the donor segment
                    # is pos1_j1..pos1_j2 on chrom1 and the site is pos2_j1.
                    if sv_class == 'INTERCHROM_INSERTION':
                        site_c, site_p_str, don_c, don_pa_str, don_pb_str = \
                            _interchrom_insertion_sides(row)
                    else:
                        site_c, site_p_str = c2, row['pos2_j1']
                        don_c, don_pa_str, don_pb_str = c1, row['pos1_j1'], row.get('pos1_j2', '.')
                    site_p = int(site_p_str)
                    don_pa = int(don_pa_str)
                    don_pb = int(don_pb_str) if don_pb_str not in ('.', '') else None
                    row['insertion_size'] = _compute_insertion_size(row)
                    # donor_genes: genes near both donor-segment endpoints
                    d_genes: List[str] = genes_at_locus(gene_trees, don_c, don_pa, window)
                    d_seen: Set[str] = set(d_genes)
                    if don_pb is not None:
                        for g in genes_at_locus(gene_trees, don_c, don_pb, window):
                            if g not in d_seen:
                                d_genes.append(g)
                                d_seen.add(g)
                    row['donor_genes'] = ','.join(d_genes) if d_genes else '.'
                    # segment_genes: gene bodies spanning the entire donor segment
                    if don_pb is not None:
                        seg_s = min(don_pa, don_pb) - 1  # 0-based
                        seg_e = max(don_pa, don_pb)
                        seg_g = genes_in_interval(gene_trees, don_c, seg_s, seg_e)
                        row['segment_genes'] = ','.join(seg_g) if seg_g else '.'
                    else:
                        row['segment_genes'] = '.'
                    # insertion_site_genes: genes near the insertion site
                    site_genes = genes_at_locus(gene_trees, site_c, site_p, window)
                    row['insertion_site_genes'] = ','.join(site_genes) if site_genes else '.'
                    # insertion_site_ccre_types: ENCODE cCRE label(s) at the insertion site
                    ccre_lbls = ccre_labels_at(ccre_regions, site_c, site_p) if ccre_regions else []
                    row['insertion_site_ccre_types'] = ','.join(ccre_lbls) if ccre_lbls else '.'
                    # insertion_site_context: 4-category genomic context at the insertion site
                    row['insertion_site_context'] = _insertion_site_context(
                        gene_trees, exon_trees, site_c, site_p,
                        ccre_regions=ccre_regions,
                        extra_regulatory=extra_regulatory,
                        regulatory_window=regulatory_window)
                    # GeneHancer loop annotation at the insertion site
                    if gh_regions:
                        (row['gh_element_types'], row['gh_element_ids'],
                         row['gh_element_score'], row['gh_connected_genes'],
                         row['gh_disrupted_loops']) = gh_annotate_insertion(
                            gh_regions, gene_pos_map, site_c, site_p, gh_min_gene_score)
                    else:
                        for col in ('gh_element_types', 'gh_element_ids', 'gh_element_score',
                                    'gh_connected_genes', 'gh_disrupted_loops'):
                            row[col] = '.'
                else:
                    row['insertion_size'] = '.'
                    row['donor_genes'] = '.'
                    row['segment_genes'] = '.'
                    row['insertion_site_genes'] = '.'
                    row['insertion_site_context'] = '.'
                    row['insertion_site_ccre_types'] = '.'
                    for col in ('gh_element_types', 'gh_element_ids', 'gh_element_score',
                                'gh_connected_genes', 'gh_disrupted_loops'):
                        row[col] = '.'

            hits = format_gencc(genes, gencc_db)
            if hits != '.':
                n_hit += 1

            row['genes']      = ','.join(genes) if genes else '.'
            row['gencc_hits'] = hits
            if fasta:
                row['gc_bp1'] = str(gc1) if gc1 is not None else '.'
                row['gc_bp2'] = str(gc2) if gc2 is not None else '.'
            if cytoband is not None:
                row['iscn'] = make_iscn(row, cytoband)
            writer.writerow(row)

        if out_fh is not sys.stdout:
            out_fh.close()
    if fasta:
        fasta.close()

    sys.stderr.write(
        f'Annotated {n_total} variants; {n_hit} have GenCC hits.\n'
    )


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main() -> None:
    here = os.path.dirname(os.path.abspath(__file__))

    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument('input', help='Pipeline TSV (*.balanced_translocations.tsv or '
                                  '*.balanced_insertions.tsv), a legacy inversions TSV, '
                                  'or an exonic_del / exonic_ins VCF')
    ap.add_argument('-o', '--output', default='-',
                    help='Output TSV (default: stdout)')
    ap.add_argument('--gtf', default=os.path.join(here, 'MANE.GRCh38.v1.5.refseq_genomic.gtf.gz'),
                    help='MANE GTF (required for translocations; default: %(default)s)')
    ap.add_argument('--gencc', default=os.path.join(here, 'gencc.csv.gz'),
                    help='GenCC CSV (default: %(default)s)')
    ap.add_argument('--window', type=int, default=200_000,
                    help='bp window around each translocation breakpoint for gene lookup '
                         '(default: 200000)')
    ap.add_argument('--min-classification', default='Moderate',
                    choices=list(CLASSIFICATION_RANK),
                    help='Minimum GenCC classification to report (default: Moderate)')
    ap.add_argument('--ref', default=None,
                    help='Reference FASTA (must be .fai indexed). '
                         'Enables gc_bp1/gc_bp2 columns. Requires pysam.')
    ap.add_argument('--gc-window', type=int, default=100,
                    help='Bases on each side of each breakpoint for GC fraction '
                         '(default: 100).')
    ap.add_argument('--segdups', default=None,
                    help='Segmental duplications BED (.bed or .bed.gz). Adds "segdup" '
                         'to bp1_repeat / bp2_repeat. Giving any of --segdups, --repeats '
                         'or --simple-repeats adds the bp1_repeat / bp2_repeat columns '
                         '("segdup", "simple_repeat", "repeat", \';\'-joined, or ".") '
                         'and, for TSV inputs, repeat_risk.')
    ap.add_argument('--repeats', default=None,
                    help='Repeat/transposon regions BED (.bed or .bed.gz). Adds "repeat" '
                         'to bp1_repeat / bp2_repeat on raw BED overlap, independent of '
                         'filter_str (unlike detect_balanced_translocations.py, TE '
                         'overlap is not gated on LOW_MAPPABILITY).')
    ap.add_argument('--simple-repeats', default=None,
                    help='Simple tandem repeat / low-complexity / satellite BED '
                         '(.bed or .bed.gz). Adds "simple_repeat" to bp1_repeat / '
                         'bp2_repeat on raw BED overlap.')
    ap.add_argument('--region-flank', type=int, default=100,
                    help='bp flank around each breakpoint used for bp1_repeat/bp2_repeat '
                         'BED overlap checks (default: 100, matching '
                         'detect_balanced_translocations.py\'s --region-flank default).')
    ap.add_argument('--cytoband', default=None,
                    help='UCSC cytoBand file (cytoBand.hg38.txt or .gz). '
                         'Enables the iscn column with ISCN 2020 nomenclature '
                         '(e.g. t(10;12)(q22.3;q22.1) for translocations, '
                         'inv(5)(p21q23) for inversions).')
    ap.add_argument('--regulatory', default=None,
                    help='ENCODE cCREs BED (col 5 = cCRE type label: PLS/pELS/dELS/CA-*). '
                         'Intergenic insertion sites overlapping these regions are '
                         'classified as nongenic/regulatory and the matching labels '
                         'appear in insertion_site_ccre_types.')
    ap.add_argument('--regulatory-extra', default=None,
                    help='Secondary regulatory BED (e.g. FANTOM5 enhancers). '
                         'Simple overlap; no labels extracted. Combined with '
                         '--regulatory for the nongenic/regulatory classification.')
    ap.add_argument('--regulatory-window', type=int, default=50_000,
                    help='Distance (bp) from any gene body used as a regulatory proxy '
                         'when the insertion site is intergenic and outside any '
                         'explicit regulatory BED. Set to 0 to disable the '
                         'proximity fallback (default: 50000).')
    ap.add_argument('--genehancer', default=None,
                    help='Pre-processed 7-column GeneHancer BED (.bed or .bed.gz; see '
                         'resources/README.md for the format). Enables gh_element_types, '
                         'gh_element_ids, gh_element_score, gh_connected_genes and '
                         'gh_disrupted_loops for insertions.')
    ap.add_argument('--gh-score-min', type=float, default=1.0,
                    help='Minimum GeneHancer gene interaction score for reporting '
                         'connected genes and loop disruptions (default: 1.0).')
    args = ap.parse_args()

    if not os.path.exists(args.input):
        sys.exit(f'ERROR: input file not found: {args.input}')
    if not os.path.exists(args.gencc):
        sys.exit(f'ERROR: GenCC file not found: {args.gencc}')

    segdup_regions = None
    if args.segdups:
        try:
            segdup_regions = load_bed_regions(args.segdups)
            sys.stderr.write(f'Loaded segdup regions: {args.segdups} '
                             f'({sum(len(v) for v in segdup_regions.values())} intervals)\n')
        except Exception as e:
            sys.stderr.write(f'WARNING: could not load segdup BED: {e}\n')

    repeat_regions = None
    if args.repeats:
        try:
            repeat_regions = load_bed_regions(args.repeats)
            sys.stderr.write(f'Loaded repeat regions: {args.repeats} '
                             f'({sum(len(v) for v in repeat_regions.values())} intervals)\n')
        except Exception as e:
            sys.stderr.write(f'WARNING: could not load repeat BED: {e}\n')

    simple_repeat_regions = None
    if args.simple_repeats:
        try:
            simple_repeat_regions = load_bed_regions(args.simple_repeats)
            sys.stderr.write(f'Loaded simple-repeat regions: {args.simple_repeats} '
                             f'({sum(len(v) for v in simple_repeat_regions.values())} intervals)\n')
        except Exception as e:
            sys.stderr.write(f'WARNING: could not load simple-repeat BED: {e}\n')

    ccre_regions = None
    if args.regulatory:
        try:
            ccre_regions = load_ccre_bed(args.regulatory)
            sys.stderr.write(f'Loaded cCRE regions: {args.regulatory} '
                             f'({sum(len(v) for v in ccre_regions.values())} intervals)\n')
        except Exception as e:
            sys.stderr.write(f'WARNING: could not load cCRE BED: {e}\n')

    extra_regulatory = None
    if args.regulatory_extra:
        try:
            extra_regulatory = load_bed_regions(args.regulatory_extra)
            sys.stderr.write(f'Loaded extra regulatory regions: {args.regulatory_extra} '
                             f'({sum(len(v) for v in extra_regulatory.values())} intervals)\n')
        except Exception as e:
            sys.stderr.write(f'WARNING: could not load extra regulatory BED: {e}\n')

    gh_regions = None
    if args.genehancer:
        try:
            sys.stderr.write(f'Loading GeneHancer: {args.genehancer}\n')
            gh_regions = load_genehancer_bed(args.genehancer)
            n_gh = sum(len(v) for v in gh_regions.values())
            sys.stderr.write(f'  {n_gh:,} GeneHancer elements on '
                             f'{len(gh_regions)} chromosomes\n')
        except Exception as e:
            sys.stderr.write(f'WARNING: could not load GeneHancer BED: {e}\n')

    sys.stderr.write(f'Loading GenCC (min classification: {args.min_classification}): {args.gencc}\n')
    gencc_db = load_gencc(args.gencc, min_classification=args.min_classification)
    sys.stderr.write(f'  {len(gencc_db)} genes with qualifying entries\n')

    cytoband = None
    if args.cytoband:
        try:
            cytoband = load_cytoband(args.cytoband)
            sys.stderr.write(f'Loaded cytoband: {args.cytoband} '
                             f'({sum(len(v) for v in cytoband.values())} bands)\n')
        except Exception as e:
            sys.stderr.write(f'WARNING: could not load cytoband file: {e}\n')

    annotate(
        in_path=args.input,
        out_path=args.output,
        gencc_db=gencc_db,
        gtf_path=args.gtf,
        window=args.window,
        ref_path=args.ref,
        gc_window=args.gc_window,
        segdup_regions=segdup_regions,
        repeat_regions=repeat_regions,
        simple_repeat_regions=simple_repeat_regions,
        region_flank=args.region_flank,
        cytoband=cytoband,
        ccre_regions=ccre_regions,
        extra_regulatory=extra_regulatory,
        regulatory_window=args.regulatory_window,
        gh_regions=gh_regions,
        gh_min_gene_score=args.gh_score_min,
    )


if __name__ == '__main__':
    main()
