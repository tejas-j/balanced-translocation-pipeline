#!/usr/bin/env python3
"""
detect_unbalanced_translocations.py

Detect unbalanced translocations by cross-referencing:
  - Interchromosomal BND pairs from the SV VCF (junction evidence)
  - LOSS and GAIN records from the CNV VCF (copy-number evidence)

An unbalanced translocation is called when an interchromosomal BND pair has:
  - A LOSS on one chromosome that contains that BND or has a boundary within
    --window bp of it
  - A GAIN on the other chromosome that contains that BND or has a boundary
    within --window bp of it

Classified as TERMINAL_UNBALANCED_TRANSLOCATION when the LOSS or GAIN extends
within --terminal-window bp of the chromosome end; otherwise UNBALANCED_TRANSLOCATION.

Algorithm:
  1. Read PASS CNV records (SVTYPE=CNV, GAIN or LOSS in ID, size >= --min-cnv-size)
     from the CNV VCF.
  2. Read interchromosomal PASS BND pairs from the SV VCF (MATEID-linked).
  3. For each BND pair, check whether a LOSS on chrom1 and a GAIN on chrom2
     (or vice versa) each contain the BND position or have a boundary within
     --window bp of it.
  4. Report the best-matching CNV pair (closest CNV to each BND; distance 0
     when the BND lies inside the CNV).

Usage:
  python detect_unbalanced_translocations.py cnv_sv.vcf.gz \\
      --sv-vcf sv.vcf.gz \\
      --output sample.unbalanced_translocations.tsv
"""

import argparse
import csv
import gzip
import re
import sys
from bisect import bisect_right
from collections import defaultdict
from dataclasses import dataclass
from typing import Dict, List, Optional, Set, Tuple


# ---------------------------------------------------------------------------
# Data structures
# ---------------------------------------------------------------------------

@dataclass
class CnvRecord:
    chrom: str
    start: int   # 1-based POS from VCF
    end: int     # END from INFO
    size: int
    vid: str
    cnv_type: str   # 'LOSS' or 'GAIN'
    filter_str: str


@dataclass
class BndPair:
    chrom1: str
    pos1: int
    chrom2: str
    pos2: int
    id1: str
    id2: str
    filter_str: str


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _parse_info(info_str: str) -> Dict[str, str]:
    d: Dict[str, str] = {}
    for item in info_str.split(';'):
        if '=' in item:
            k, v = item.split('=', 1)
            d[k] = v
        else:
            d[item] = 'True'
    return d


def _load_bed_intervals(bed_path: str) -> Dict[str, List[Tuple[int, int]]]:
    """Load a BED file into {chrom: sorted [(start, end), ...]}."""
    intervals: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    opener = gzip.open if bed_path.endswith('.gz') else open
    with opener(bed_path, 'rt', encoding='latin-1') as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            cols = line.rstrip('\n').split('\t')
            if len(cols) < 3:
                continue
            chrom, start, end = cols[0], int(cols[1]), int(cols[2])
            intervals[chrom].append((start, end))
    for ch in intervals:
        intervals[ch].sort()
    return dict(intervals)


def _in_bed(intervals: Dict[str, List[Tuple[int, int]]], chrom: str, pos: int,
            window: int = 0) -> bool:
    """Return True if pos (1-based) falls within any interval ± window on chrom."""
    ivals = intervals.get(chrom) or intervals.get(chrom.lstrip('chr')) or []
    if not ivals:
        return False
    starts = [s for s, _e in ivals]
    # Check up to 2 candidate intervals (the one before pos and the one at/after)
    idx = bisect_right(starts, pos + window) - 1
    for k in range(max(0, idx - 1), min(len(ivals), idx + 2)):
        s, e = ivals[k]
        if s - window <= pos <= e + window:
            return True
    return False


def _parse_contig_lengths(vcf_path: str) -> Dict[str, int]:
    """Extract primary-contig lengths from VCF ##contig header lines."""
    lengths: Dict[str, int] = {}
    opener = gzip.open if vcf_path.endswith('.gz') else open
    with opener(vcf_path, 'rt', encoding='latin-1') as fh:
        for line in fh:
            if not line.startswith('#'):
                break
            if not line.startswith('##contig='):
                continue
            m_id  = re.search(r'ID=([^,>]+)', line)
            m_len = re.search(r'length=(\d+)', line)
            if m_id and m_len:
                cid = m_id.group(1)
                # Only primary contigs (no underscores = no alt/random/fix)
                if '_' not in cid:
                    lengths[cid] = int(m_len.group(1))
    return lengths


PRIMARY_CHROMS = frozenset(
    [f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY', 'chrM'] +
    [str(i) for i in range(1, 23)] + ['X', 'Y', 'M', 'MT']
)

# ---------------------------------------------------------------------------
# Read CNV records
# ---------------------------------------------------------------------------

def read_cnv_records(cnv_vcf: str, min_size: int) -> List[CnvRecord]:
    """Read PASS GAIN/LOSS CNV segments (SVTYPE=CNV) from the CNV VCF."""
    records: List[CnvRecord] = []
    opener = gzip.open if cnv_vcf.endswith('.gz') else open
    with opener(cnv_vcf, 'rt', encoding='latin-1') as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            cols = line.rstrip('\n').split('\t')
            if len(cols) < 8:
                continue
            chrom, pos_str, vid, _ref, _alt, _qual, filt, info_str = cols[:8]

            if chrom not in PRIMARY_CHROMS:
                continue
            if filt not in ('PASS', '.'):
                continue

            vid_upper = vid.upper()
            if 'GAIN' in vid_upper:
                cnv_type = 'GAIN'
            elif 'LOSS' in vid_upper:
                cnv_type = 'LOSS'
            else:
                continue

            info = _parse_info(info_str)
            if info.get('SVTYPE') != 'CNV':
                continue

            try:
                start = int(pos_str)
                end   = int(info['END'])
            except (KeyError, ValueError):
                continue

            size = abs(end - start)
            if size < min_size:
                continue

            records.append(CnvRecord(
                chrom=chrom, start=start, end=end, size=size,
                vid=vid, cnv_type=cnv_type, filter_str=filt,
            ))

    n_loss = sum(1 for r in records if r.cnv_type == 'LOSS')
    n_gain = sum(1 for r in records if r.cnv_type == 'GAIN')
    sys.stderr.write(f'  CNV records: {n_loss} LOSS, {n_gain} GAIN '
                     f'(PASS, SVTYPE=CNV, size >= {min_size} bp)\n')
    return records


# ---------------------------------------------------------------------------
# Read BND pairs
# ---------------------------------------------------------------------------

def read_bnd_pairs(sv_vcf: str) -> List[BndPair]:
    """Read PASS interchromosomal BND pairs (MATEID-linked) from the SV VCF."""
    bnds: Dict[str, Tuple[str, int, str, str]] = {}
    opener = gzip.open if sv_vcf.endswith('.gz') else open
    with opener(sv_vcf, 'rt', encoding='latin-1') as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            cols = line.rstrip('\n').split('\t')
            if len(cols) < 8:
                continue
            chrom, pos_str, vid, _ref, _alt, _qual, filt, info_str = cols[:8]
            if chrom not in PRIMARY_CHROMS:
                continue
            if filt not in ('PASS', '.'):
                continue
            info = _parse_info(info_str)
            if info.get('SVTYPE') != 'BND':
                continue
            mate_id = info.get('MATEID', '')
            if not mate_id:
                continue
            bnds[vid] = (chrom, int(pos_str), mate_id, filt)

    seen: set = set()
    pairs: List[BndPair] = []
    for vid, (chrom1, pos1, mate_id, filt) in bnds.items():
        if vid in seen or mate_id not in bnds:
            continue
        chrom2, pos2, _, _ = bnds[mate_id]
        if chrom1 == chrom2:
            continue  # skip intrachromosomal
        if chrom2 not in PRIMARY_CHROMS:
            continue
        seen.add(vid)
        seen.add(mate_id)
        # Canonical ordering: lower chrom first
        if chrom1 > chrom2:
            chrom1, pos1, chrom2, pos2 = chrom2, pos2, chrom1, pos1
            vid, mate_id = mate_id, vid
        pairs.append(BndPair(
            chrom1=chrom1, pos1=pos1, chrom2=chrom2, pos2=pos2,
            id1=vid, id2=mate_id, filter_str=filt,
        ))

    sys.stderr.write(f'  {len(pairs)} interchromosomal PASS BND pairs\n')
    return pairs


# ---------------------------------------------------------------------------
# CNV index and lookup
# ---------------------------------------------------------------------------

def build_cnv_index(
    records: List[CnvRecord],
) -> Dict[str, List[Tuple[int, int, int]]]:
    """Build {chrom: sorted [(start, end, record_idx), ...]} for overlap queries."""
    idx: Dict[str, List] = defaultdict(list)
    for i, r in enumerate(records):
        idx[r.chrom].append((r.start, r.end, i))
    for ch in idx:
        idx[ch].sort()
    return dict(idx)


def find_cnv_near_bnd(
    idx: Dict[str, List[Tuple[int, int, int]]],
    records: List[CnvRecord],
    chrom: str,
    pos: int,
    window: int,
    cnv_type: str,
) -> Optional[CnvRecord]:
    """Return the closest CNV of cnv_type on chrom that matches pos.

    A CNV matches if pos falls within [start - window, end + window], so a
    CNV containing pos matches however far pos is from its boundaries.
    Distance = 0 if pos is inside [start, end], else min(|pos-start|, |pos-end|).
    Returns the lowest-distance match, or None.
    """
    intervals = idx.get(chrom) or idx.get(chrom.lstrip('chr')) or []
    lo = pos - window
    hi = pos + window
    starts = [s for s, _e, _i in intervals]
    right = bisect_right(starts, hi)

    best: Optional[CnvRecord] = None
    best_dist = window + 1

    for k in range(right - 1, -1, -1):
        s, e, ridx = intervals[k]
        if e < lo:
            break
        r = records[ridx]
        if r.cnv_type != cnv_type:
            continue
        dist = 0 if s <= pos <= e else min(abs(pos - s), abs(pos - e))
        if dist < best_dist:
            best_dist = dist
            best = r

    return best


def is_terminal(cnv: CnvRecord, chrom_lengths: Dict[str, int], term_window: int) -> bool:
    """True if the CNV extends to within term_window bp of a chromosome terminus."""
    clen = chrom_lengths.get(cnv.chrom) or chrom_lengths.get('chr' + cnv.chrom) or 0
    if clen == 0:
        return False
    return cnv.end >= clen - term_window or cnv.start <= term_window


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

HEADER = [
    'event_id', 'class',
    'loss_chrom', 'loss_start', 'loss_end', 'loss_size',
    'loss_filter', 'loss_terminal',
    'gain_chrom', 'gain_start', 'gain_end', 'gain_size',
    'gain_filter', 'gain_terminal',
    'bnd_chrom1', 'bnd_pos1', 'bnd_chrom2', 'bnd_pos2',
    'bnd_ids', 'bnd_filter',
]


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument('cnv_vcf',
                    help='CNV VCF (cnv_sv.vcf.gz) — source of GAIN/LOSS records')
    ap.add_argument('--sv-vcf', required=True,
                    help='SV VCF (sv.vcf.gz) — source of BND records')
    ap.add_argument('--output', '-o', default='-',
                    help='Output TSV (default: stdout)')
    ap.add_argument('--window', type=int, default=500_000,
                    help='Max distance (bp) from BND to CNV boundary for matching '
                         '(default: 500000)')
    ap.add_argument('--min-cnv-size', type=int, default=50_000,
                    help='Minimum CNV segment size to consider (default: 50000)')
    ap.add_argument('--terminal-window', type=int, default=5_000_000,
                    help='Distance from chromosome end to label a CNV "terminal" '
                         '(default: 5000000)')
    ap.add_argument('--centromeres', default='',
                    help='BED file of centromere regions; BND pairs where either '
                         'endpoint falls inside a centromere are skipped')
    ap.add_argument('--centromere-window', type=int, default=500_000,
                    help='Padding around each centromere interval (bp) to catch '
                         'pericentromeric BNDs and fill gaps between segments '
                         '(default: 500000)')
    args = ap.parse_args()

    sys.stderr.write(f'Reading CNV records: {args.cnv_vcf}\n')
    cnv_records = read_cnv_records(args.cnv_vcf, min_size=args.min_cnv_size)

    sys.stderr.write(f'Reading BND pairs: {args.sv_vcf}\n')
    bnd_pairs = read_bnd_pairs(args.sv_vcf)

    sys.stderr.write(f'Loading contig lengths from: {args.sv_vcf}\n')
    chrom_lengths = _parse_contig_lengths(args.sv_vcf)
    sys.stderr.write(f'  {len(chrom_lengths)} primary contigs\n')

    centromere_ivs: Dict[str, List[Tuple[int, int]]] = {}
    if args.centromeres and args.centromeres != '.' and \
            __import__('os').path.isfile(args.centromeres):
        centromere_ivs = _load_bed_intervals(args.centromeres)
        sys.stderr.write(f'Loaded centromere regions from: {args.centromeres}\n')

    cnv_idx = build_cnv_index(cnv_records)

    events = []
    n_matched = 0
    n_centromere = 0
    seen_bnd: set = set()

    for pair in bnd_pairs:
        key = tuple(sorted([pair.id1, pair.id2]))
        if key in seen_bnd:
            continue

        # Skip BND pairs where either endpoint falls in a centromere
        if centromere_ivs and (
            _in_bed(centromere_ivs, pair.chrom1, pair.pos1, args.centromere_window) or
            _in_bed(centromere_ivs, pair.chrom2, pair.pos2, args.centromere_window)
        ):
            n_centromere += 1
            seen_bnd.add(key)
            continue

        matched = False
        # Try both orientations: LOSS on chrom1 + GAIN on chrom2, and vice versa
        for lc, lp, gc, gp in [
            (pair.chrom1, pair.pos1, pair.chrom2, pair.pos2),
            (pair.chrom2, pair.pos2, pair.chrom1, pair.pos1),
        ]:
            loss = find_cnv_near_bnd(cnv_idx, cnv_records, lc, lp,
                                     args.window, 'LOSS')
            gain = find_cnv_near_bnd(cnv_idx, cnv_records, gc, gp,
                                     args.window, 'GAIN')
            if loss and gain:
                n_matched += 1
                seen_bnd.add(key)
                loss_term = is_terminal(loss, chrom_lengths, args.terminal_window)
                gain_term = is_terminal(gain, chrom_lengths, args.terminal_window)
                cls = ('TERMINAL_UNBALANCED_TRANSLOCATION'
                       if (loss_term or gain_term)
                       else 'UNBALANCED_TRANSLOCATION')
                events.append({
                    'event_id':      f'UBTR_{n_matched:04d}',
                    'class':         cls,
                    'loss_chrom':    loss.chrom,
                    'loss_start':    loss.start,
                    'loss_end':      loss.end,
                    'loss_size':     loss.size,
                    'loss_filter':   loss.filter_str,
                    'loss_terminal': 'yes' if loss_term else 'no',
                    'gain_chrom':    gain.chrom,
                    'gain_start':    gain.start,
                    'gain_end':      gain.end,
                    'gain_size':     gain.size,
                    'gain_filter':   gain.filter_str,
                    'gain_terminal': 'yes' if gain_term else 'no',
                    'bnd_chrom1':    pair.chrom1,
                    'bnd_pos1':      pair.pos1,
                    'bnd_chrom2':    pair.chrom2,
                    'bnd_pos2':      pair.pos2,
                    'bnd_ids':       f'{pair.id1},{pair.id2}',
                    'bnd_filter':    pair.filter_str,
                })
                matched = True
                break

    if n_centromere:
        sys.stderr.write(f'  BND pairs skipped (centromeric): {n_centromere}\n')
    sys.stderr.write(f'Unbalanced translocation events: {len(events)}\n')

    out_fh = open(args.output, 'w', newline='') if args.output != '-' else sys.stdout
    writer = csv.DictWriter(out_fh, fieldnames=HEADER, delimiter='\t',
                            lineterminator='\n')
    writer.writeheader()
    for e in events:
        writer.writerow(e)
    if out_fh is not sys.stdout:
        out_fh.close()


if __name__ == '__main__':
    main()
