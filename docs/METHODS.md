# Methods and algorithm details

This document describes how the workflow behaves, step by step. For
installation and usage see the [README](../README.md).

## Overview

Short-read SV callers (DRAGEN, Manta) represent complex rearrangements as
collections of breakend (BND) records. Pairwise MATEID matching alone cannot
tell reciprocal topology from insertion topology for events with four or more
breakpoints, and DRAGEN can split one translocation into two orphaned 2-BND
clusters when each side carries a small deletion at the breakpoint.

The workflow uses cluster-level analysis to:

1. Group BND records by shared `EVENT` tags and spatial proximity, and
   recover translocations reported as two orphaned deletion-junctions
   (translocation-with-deletion, [§4](#4-translocation-with-deletion-twd-detection)).
2. Filter likely false positives using region-difficulty tracks and,
   optionally, CRAM read evidence.
3. Classify events by BND topology (orientation, per-chromosome spread),
   separating balanced reciprocal translocations from MEIs, dup-inv-dup
   insertions and simple interchromosomal insertions.
4. Annotate events with nearby genes (MANE v1.5), GenCC disease
   associations, regulatory context and ISCN nomenclature.
5. Optionally detect unbalanced translocations (CNV loss + gain linked by an
   interchromosomal BND) from a matched CNV VCF.

## Workflow steps

| Rule | Script | Output |
|------|--------|--------|
| `detect_balanced` | `detect_balanced_translocations.py` | `{sample}.balanced_translocations.tsv` (`BTRA_`/`BTWD_` IDs), `{sample}.balanced_insertions.tsv` (`BINS_` IDs) |
| `annotate` | `annotate_sv.py` | `{sample}.balanced_{translocations,insertions}_annotated.tsv` |
| `detect_unbalanced` | `detect_unbalanced_translocations.py` | `{sample}.unbalanced_translocations.tsv` (`UBTR_` IDs; only when `cnv_vcf` is given; not annotated) |

`detect_unbalanced` reads the SV and CNV VCFs directly and does not depend
on the other two rules.

## Event classes

| Class | Description |
|-------|-------------|
| `INTERCHROM_TRANSLOCATION` | Balanced reciprocal translocation |
| `INTERCHROM_TRANSLOCATION_WITH_DELETION` | Balanced translocation reconstructed from two orphaned 2-BND deletion-junctions ([§4](#4-translocation-with-deletion-twd-detection)) |
| `INTERCHROM_INSERTION` | Sequence from one chromosome inserted into another |
| `INTRACHROM_INSERTION` | Intrachromosomal insertion or complex rearrangement |
| `INTRACHROM_TRANSLOCATION` | Intrachromosomal balanced rearrangement |
| `COMPLEX_*` | Event spanning more than two chromosomes |
| `UNBALANCED_TRANSLOCATION` / `TERMINAL_UNBALANCED_TRANSLOCATION` | CNV loss + gain linked by an interchromosomal BND; `TERMINAL_*` if either CNV reaches within `--terminal-window` of a chromosome end |

## Filter flags

Soft flags (event retained, flagged for review):

| Flag | Description |
|------|-------------|
| `BOTH_ENDS_SEGDUP` | Both breakpoints in segmental duplications |
| `BOTH_ENDS_SIMPLE_REPEAT` | Both breakpoints in simple tandem repeats / low-complexity regions |
| `BOTH_ENDS_REPEAT` | Both breakpoints in transposable elements with low mappability |
| `ONE_END_SEGDUP` / `ONE_END_SIMPLE_REPEAT` | One breakpoint in segdup / simple repeat, the other clean (also co-emits `HIGH_MAPQ_ANCHOR`) |
| `SEGDUP_REPEAT` | Mixed two-end repeat context: segdup + TE repeat, segdup + simple repeat, or simple repeat + TE repeat |
| `HIGH_MAPQ_ANCHOR` | One end repetitive (`ONE_END_SEGDUP`, `ONE_END_SIMPLE_REPEAT`, or a low-mappability TE repeat) and the other end clean |
| `LOW_MAPPABILITY` | Per BND: more than `--max-low-mapq-fraction` (0.75) of bases within ±`--region-flank` have k24 Umap mappability below `--min-mappability` (0.7) or are unscored |
| `BOTH_ENDS_LOW_MAPPABILITY` | Both endpoints carry `LOW_MAPPABILITY`, whether or not they are repeat-masked (also catches low-complexity regions missed by RepeatMasker) |
| `BLACKLIST_REGION` | Breakpoint within the ENCODE blacklist v2. Soft rather than hard because the blacklist includes high-signal regions (e.g. IGH, 14q32) where real translocations occur |
| `MAX_DEPTH_END` | BND FILTER carried a tolerated token (`--soft-bnd-flags`, default `MaxDepth`) |
| `LOW_JUNCTION_QUAL` | Asymmetric Manta `JUNCTION_QUAL` between the two junctions (`min/max < --min-junction-qual-ratio`; Manta only) |
| `ZERO_MAPQ_READS` | At least one MAPQ-0 primary read in the breakpoint window (requires CRAM) |

Hard drops (event discarded): any BND within `--region-flank` (100 bp) of an
assembly gap or centromere; any cluster with a BND carrying a
`--hard-bnd-filters` token (default `NoPairSupport`); CRAM evidence of reads
from an unexpected mate chromosome; and, for TWD pairing only, segmental
duplications.

TWD pairs (`BTWD_*`) are built from orphaned 2-BND clusters before the
`--hard-bnd-filters`, `--soft-bnd-flags`, blacklist, mappability,
repeat-endpoint, `JUNCTION_QUAL` and `ZERO_MAPQ_READS` steps, so TWD events
are filtered only by gaps, centromeres, segmental duplications and the CRAM
unexpected-mate check. Their `filter_str` still carries the raw VCF `FILTER`
tokens.

All region checks (blacklist, gaps, centromeres, segmental duplications,
repeats, mappability) use a ±`--region-flank` (100 bp) window around each
BND.

### Correspondence with the manuscript

The manuscript groups the flags above into broader categories:

| Manuscript term | Workflow flag(s) |
|-----------------|------------------|
| `REPETITIVE` (segmental duplication, simple repeat or low-complexity region; or transposable element together with low mappability) | `BOTH_ENDS_SEGDUP`, `BOTH_ENDS_SIMPLE_REPEAT`, `BOTH_ENDS_REPEAT`, `SEGDUP_REPEAT` (both ends repetitive); `ONE_END_SEGDUP`, `ONE_END_SIMPLE_REPEAT`, or `HIGH_MAPQ_ANCHOR` on its own (one end repetitive) |
| `LOW_MAPPABILITY` | `LOW_MAPPABILITY` (per BND), `BOTH_ENDS_LOW_MAPPABILITY` |
| `BLACKLIST_REGION` | `BLACKLIST_REGION` |
| MaxDepth | `MAX_DEPTH_END` |
| Low JUNCTION_QUAL | `LOW_JUNCTION_QUAL` |

## Algorithm details

### 1. Record intake

A VCF record is kept only if all of the following hold:

- `INFO/SVTYPE == BND`.
- `FILTER` is `PASS` or `.` (the workflow runs with `--pass-only`). Records
  whose FILTER tokens are all in `--soft-bnd-flags` (default `MaxDepth`) are
  also kept and flagged `MAX_DEPTH_END`. After clustering, any cluster of at
  least `--min-bnd` BNDs that contains a BND with a `--hard-bnd-filters` token
  (default `NoPairSupport`) is dropped.
- ALT parses as one of the four VCFv4.2 BND forms:

  | ALT form | local orient | mate orient |
  |----------|--------------|-------------|
  | `s[p[` | `+` | `-` |
  | `s]p]` | `+` | `+` |
  | `]p]s` | `-` | `+` |
  | `[p[s` | `-` | `-` |

- Both the record's chromosome and its mate's are primary contigs
  (`^(chr)?(\d+|[XYM]|MT)$`), unless `--include-alt-contigs` is set.
- The record has an `EVENT` tag or a `MATEID`.

The VCF record's own QUAL/MAPQ is not used.

### 2. Clustering

**Initial key.** `EVENT:<tag>` if `INFO/EVENT` is present, otherwise
`MATE:<sorted id|mateid>`, which groups the two BNDs of one junction.

**Spatial merge.** Clusters touching the same set of chromosomes are merged
(union-find, transitive) when any BND of one lies within `--cluster-window`
(default 1000 bp) of any BND of the other on a shared chromosome.

A translocation whose two junctions each carry a deletion larger than
`--cluster-window` is not merged and its two 2-BND clusters fall below
`--min-bnd`; these are what TWD detection ([§4](#4-translocation-with-deletion-twd-detection))
recovers.

### 3. Classification

Clusters with fewer than `--min-bnd` (default 4) BNDs are dropped, except
those recovered by TWD pairing.

**Topology**, by number of distinct chromosomes: 1 → `INTRACHROM`,
2 → `INTERCHROM`, 3 or more → `COMPLEX`.

**Kind.** The default is `TRANSLOCATION`; it becomes `INSERTION` if any of
these rules fires:

1. The maximum BND spread is at least 50 bp (the donor segment spans
   ≥ 50 bp on at least one chromosome).
2. All BNDs share the same local orientation (2-chromosome clusters only). A
   reciprocal translocation needs antiparallel junctions; uniform orientation
   is the signature of an MEI or unidirectional insertion.
3. One chromosome has zero spread (both its BNDs at the same position) **and**
   those two BNDs share the same local orientation (2-chromosome clusters
   only). This identifies a collapsed insertion recipient site, as in
   dup-inv-dup insertions. A genuine reciprocal translocation with near-zero
   microhomology on one junction can also show zero spread, but its two BNDs
   on that chromosome have opposite orientations, so it stays
   `TRANSLOCATION`.

### CRAM validation (optional)

For each BND, reads within `pos ± --cram-window` (default 500 bp) are
scanned once with pysam, recording the MAPQ-0 fraction, mate chromosomes and
orientations, and split-read counts. A cluster is hard-dropped if any BND has
at least `--min-reads` (default 5) reads whose mates map to a chromosome
other than the BND's own two chromosomes. `--min-unexpected-fraction`
(default 0, disabled) can additionally require these reads to make up a
minimum fraction of the window.

## 4. Translocation-with-deletion (TWD) detection

Enabled when a `cnv_vcf` is supplied for the sample.

Two 2-BND interchromosomal clusters that were dropped below `--min-bnd` are
paired into one TWD event when **all** of the following hold:

1. They join the same chromosome pair.
2. The gap between the two junctions on each chromosome is at most
   `--twd-max-gap` (default 500,000 bp).
3. Their orientations form the `{(+,+), (-,-)}` signature: one junction
   keeps the left side of both chromosomes, the other the right side. An
   ordinary reciprocal translocation shows `{(+,-), (-,+)}` instead and is not
   paired.
4. Neither junction is within an assembly gap, centromere or segmental
   duplication.
5. Each side is confirmed by a CNV deletion within `--twd-cnv-slop`
   (default 2000 bp) of the inter-junction interval.

CNV deletions are `SVTYPE=DEL` records, or `SVTYPE=CNV` with `ALT=<DEL>`
(DRAGEN). Non-PASS CNV records are included by default
(`--twd-include-cnv-filtered`).

If a CRAM is given, CRAM validation is applied to the clusters of each
candidate pair after pairing, with the same hard drop.

TWD events are written to `{sample}.balanced_translocations.tsv` with
`BTWD_` IDs. `delta_chrom1`/`delta_chrom2` and `del1_len`/`del2_len` give the
gap between the paired junctions on each chromosome. The confirming CNV
records' own coordinates are in `del{1,2}_start`, `del{1,2}_end` and
`del{1,2}_filter` (`.` for non-TWD rows).

## 5. Annotation (`annotate_sv.py`)

Appended columns: `genes`, `gencc_hits`; the insertion columns
(`insertion_size`, `donor_genes`, `segment_genes`, `insertion_site_genes`,
`insertion_site_context`, `insertion_site_ccre_types`, `gh_element_types`,
`gh_element_ids`, `gh_element_score`, `gh_connected_genes`,
`gh_disrupted_loops`, populated only for `*INSERTION*` classes); then
`gc_bp1`/`gc_bp2`, `bp1_repeat`/`bp2_repeat`/`repeat_risk` and `iscn`.

The workflow annotates only the two balanced TSVs. `annotate_sv.py` also
accepts exonic deletion/insertion VCFs and a legacy inversion table when run
standalone; those paths are not used by the workflow.

- **Genes.** Gene bodies from the MANE v1.5 GTF within `--window` (default
  200,000 bp) of `pos1_j1` and `pos2_j1`. The GTF holds MANE Select and MANE
  Plus Clinical transcripts (19,363 genes, ~70 of them non-coding); a gene
  body is the full span of its transcripts. This is a proximity list, not a
  call of gene disruption.
- **GenCC.** Exact gene-symbol match to the GenCC table, keeping entries at
  or above `--min-classification` (default `Moderate`, i.e. Moderate, Strong
  and Definitive). Format:
  `GENE:Disease(MOI)[Classification]`, separated by ` | `.
- **Donor and insertion site.** For `INTERCHROM_INSERTION`, the donor is
  the chromosome with the larger `delta_chromN` (it spans the inserted
  segment) and the recipient is the other chromosome. `chrom1`/`chrom2`
  follow chromosome sort order, so the donor can be either. For
  `INTRACHROM_INSERTION` the donor segment is `pos1_j1..pos1_j2` and the
  insertion site is `pos2_j1`; when the 3-junction insertion topology can be
  resolved these are the decoded donor and insertion-site BNDs, otherwise the
  sorted BNDs are split into two halves. `donor_genes` lists genes near
  either donor endpoint, and `segment_genes` lists genes overlapping the
  donor segment.
- **`insertion_site_context`.** In order of precedence: exon overlap →
  `genic/coding` (includes UTR exons); gene-body overlap →
  `genic/noncoding`; overlap with an ENCODE cCRE or FANTOM5 enhancer, or
  within `--regulatory-window` (default 50 kb) of a gene →
  `nongenic/regulatory`; otherwise `nongenic/no-regulatory`.
- **GeneHancer (optional).** Elements overlapping the insertion site, and
  `gh_disrupted_loops`: element–gene links where the element lies within
  2 Mb of the insertion site without overlapping it, and the insertion site
  falls linearly between the element and the linked gene body (top 5 by
  score). This is a linear-distance proxy, not 3D contact data.
- **GC.** GC fraction within `pos ± --gc-window` (default 100 bp).
- **Repeat context and `repeat_risk`.** `bp1_repeat` and `bp2_repeat` report
  raw BED overlap within ±`--region-flank` (100 bp) of `pos1_j1` and
  `pos2_j1`: `segdup`, `simple_repeat` and/or `repeat` (transposable
  element), `;`-joined, or `.`. Unlike `detect_balanced`, TE overlap is not
  gated on `LOW_MAPPABILITY`. `repeat_risk` is `yes` when both breakpoints
  have a repeat label and `filter_str` carries no repeat-driven flag
  (`SEGDUP`, `REPEAT`, `ONE_END` or `BOTH_ENDS`), otherwise `no`.
- **ISCN.** From UCSC cytobands: `t(3;17)(q24;p13.3)` for translocations
  (including TWD), `ins(2;1)(q13;p22.1p23.3)` / `ins(5)(q13;...)` for
  insertions, and `complex` for `COMPLEX_*`.

## 6. Unbalanced translocations (`detect_unbalanced_translocations.py`)

- **CNV records:** PASS or `.`, `SVTYPE=CNV`, primary contigs, at least
  `--min-cnv-size` (default 50 kb). Gain vs loss is inferred from the record
  ID containing `GAIN` or `LOSS`, which is the DRAGEN naming convention.
- **BND pairs:** PASS interchromosomal MATEID-linked pairs from the SV VCF.
- **Call:** a loss on one chromosome and a gain on the other, each matching
  its BND: the BND lies inside the CNV (`start <= pos <= end`, distance 0)
  or within `--window` (default 500 kb) of either CNV boundary. On each
  chromosome the closest CNV of the required type is used.
  `TERMINAL_UNBALANCED_TRANSLOCATION` if either CNV reaches within
  `--terminal-window` (default 5 Mb) of a chromosome end. BND pairs within
  `--centromere-window` (default 500 kb) of a centromere are skipped.

## 7. Parameters

| Parameter | Script | Default |
|-----------|--------|---------|
| `--min-bnd` | detect_balanced | 4 |
| insertion threshold | detect_balanced | 50 bp (fixed) |
| `--cluster-window` | detect_balanced | 1000 bp |
| `--cram-window` | detect_balanced | 500 bp |
| `--min-reads` | detect_balanced | 5 |
| `--min-unexpected-fraction` | detect_balanced | 0.0 (disabled) |
| `--clip-tol` | detect_balanced | 50 bp |
| `--region-flank` | detect_balanced | 100 bp |
| `--min-mappability` | detect_balanced | 0.7 |
| `--max-low-mapq-fraction` | detect_balanced | 0.75 |
| `--soft-bnd-flags` | detect_balanced | `MaxDepth` |
| `--hard-bnd-filters` | detect_balanced | `NoPairSupport` |
| `--min-mapq` (CRAM reads) | detect_balanced | 0 |
| `--min-junction-qual-ratio` | detect_balanced | none (workflow config: 0.2) |
| `--twd-max-gap` | detect_balanced | 500,000 bp |
| `--twd-cnv-slop` | detect_balanced | 2000 bp |
| `--twd-include-cnv-filtered` | detect_balanced | on |
| `--window` (genes) | annotate_sv | 200,000 bp |
| `--gc-window` | annotate_sv | 100 bp |
| `--min-classification` | annotate_sv | `Moderate` |
| `--regulatory-window` | annotate_sv | 50,000 bp |
| `--gh-score-min` | annotate_sv | 1.0 |
| `--window` (unbalanced) | detect_unbalanced | 500,000 bp |
| `--min-cnv-size` | detect_unbalanced | 50,000 bp |
| `--terminal-window` | detect_unbalanced | 5,000,000 bp |
| `--centromere-window` | detect_unbalanced | 500,000 bp |

Clustering keys off `INFO/EVENT` and `INFO/MATEID` only, so any BND ID scheme
works (e.g. DRAGEN `DRAGEN:BND:...`, Manta `MantaBND:...`).

## Output columns

- **`balanced_translocations.tsv` / `balanced_insertions.tsv`:** `sample`
  (added because the workflow passes `--sample`; absent when the script is
  run without it), `event_id`, `class`, `chrom1`, `pos1_j1`, `orient1_j1`,
  `pos1_j2`, `orient1_j2`, `chrom2`, `pos2_j1`, `orient2_j1`, `pos2_j2`,
  `orient2_j2`, `delta_chrom1`, `delta_chrom2`, `jxn1_type`, `jxn1_len`,
  `jxn2_type`, `jxn2_len` (`microhomology`, `insertion` or `blunt`, from
  `HOMLEN`/`SVINSLEN`), `n_bnds`, `bnd_ids`, `filter_str`,
  `sr_inward_ratio`, `mapq0_fraction`, `cram_validated` (`yes` or `.`), then
  the TWD-only CNV columns `del1_start`, `del1_end`, `del1_len`,
  `del1_filter`, `del2_start`, `del2_end`, `del2_len`, `del2_filter` (`.` for
  non-TWD rows). The `_annotated.tsv` files append the columns in
  [§5](#5-annotation-annotate_svpy).
- **`unbalanced_translocations.tsv`:** `event_id`, `class`, `loss_chrom`,
  `loss_start`, `loss_end`, `loss_size`, `loss_filter`, `loss_terminal`,
  `gain_chrom`, `gain_start`, `gain_end`, `gain_size`, `gain_filter`,
  `gain_terminal`, `bnd_chrom1`, `bnd_pos1`, `bnd_chrom2`, `bnd_pos2`,
  `bnd_ids`, `bnd_filter`.

## Limitations

- **CRAM contig naming.** If the VCF and CRAM use different contig names
  (e.g. `chr1` vs `1`), CRAM look-ups fail silently and the CRAM filter is
  effectively disabled for that sample, with no warning. Make sure the
  contig names match.
- **CRAM mate-chromosome check.** Each BND is checked against its own two
  chromosomes, not every chromosome in the event, so reads supporting
  another junction of a multi-chromosome event can count as "unexpected".
- **Spatial merging** requires identical chromosome sets, so an
  intrachromosomal fragment of an interchromosomal event will not merge into
  that event.
- **Reclassification rules 2 and 3** apply only to 2-chromosome clusters.
- **`COMPLEX_*` coordinates.** For events spanning three or more
  chromosomes, `chrom1`/`chrom2` report only the first two chromosomes in
  sort order (`n_bnds` and `bnd_ids` keep the full cluster), and
  `annotate_sv.py` looks up genes only at `pos1_j1` and `pos2_j1`.
- **Gene matching** between MANE and GenCC uses exact symbols, with no alias
  resolution.
- **Unbalanced detection** infers gain/loss from DRAGEN-style CNV record IDs;
  other callers may need their IDs adapted.
