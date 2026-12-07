# Resources

All resources are GRCh38 (`chr`-prefixed contig names). Paths are set in
`config/config.yaml`.

| Group | Files | How you get them |
|-------|-------|------------------|
| Included in this repository | 9 annotation and filtering tracks (12 files including `.tbi` indexes, ~90 MB), listed below and in `MANIFEST.md5` | Already here after `git clone`; nothing to do |
| Downloaded | Reference FASTA + `.fai`, MANE v1.5 GTF, ENCODE blacklist v2, Umap k24 mappability (~6 GB in total) | `bash scripts/download_resources.sh` |
| Optional, licensed | GeneHancer v5.19 | Obtain under license and convert; see [below](#genehancer-optional-not-distributed) |

`scripts/download_resources.sh` also checks the included files against
`MANIFEST.md5` before downloading the rest.

"Upstream date" is the `Last-Modified` date reported by the source server
for the file used (checked 2026-12-07). It identifies the upstream version
when the source has no release number.

## Included in this repository

The exact annotation and filtering tracks used for the manuscript are
committed in this directory. Their checksums are in `MANIFEST.md5`; to
verify them by hand:

```bash
(cd resources && md5sum -c MANIFEST.md5)
```

`scripts/build_resources.sh` documents how each file was derived and rebuilds
them from the original sources (into `resources_rebuilt/`, so the committed
copies are never overwritten).

UCSC tables are from `https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/`.

| File | Source | Upstream date | Derivation | License / terms |
|------|--------|---------------|------------|-----------------|
| `centromeres.hg38.bed` | UCSC hg38 `centromeres.txt.gz` | 2014-08-17 | bin column dropped | UCSC: freely usable for any purpose |
| `gaps.hg38.bed` | UCSC hg38 `gap.txt.gz` | 2022-10-19 | chrom, start, end | UCSC |
| `cytoBand.hg38.txt.gz` | UCSC hg38 `cytoBand.txt.gz` | 2022-10-29 | as distributed | UCSC |
| `hg38.genomicSuperDups.merged.bed.gz` | UCSC hg38 `genomicSuperDups.txt.gz` | 2014-10-19 | primary contigs, `bedtools merge` | UCSC |
| `hg38.repeatmasker.merged.bed.gz` | UCSC hg38 `rmsk.txt.gz` (RepeatMasker) | 2022-10-19 | primary contigs, `bedtools merge -c 4 -o distinct` on `repName/repClass/repFamily` | UCSC |
| `hg38.simple_repeats.merged.bed.gz` | UCSC hg38 `rmsk.txt.gz` (RepeatMasker) | 2022-10-19 | intervals of `hg38.repeatmasker.merged.bed.gz` whose name contains `Simple_repeat` or `Low_complexity`, merged. The rebuild reproduces 99.7% of the bundled intervals (159.3 vs 160.6 Mb); use the included copy for exact reproduction. Not derived from the UCSC `simpleRepeat` (TRF) track | UCSC |
| `ENCODE_cCREs_V4_GRCh38.bed.gz` | ENCODE SCREEN Registry V4, <https://downloads.wenglab.org/Registry-V4/GRCh38-cCREs.bed> | 2023-04-10 | sorted | ENCODE: no restrictions; please cite (ENCODE Project Consortium, 2020) |
| `FANTOM5_enhancers_hg38.bed.gz` | FANTOM5 permissive enhancers, phase 1+2 (hg19), <https://fantom.gsc.riken.jp/5/datafiles/latest/extra/Enhancers/human_permissive_enhancers_phase_1_and_2.bed.gz> | 2015-02-12 | lifted to hg38 with CrossMap 0.7.3 and the UCSC `hg19ToHg38.over.chain.gz` (2014-01-01); name column keeps the hg19 coordinates | CC BY 4.0, FANTOM consortium (Andersson et al., 2014) |
| `gencc.csv.gz` | GenCC submissions export, <https://search.thegencc.org/download/action/submissions-export-csv> | retrieved 2026-07-08 (most recent submission in file: 2026-05-03) | as distributed | CC0 |

## Downloaded by `scripts/download_resources.sh`

These are not committed, because of their size (reference, mappability) or
because they are best fetched from their versioned upstream source.

| File | Source | Upstream date | License / terms |
|------|--------|---------------|-----------------|
| `Homo_sapiens_assembly38.fasta` (+ `.fai`) | Broad hg38 v0, <https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta> | 2019-12-06 | public |
| `MANE.GRCh38.v1.5.refseq_genomic.gtf.gz` | NCBI MANE v1.5 (MANE Select + MANE Plus Clinical; 19,363 genes), <https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/> | release 1.5 | public domain (NCBI) |
| `k24.Umap.MultiTrackMappability.bw` | Umap k24 multi-read mappability (Karimzadeh et al., 2018), <https://hgdownload.soe.ucsc.edu/gbdb/hg38/hoffmanMappability/k24.Umap.MultiTrackMappability.bw> | 2017-04-28 | UCSC |
| `hg38-blacklist.v2.bed` | ENCODE blacklist v2 (Amemiya et al., 2019), Boyle-Lab/Blacklist commit [`d0527cd`](https://github.com/Boyle-Lab/Blacklist/tree/d0527cdea356bf57d30535b48783804ca8d21031) | pinned commit | GPL-3.0 |

## GeneHancer (optional, not distributed)

GeneHancer requires a license from GeneCards / LifeMap Sciences
(<https://www.genecards.org/Guide/DatasetRequest>) and cannot be
redistributed. The manuscript used GeneHancer v5.19. Without it, the
`gh_*` annotation columns are `.` and the workflow logs a warning; every
other output is unaffected.

To use it, convert your licensed copy to a gzipped, tab-separated BED with
these 7 columns and save it as `resources/genehancer_v5.19.bed.gz` (or set
`resources.genehancer` in `config/config.yaml`):

| # | Column | Example |
|---|--------|---------|
| 1 | chrom | `chrY` |
| 2 | start (0-based) | `2786934` |
| 3 | end | `2792604` |
| 4 | GeneHancer ID | `GH0YJ002786` |
| 5 | element type | `Enhancer`, `Promoter`, or `Promoter/Enhancer` |
| 6 | element confidence score | `0.87` |
| 7 | linked genes, `GENE:score` separated by `\|` | `SRY:0.65\|RPS4Y1:0.24` |
