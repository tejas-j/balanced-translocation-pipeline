#!/usr/bin/env bash
# Rebuild the bundled resource files from original public sources.
#
# The files committed in resources/ (listed in resources/MANIFEST.md5) are the
# exact files used for the manuscript. This script documents how each was made
# and rebuilds them from the upstream sources. Except where noted below, the
# output is identical in content to the bundled files (some differ only in row order,
# which the workflow does not depend on; every BED loader sorts on load).
#
#   - hg38.simple_repeats.merged.bed.gz: built from RepeatMasker (rmsk)
#     Simple_repeat / Low_complexity intervals, NOT from the UCSC simpleRepeat
#     (TRF) track. The recipe below reproduces 99.7% of the bundled intervals
#     (159.3 vs 160.6 Mb; the remainder is a few Satellite elements of
#     unrecorded origin), so use the bundled copy for exact reproduction.
#   - gencc.csv.gz: GenCC only offers the current release, so a fresh download
#     will differ from the 2026-07-08 snapshot bundled in resources/.
#
# Requires: curl, bedtools, bgzip, tabix, CrossMap
#   (conda env: workflow/envs/resources.yaml)
# Usage: bash scripts/build_resources.sh [outdir]
#   outdir defaults to resources_rebuilt/ so the bundled files in resources/
#   are not overwritten. To run the workflow on the rebuilt files, point the
#   paths in config/config.yaml at them.
set -euo pipefail

OUT="${1:-resources_rebuilt}"
TMP="$OUT/tmp_build"
UCSC="https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database"
PRIMARY='^chr([0-9]+|[XYM])\t'   # primary contigs only

mkdir -p "$OUT" "$TMP"
get() { curl -fL --retry 3 -o "$TMP/$(basename "$1")" "$1"; }

for t in centromeres gap genomicSuperDups rmsk cytoBand; do get "$UCSC/$t.txt.gz"; done
get "https://raw.githubusercontent.com/Boyle-Lab/Blacklist/d0527cdea356bf57d30535b48783804ca8d21031/lists/hg38-blacklist.v2.bed.gz"
get "https://downloads.wenglab.org/Registry-V4/GRCh38-cCREs.bed"
get "https://fantom.gsc.riken.jp/5/datafiles/latest/extra/Enhancers/human_permissive_enhancers_phase_1_and_2.bed.gz"
get "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz"

# Centromeres and assembly gaps (UCSC tables; bin column dropped)
zcat "$TMP/centromeres.txt.gz" | cut -f2-5 | sort -k1,1 -k2,2n > "$OUT/centromeres.hg38.bed"
zcat "$TMP/gap.txt.gz"         | cut -f2-4 | sort -k1,1 -k2,2n > "$OUT/gaps.hg38.bed"

# Cytobands and ENCODE blacklist v2 (used as distributed)
cp "$TMP/cytoBand.txt.gz" "$OUT/cytoBand.hg38.txt.gz"
zcat "$TMP/hg38-blacklist.v2.bed.gz" > "$OUT/hg38-blacklist.v2.bed"

# Segmental duplications: primary contigs, merged
zcat "$TMP/genomicSuperDups.txt.gz" | cut -f2-4 | grep -P "$PRIMARY" \
    | sort -k1,1 -k2,2n | bedtools merge -i stdin \
    | bgzip > "$OUT/hg38.genomicSuperDups.merged.bed.gz"

# RepeatMasker: primary contigs, merged, name = repName/repClass/repFamily
zcat "$TMP/rmsk.txt.gz" | awk 'BEGIN{OFS="\t"}{print $6,$7,$8,$11"/"$12"/"$13}' \
    | grep -P "$PRIMARY" | sort -k1,1 -k2,2n \
    | bedtools merge -i stdin -c 4 -o distinct \
    | bgzip > "$OUT/hg38.repeatmasker.merged.bed.gz"

# Simple repeats and low-complexity regions (approximate; see header).
# Filters the merged RepeatMasker intervals by name. Do not add Satellite:
# that pulls in centromeric alpha satellite (~75 Mb) not in the bundled file.
zcat "$OUT/hg38.repeatmasker.merged.bed.gz" \
    | awk '$4 ~ /Simple_repeat|Low_complexity/' \
    | cut -f1-3 | sort -k1,1 -k2,2n | bedtools merge -i stdin \
    | bgzip > "$OUT/hg38.simple_repeats.merged.bed.gz"

for f in hg38.genomicSuperDups.merged hg38.repeatmasker.merged hg38.simple_repeats.merged; do
    tabix -f -p bed "$OUT/$f.bed.gz"
done

# ENCODE SCREEN cCREs V4
sort -k1,1 -k2,2n "$TMP/GRCh38-cCREs.bed" | gzip > "$OUT/ENCODE_cCREs_V4_GRCh38.bed.gz"

# FANTOM5 permissive enhancers (phase 1+2), hg19 -> hg38 with CrossMap 0.7.3
zcat "$TMP/human_permissive_enhancers_phase_1_and_2.bed.gz" | cut -f1-4 > "$TMP/fantom5.hg19.bed"
CrossMap bed "$TMP/hg19ToHg38.over.chain.gz" "$TMP/fantom5.hg19.bed" "$TMP/fantom5.hg38.bed"
gzip -c "$TMP/fantom5.hg38.bed" > "$OUT/FANTOM5_enhancers_hg38.bed.gz"

# GenCC submissions (current release; see header)
curl -fL --retry 3 "https://search.thegencc.org/download/action/submissions-export-csv" \
    | gzip > "$OUT/gencc.csv.gz"

rm -rf "$TMP"
echo "Done. Rebuilt files are in $OUT/. The reference, MANE GTF and mappability"
echo "track are not rebuilt; fetch them with:"
echo "  bash scripts/download_resources.sh"
