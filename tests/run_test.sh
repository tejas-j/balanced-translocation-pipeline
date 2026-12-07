#!/usr/bin/env bash
# End-to-end test on two public 1000 Genomes samples (DRAGEN 4.4.7
# reanalysis, AWS Open Data: s3://1000genomes-dragen-v4-4-7).
# Run from the repository root after bash scripts/download_resources.sh.
# Extra arguments are passed to snakemake (e.g. --cores 4).
set -euo pipefail

BASE="https://1000genomes-dragen-v4-4-7.s3.amazonaws.com/data/individuals/hg38-alt_masked.cnv.graph.hla.methyl_cg.rna-11-r5.0-2"
DATA="tests/data"
mkdir -p "$DATA"

# md5 of each input as used to generate the expected results
declare -A MD5=(
    [HG03729.sv.vcf.gz]=5746c437450950de5dd0fef5de8f30eb
    [NA20764.sv.vcf.gz]=98aad2532ecfd7fc7b586cf7a8c50075
    [HG03729.cnv_sv.vcf.gz]=608555da8d7c537add3cb7535efaa2bc
    [NA20764.cnv_sv.vcf.gz]=1f6f4ca7082ab380bb7b9d79e3fab182
)

for f in "${!MD5[@]}"; do
    sample="${f%%.*}"
    for ext in "" ".tbi"; do
        [[ -s "$DATA/$f$ext" ]] || curl -fL --retry 3 -o "$DATA/$f$ext" "$BASE/$sample/$f$ext"
    done
    echo "${MD5[$f]}  $DATA/$f" | md5sum -c --quiet
done

snakemake --sdm conda --configfile tests/config.yaml --cores "${CORES:-2}" "$@"
python3 tests/compare.py tests/output
