#!/usr/bin/env bash
# Prepare every resource the workflow needs in resources/ (or $1).
#
#   1. Bundled files: the exact annotation and filtering tracks used for the
#      manuscript ship with this repository in resources/ (see
#      resources/README.md). They are checked against resources/MANIFEST.md5
#      and, if an outdir other than resources/ is given, copied there.
#   2. Files too large to bundle (or redistributed under their own terms),
#      fetched from their original, versioned sources:
#        - ENCODE blacklist v2 (Boyle lab, GPL-3.0; pinned commit)
#        - GRCh38 reference FASTA + .fai (Broad hg38 v0, ~3 GB)
#        - MANE Select v1.5 GTF (NCBI)
#        - k24 Umap multi-read mappability bigWig (UCSC / Hoffman lab, ~2 GB)
#
# GeneHancer is not distributed (license required); see resources/README.md.
# To rebuild the bundled tracks from original sources instead, see
# scripts/build_resources.sh.
#
# Usage: bash scripts/download_resources.sh [outdir]
#   SKIP_MAPPABILITY=1  skip the 2 GB mappability track (LOW_MAPPABILITY
#                       flags will then not be produced)
set -euo pipefail

OUT="${1:-resources}"
BUNDLED="$(cd "$(dirname "${BASH_SOURCE[0]}")/../resources" && pwd)"

REF_URL="https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta"
MANE_URL="https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.refseq_genomic.gtf.gz"
BLACKLIST_URL="https://raw.githubusercontent.com/Boyle-Lab/Blacklist/d0527cdea356bf57d30535b48783804ca8d21031/lists/hg38-blacklist.v2.bed.gz"
UMAP_URL="https://hgdownload.soe.ucsc.edu/gbdb/hg38/hoffmanMappability/k24.Umap.MultiTrackMappability.bw"

mkdir -p "$OUT"

fetch() {  # fetch URL DEST — skip if DEST already exists
    if [[ -s "$2" ]]; then
        echo "exists, skipping: $2"
    else
        echo "downloading: $2"
        curl -fL --retry 3 -o "$2.part" "$1" && mv "$2.part" "$2"
    fi
}

# --- 1. Bundled files (shipped in resources/) ---
echo "verifying bundled files in $BUNDLED"
(cd "$BUNDLED" && md5sum -c --quiet MANIFEST.md5) || {
    echo "ERROR: bundled resource files are missing or modified." >&2
    echo "       Re-clone the repository or 'git checkout -- resources/'." >&2
    exit 1
}
if [[ "$(cd "$OUT" && pwd)" != "$BUNDLED" ]]; then
    echo "copying bundled files to $OUT/"
    while read -r _ f; do cp "$BUNDLED/$f" "$OUT/$f"; done < "$BUNDLED/MANIFEST.md5"
    cp "$BUNDLED/MANIFEST.md5" "$OUT/"
fi

# --- 2. Files from original sources ---
fetch "$BLACKLIST_URL" "$OUT/hg38-blacklist.v2.bed.gz"
gunzip -c "$OUT/hg38-blacklist.v2.bed.gz" > "$OUT/hg38-blacklist.v2.bed"
fetch "$REF_URL"      "$OUT/Homo_sapiens_assembly38.fasta"
fetch "$REF_URL.fai"  "$OUT/Homo_sapiens_assembly38.fasta.fai"
fetch "$MANE_URL"     "$OUT/MANE.GRCh38.v1.5.refseq_genomic.gtf.gz"
if [[ "${SKIP_MAPPABILITY:-0}" != "1" ]]; then
    fetch "$UMAP_URL" "$OUT/k24.Umap.MultiTrackMappability.bw"
fi

echo "Done. Resources are in $OUT/"
