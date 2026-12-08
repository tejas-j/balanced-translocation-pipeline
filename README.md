# Balanced translocation detection from short-read WGS

A Snakemake workflow that detects and annotates balanced reciprocal
translocations, translocations with deletions, and interchromosomal
insertions from DRAGEN or Manta structural-variant VCFs. With a matched CNV
VCF it also detects unbalanced translocations.

Events are found by clustering breakend (BND) records and classifying each
cluster by its topology, then filtered with region-difficulty tracks and
(optionally) CRAM read evidence. Each event is annotated with nearby genes
(MANE v1.5 Select + Plus Clinical), GenCC disease associations, regulatory context and an ISCN
karyotype string. See [docs/METHODS.md](docs/METHODS.md) for full details.

## Requirements

- Snakemake ≥ 8 and conda/mamba
- For Slurm clusters: `snakemake-executor-plugin-slurm`
- About 6 GB of disk space for downloaded resources (mostly the reference
  genome and mappability track). The annotation and filtering tracks (~90 MB)
  are included in the repository

```bash
conda create -n snakemake -c conda-forge -c bioconda \
    snakemake=8 snakemake-executor-plugin-slurm "conda>=24.7.1"
conda activate snakemake
```

`conda` is installed into the environment because Snakemake 8 needs
conda ≥ 24.7.1 to build rule environments and an older base installation
otherwise fails with `CreateCondaEnvironmentException`.

The rule environment (`workflow/envs/translocation.yaml`: Python 3.13,
pysam 0.24.0, pyBigWig 0.3.25, intervaltree 3.2.1) is created automatically
by Snakemake.

## Quick start

```bash
git clone https://github.com/tejas-j/balanced-translocation-pipeline.git
cd balanced-translocation-pipeline

# 1. Resources (see resources/README.md)
#    The annotation and filtering tracks are already in resources/. This
#    checks them and downloads the rest: reference FASTA, MANE GTF,
#    ENCODE blacklist and mappability track (needs curl).
bash scripts/download_resources.sh
# Optional: rebuild the included tracks from their original sources
# (into resources_rebuilt/; needs workflow/envs/resources.yaml):
#   conda env create -f workflow/envs/resources.yaml
#   conda activate translocation-resources
#   bash scripts/build_resources.sh

# 2. Sample sheet: edit config/samples.example.tsv or point
#    config/config.yaml:samples_tsv at your own sheet. The example sheet
#    lists the two test samples in tests/data/, which only exist after
#    bash tests/run_test.sh, so until then the dry run reports missing inputs.

# 3. Run
snakemake -n                                  # dry run
snakemake --sdm conda --cores 4               # local
snakemake --profile profiles/slurm            # Slurm (edit partition/account first)
```

## Input

A tab-separated sample sheet:

| Column | Required | Description |
|--------|----------|-------------|
| `sample` | yes | Sample ID, used in output file names |
| `cohort` | no | Output subdirectory (`output/{cohort}/{sample}/`); `default` if blank |
| `vcf` | yes | DRAGEN or Manta SV VCF (`.vcf` or `.vcf.gz`) |
| `cram` | no | Aligned reads; enables CRAM-based false-positive filtering. Contig names must match the VCF |
| `cnv_vcf` | no | CNV/SV VCF (e.g. DRAGEN `cnv_sv.vcf.gz`); enables translocation-with-deletion recovery and unbalanced translocation detection |

Without a CRAM the read-evidence filter is skipped. This filter is the main
false-positive filter for interchromosomal calls, so supplying CRAMs is
strongly recommended.

All variant files must be on GRCh38 with `chr`-prefixed contigs.

## Output

Written to `output/{cohort}/{sample}/`:

| File | Description |
|------|-------------|
| `{sample}.balanced_translocations.tsv` | Translocation-class events (including translocations with deletions), with filter flags |
| `{sample}.balanced_translocations_annotated.tsv` | The above, plus genes, GenCC, regulatory context and ISCN |
| `{sample}.balanced_insertions.tsv` | Insertion-class events, with filter flags |
| `{sample}.balanced_insertions_annotated.tsv` | The above, plus donor/insertion-site genes, regulatory context and ISCN |
| `{sample}.unbalanced_translocations.tsv` | Unbalanced translocations (only with `cnv_vcf`; not annotated) |

Logs are written to `logs/`. Event classes, filter flags and columns are
described in [docs/METHODS.md](docs/METHODS.md).

## Configuration

`config/config.yaml` sets the sample sheet, output directory, reference,
resource paths and tunable parameters. Optional resources that are blank or
missing are skipped with a warning; the reference, MANE GTF, GenCC table and
per-sample input files are required.

## Test

`tests/run_test.sh` downloads two public 1000 Genomes samples (DRAGEN 4.4.7
reanalysis, AWS Open Data), runs the workflow and checks known events:

- **HG03729:** one translocation with deletion, `t(3;17)(q24;p13.3)`
- **NA20764:** reciprocal translocation `t(2;19)(p11.2;p13.3)` with
  near-zero microhomology at one junction, classified as
  `INTERCHROM_TRANSLOCATION`

```bash
bash tests/run_test.sh
```

The test uses `tests/samples.tsv`; `config/samples.example.tsv` lists the
same two samples. `tests/compare.py` checks the known events above, and also
compares the outputs against reference tables in `tests/expected/` when any
are present (none are committed yet).

## Citation

If you use this workflow, please cite:

> Jammihal TR, Szot K, Kaur M, Esteves C, Kobren SN, Undiagnosed Diseases
> Network, Jobanputra V, Conlin L, Rajagopalan R. Overcoming a diagnostic
> blind spot: Identifying balanced translocations in Mendelian rare disease
> cohorts.
> *medRxiv* 2026. doi:[10.64898/2026.09.30.26363717](https://doi.org/10.64898/2026.09.30.26363717)

Citation metadata is also in [CITATION.cff](CITATION.cff).

## License

MIT; see [LICENSE](LICENSE). Third-party resources have their own terms,
listed in [resources/README.md](resources/README.md).
