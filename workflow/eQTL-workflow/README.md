# T. urticae eQTL Snakemake Workflow Template

Reproduces the Clark lab pipeline documented in `eQTL-10cc872` and `Tur_codes.sh`.
This directory is a pure workflow template and holds no cohort-specific sample sheets
or analysis results. Analysis instances live alongside it as `workflow/eQTL-workflow_YYYYMMDD/`
(see `../README.md`).

## Pipeline stages

1. Index the London three-chromosome FASTA (BWA, STAR, GATK dict, chrlen)
2. Map parental DNA-seq (BWA-MEM → MarkDuplicates → HaplotypeCaller GVCF)
3. Joint-genotype the two parents, keep SNPs that are homozygous and different
4. Map F3 RNA-seq with STAR (two-pass, `alignIntronMax` 30000)
5. Quantify with htseq-count (`-s auto` / `reverse`) → DESeq2 size factors → inverse-normal
6. Call RNA genotypes at parental SNPs → recombination blocks → genotype bins
7. MatrixEQTL (LINEAR + ANOVA) → R/qtl linkage groups → LD prune
8. cis/trans table (800 kb), recombination-block counts, and optional `figures` / `figure1` targets

## Optional configuration and targets

- **External parental VCF (`parental_vcf`, optional `parental_vcf_chrom_map`)**: skips parental `bwa_mem` / `mark_duplicates` / GATK calling and extracts pure parental SNPs directly into `work/snp/SNP.vcf.gz`. The external VCF must still supply `MQ`, `SOR`, and `QD` `INFO` annotations for `filter_parental_snps`.
- **Local FASTQ staging (`stage_local_fastqs`, `allow_empty_local_md5`, `max_staged_fastqs`, `max_staged_wait_sec`)**: stages local absolute-path F3 FASTQs into `work/staging/` via `localrules: fetch_fastq` with bounded disk concurrency (`max_staged_fastqs`, default `24`) and wait timeout (`max_staged_wait_sec`, default `1800`s). When `stage_local_fastqs: true`, `allow_empty_local_md5` defaults to `true` for F3 samples with blank local MD5 fields; set `allow_empty_local_md5: false` to enforce MD5 checks on local inputs.
- **Fallback Slurm node (`cluster.default_node`)**: selects the node used for non-sample rules (defaults to `node2`, or the first key in `cluster.nodes` when `node2` is absent).
- **Recombination-only figures (`figure1`)**: `pixi run snakemake ... figure1` prepares `recombination_histogram.tsv`, `recombination_density.tsv`, `genotype_ratio.tsv`, and `figure1_summary.json` directly from genotype blocks (`--recomb-only`) and renders Fig. 1b/1c under `<results_dir>/figures_fig1/` without running expression or eQTL stages.

## Run from the repository root

All controller commands run via the single root Pixi workspace (`pixi.toml`/`pixi.lock`).
Rule-level bioinformatics tools are pinned by `envs/*.linux-64.pin.txt` and installed into
the shared `workflow/.conda/` prefix.

```bash
# Tiny synthetic FASTQ dry-run (no production data)
make workflow-dryrun

# Dry-run an analysis instance
pixi run snakemake \
  -s workflow/eQTL-workflow/Snakefile \
  --configfile workflow/eQTL-workflow_YYYYMMDD/config/tu-eqtl.yaml \
  --directory workflow/eQTL-workflow_YYYYMMDD/work -n

# Production run on Slurm (handles --workflow-profile and --slurm-logdir)
workflow/eQTL-workflow/scripts/run_tu_eqtl.sh \
  workflow/eQTL-workflow_YYYYMMDD \
  workflow/eQTL-workflow_YYYYMMDD/config/tu-eqtl.yaml
```

> **Note on `config/config.yaml`**: The bundled default `config/config.yaml` references
> `data/raw/qtl_data/copy-20250701/...`, which is a legacy symlink that is no longer active
> on this cluster. Always supply an instance `--configfile` (copied from
> `config/tu-eqtl.example.yaml`) for real runs.

## Tests

```bash
pixi run test
```

The test suite generates a miniature FASTQ set, dry-runs the DAG (including the `figures`
target and pending-review gate), and unit-tests RustFS staging, allele-to-genotype, bin
renaming, cis/trans classification, block merging, figure generation (via `pixi -e r` +
`renv`), and the 32-family RS pilot model.
