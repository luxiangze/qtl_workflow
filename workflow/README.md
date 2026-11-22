# QTL Workflows

This directory organizes reusable Snakemake workflow templates separately from
per-cohort analysis instances, sharing cluster profiles and rule-level Conda
environments across runs.

## Layout

```text
config/
└── profiles/
    └── slurm/                      # Shared Slurm execution profile
        ├── config.example.yaml     # Tracked template
        └── config.yaml             # Machine-specific profile (gitignored)

workflow/
├── README.md                       # This index
├── .conda/                         # Shared Snakemake rule-level Conda envs (gitignored)
├── eQTL-workflow/                  # Pure eQTL workflow template (code/rules/envs/tests only)
├── eQTL-workflow_20261106/         # First T. urticae F3 analysis instance (config/work/results)
└── <type>-workflow[_YYYYMMDD]/     # Future QTL templates (e.g. sQTL-workflow) or run instances
```

## Conventions

1. **Templates stay data-free.** `eQTL-workflow/` (and any future `<type>-workflow/` template) contains only Snakemake files, scripts, rule Conda definitions (`envs/*.yaml` + `*.linux-64.pin.txt`), unit-test data generators, static reference tables (`config/figures/`), and sanitized `*.example.*` configs. Never store run-specific sample sheets, scratch files, or deliverables inside a template directory.
2. **Each cohort analysis gets its own instance directory** named `<template>_YYYYMMDD/` containing:
   - `RUN_INFO.md` — records the Git tag/commit of the template code, configs, and lockfiles used for that run.
   - `config/` — instance configuration YAML(s) and sample sheet(s).
   - `work/` — Snakemake `--directory` scratch, logs, `.snakemake/` metadata, Slurm logs (`work/slurm/`).
   - `results/` — delivered outputs.
3. **Shared rule-level Conda cache & Slurm profile.** `config/profiles/slurm/config.yaml` sets `conda-prefix` to `workflow/.conda` so multiple analysis instances reuse the exact pinned bioinformatics environments without duplicating ~3.7 GB per run. Pass `--slurm-logdir <instance>/work/slurm` on the CLI (handled automatically by `run_tu_eqtl.sh`).

## Creating a New eQTL Analysis Instance

```bash
INSTANCE=workflow/eQTL-workflow_$(date +%Y%m%d)
mkdir -p "$INSTANCE"/{config,work/slurm,results}
cp workflow/eQTL-workflow/config/tu-eqtl.example.yaml "$INSTANCE/config/tu-eqtl.yaml"
cp workflow/eQTL-workflow/config/samples.example.tsv  "$INSTANCE/config/samples.tsv"
# Edit $INSTANCE/config/tu-eqtl.yaml and $INSTANCE/config/samples.tsv

# Dry-run first
pixi run snakemake \
  -s workflow/eQTL-workflow/Snakefile \
  --configfile "$INSTANCE/config/tu-eqtl.yaml" \
  --directory "$INSTANCE/work" -n

# Launch via the instance-aware runner (passes --workflow-profile and --slurm-logdir)
workflow/eQTL-workflow/scripts/run_tu_eqtl.sh "$INSTANCE" "$INSTANCE/config/tu-eqtl.yaml"
```
