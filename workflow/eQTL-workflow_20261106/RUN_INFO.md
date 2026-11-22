# Run Record: `eQTL-workflow_20261106`

## Provenance & Code Binding

- **Workflow template**: `workflow/eQTL-workflow/`
- **Git tag**: `eqtl-20261106`
- **Template & environment commits**: `2293cf3` (eQTL workflow template & tests), `ebabb3f` (unified root pixi/renv workspace & 20261106 instance layout)
- **Root environments**: `pixi.toml` / `pixi.lock` (`default` Python 3.11 + Snakemake 9.27.0 + Slurm executor 2.8.0; `r` R 4.5.3 + renv 1.2.3 + pak 0.11.1) and `renv.lock` (48 locked R packages)
- **Rule-level Conda pins**: `workflow/eQTL-workflow/envs/{align,gatk,htseq,python,qc,r}.linux-64.pin.txt` deployed under shared `workflow/.conda/`

## Configuration & Cohort

- **Main production config**: `config/tu-eqtl.yaml` (local, gitignored)
- **Sample sheet**: `config/samples.tu-eqtl.tsv` (2 parental WGS: `22i` = R, `SSi` = S; 496 F3 RNA-seq libraries after 2026-10-21 exclusion of 4 genetic outliers recorded in `config/samples.excluded.tsv`: `G295-84`, `G295-184`, `G295-236`, `G295-320`; `G295_210` retained with explicit low-mapping QC warning)
- **Input storage**: All 500 original F3 FASTQ deliveries (404 initial RustFS deliveries + 96-sample batch `20261008_QY2025120902-310`, of which 95 are in the kept cohort and `G295-184` is excluded) are archived on RustFS under `rustfs/tu-eqtl/`.
- **Slurm profile**: `config/profiles/slurm/config.yaml` (`--slurm-logdir workflow/eQTL-workflow_20261106/work/slurm`)

## Sub-analyses & Experiments

- **Main eQTL delivery**: `results/tu-eqtl/` (completed 2026-10-22; paper figures delivered under `results/tu-eqtl/figures/`)
- **32-family RS optimization pilot**: `config/experiments/rs-pilot.yaml` (`allow_full_cohort: false`), outputs at `results/tu-eqtl/rs_optimization_pilot/`
- **RS per-chromosome ≈50% subcohort (n=42)**: `config/experiments/tu-eqtl_rs_perchr50_20261106.yaml`, outputs at `results/tu-eqtl_rs_perchr50_20261106/`
- **Archived superseded run (global top-k=87)**: `config/archive/tu-eqtl_rs_topk87_20261106.yaml`, `work/_archive/tu-eqtl_rs_topk87_20261106/`, `results/archive/tu-eqtl_rs_topk87_20261106/`

## Safe Read-Only Verification Commands

```bash
# Dry-run main cohort (expects "Nothing to be done")
pixi run snakemake \
  -s workflow/eQTL-workflow/Snakefile \
  --configfile workflow/eQTL-workflow_20261106/config/tu-eqtl.yaml \
  --directory workflow/eQTL-workflow_20261106/work \
  --rerun-triggers mtime -n

# Dry-run 32-family RS pilot (expects "Nothing to be done")
pixi run snakemake \
  -s workflow/eQTL-workflow/rs_pilot.smk \
  --configfile workflow/eQTL-workflow_20261106/config/experiments/rs-pilot.yaml \
  --directory workflow/eQTL-workflow_20261106/work -n
```
