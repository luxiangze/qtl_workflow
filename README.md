# qtl_workflow

<a target="_blank" href="https://cookiecutter-data-science.drivendata.org/">
    <img src="https://img.shields.io/badge/CCDS-Project%20template-328F97?logo=cookiecutter" />
</a>

Reproducible QTL analysis workspace built on the Cookiecutter Data Science (CCDS) layout,
with a unified root Pixi/renv environment and modular Snakemake workflows under `workflow/`.

## Environments

A single Pixi workspace (`pixi.toml` / `pixi.lock`) at the repository root manages all
project-level runtimes:

- **`default` environment**: Python 3.11, editable `qtl_workflow` package, data-science stack,
  Snakemake 9.27.0 + Slurm executor 2.8.0, `pysam`, `matplotlib`, `scipy`, `pytest`, `ruff`.
- **`r` environment** (`pixi run -e r ...`): R 4.5.3 with `renv` 1.2.3 and `pak` 0.11.1;
  R packages are locked in `renv.lock` and activated via `.Rprofile` when R is invoked from
  the project root.
- **Rule-level bioinformatics tools**: managed by Snakemake `--use-conda`, pinned via
  `workflow/eQTL-workflow/envs/*.linux-64.pin.txt` and installed into the shared cache
  `workflow/.conda/`.

```bash
# Install default + r pixi environments and restore R packages from renv.lock
make requirements

# Run tests / lint / miniature DAG dry-run
make test
make lint
make workflow-dryrun
```

## Project Organization

```text
├── Makefile                <- Convenience commands (`requirements`, `test`, `lint`, `workflow-dryrun`, `r-restore`)
├── README.md               <- Top-level project overview
├── AGENTS.md               <- Execution rules and cluster constraints
├── pyproject.toml          <- Package metadata for `qtl_workflow` and Ruff configuration
├── pixi.toml / pixi.lock   <- Unified root Pixi workspace (`default` Python + `r` R 4.5.3)
├── .Rprofile               <- Enables pak and activates project renv library
├── dependencies.R          <- Explicit R package declarations for renv
├── renv.lock / renv/       <- Reproducible R package lockfile and activation script
│
├── qtl_workflow/           <- Shared CCDS Python package (editable install in `default`)
├── config/                 <- Shared project/cluster configuration
│   └── profiles/slurm/     <- Shared Slurm profile (`config.example.yaml` tracked; `config.yaml` local)
├── data/                   <- Standard 4-directory CCDS data layout (gitignored)
│   ├── raw/                <- Immutable original inputs (note: legacy symlink `qtl_data` is broken/unused)
│   ├── interim/            <- Intermediate transformed datasets
│   ├── processed/          <- Final canonical datasets
│   └── external/           <- External manifests and third-party files (`tu-eqtl/` RustFS manifests)
├── docs/                   <- MkDocs documentation (`docs/archive/` holds completed handoffs)
├── models/                 <- Trained/serialized models and summaries
├── notebooks/              <- Exploratory Jupyter notebooks
├── references/             <- Reference tables and delivery manifests (`tu-eqtl_delivery_manifest.csv`)
├── reports/                <- Generated HTML/PDF reports and figures
├── tests/                  <- Unit and regression test suite (`pixi run test`)
│
└── workflow/               <- Modular Snakemake QTL workflows (templates separated from run instances)
    ├── README.md           <- Conventions and instructions for creating new analysis instances
    ├── .conda/             <- Shared rule-level Conda environment cache (gitignored)
    ├── eQTL-workflow/      <- Pure eQTL workflow template (no cohort data or outputs)
    └── eQTL-workflow_20261106/  <- First T. urticae F3 analysis instance (`config/`, `work/`, `results/`)
```

See [workflow/README.md](workflow/README.md) for instructions on launching a new QTL
analysis instance or adding a new QTL workflow type.
