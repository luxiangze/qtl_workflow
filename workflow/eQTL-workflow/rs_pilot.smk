"""Independent 32-family pilot; this entry point has no whole-cohort targets."""
from pathlib import Path
import sys

WORKDIR = Path(workflow.basedir)
SCRIPTS = WORKDIR / "scripts"
ENV_DIR = WORKDIR / "envs"
PROJECT_ROOT = next(p for p in WORKDIR.parents if (p / "pixi.toml").exists())
CONFIG_PATH = (
    Path(workflow.configfiles[0]).resolve()
    if workflow.configfiles
    else PROJECT_ROOT / "workflow/eQTL-workflow_20261106/config/experiments/rs-pilot.yaml"
)

sys.path.insert(0, str(SCRIPTS))
import rs_pilot

rs_pilot.configure(CONFIG_PATH)
OUT = rs_pilot.OUT
RESULTS = rs_pilot.RESULTS
CFG = rs_pilot.load_config()
SAMPLES = CFG["samples"]
# Root pixi default environment: controller, analysis and matplotlib reporting.
PYTHON = PROJECT_ROOT / ".pixi/envs/default/bin/python"

wildcard_constraints:
    sample="(?:" + "|".join(SAMPLES) + ")"


rule all:
    input:
        RESULTS / "verification.json"


rule prepare_pilot:
    output:
        OUT / "prepared.json"
    threads: 2
    resources:
        mem_mb=8000,
        runtime=120,
        slurm_partition="gpu-cpu",
        slurm_extra="--nodelist=node4"
    log:
        OUT / "logs/prepare.log"
    shell:
        "{PYTHON:q} {SCRIPTS:q}/rs_pilot.py --config {CONFIG_PATH:q} prepare > {log:q} 2>&1"


rule pilot_sample:
    input:
        OUT / "prepared.json",
        OUT / "strict_{sample}.done.json"
    output:
        OUT / "sample_{sample}.done.json"
    threads: 8
    resources:
        mem_mb=16000,
        runtime=1440,
        slurm_partition="gpu-cpu",
        slurm_extra="--nodelist=node4"
    conda:
        str(ENV_DIR / "align.yaml")
    log:
        OUT / "logs/sample_{sample}.log"
    shell:
        "{PYTHON:q} {SCRIPTS:q}/rs_pilot.py --config {CONFIG_PATH:q} sample --sample {wildcards.sample:q} > {log:q} 2>&1"


rule pilot_strict:
    input:
        OUT / "prepared.json"
    output:
        OUT / "strict_{sample}.done.json"
    priority: 10
    threads: 3
    resources:
        mem_mb=8000,
        runtime=240,
        slurm_partition="gpu-cpu",
        slurm_extra="--nodelist=node4"
    log:
        OUT / "logs/strict_{sample}.log"
    shell:
        "{PYTHON:q} {SCRIPTS:q}/rs_pilot.py --config {CONFIG_PATH:q} strict --sample {wildcards.sample:q} > {log:q} 2>&1"


rule pilot_model:
    input:
        expand(OUT / "sample_{sample}.done.json", sample=SAMPLES)
    output:
        OUT / "model.done.json"
    threads: 4
    resources:
        mem_mb=16000,
        runtime=360,
        slurm_partition="gpu-cpu",
        slurm_extra="--nodelist=node4"
    log:
        OUT / "logs/model.log"
    shell:
        "{PYTHON:q} {SCRIPTS:q}/rs_pilot_analysis.py --config {CONFIG_PATH:q} > {log:q} 2>&1"


rule pilot_report:
    input:
        OUT / "model.done.json"
    output:
        RESULTS / "verification.json"
    threads: 2
    resources:
        mem_mb=8000,
        runtime=60,
        slurm_partition="gpu-cpu",
        slurm_extra="--nodelist=node4"
    log:
        OUT / "logs/report.log"
    shell:
        "{PYTHON:q} {SCRIPTS:q}/rs_pilot_report.py --config {CONFIG_PATH:q} > {log:q} 2>&1"
