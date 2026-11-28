from pathlib import Path
import math
import sys

import pandas as pd


WORKDIR = Path(workflow.basedir)
SCRIPT_DIR = WORKDIR / "scripts"
ENV_DIR = WORKDIR / "envs"
sys.path.insert(0, str(SCRIPT_DIR))
from hpc_resources import MEMORY, assign_nodes

RESULTS = Path(config.get("results_dir", "results/eqtl"))
WORK = Path(config.get("work_dir", RESULTS))
FASTA = Path(config["fasta"])
GTF = Path(config["gtf"])

_samples = pd.read_csv(config["samples"], sep="\t", comment="#", dtype=str, keep_default_na=False)
_required = {"sample", "role", "fq1", "fq2"}
missing = _required.difference(_samples.columns)
if missing:
    raise ValueError(f"samples table missing columns: {sorted(missing)}")
_samples["sample"] = _samples["sample"].str.strip()
_samples["role"] = _samples["role"].str.strip()
_samples = _samples.set_index("sample", drop=False)
if _samples.index.duplicated().any():
    dups = _samples.index[_samples.index.duplicated()].tolist()
    raise ValueError(f"duplicate sample ids: {dups}")

F3_SAMPLES = _samples.loc[_samples["role"] == "f3", "sample"].tolist()
if not F3_SAMPLES:
    raise ValueError("samples table needs at least one row with role=f3")


def _one_parent(role: str) -> str:
    hits = _samples.loc[_samples["role"] == role, "sample"].tolist()
    if len(hits) != 1:
        raise ValueError(f"need exactly one sample with role={role}, found {hits}")
    return hits[0]


PARENT_R = _one_parent("parent_R")
PARENT_S = _one_parent("parent_S")
PARENTS = [PARENT_R, PARENT_S]


if not set(_samples["role"]).issubset({"parent_R", "parent_S", "f3"}):
    raise ValueError("invalid sample role")
if config.get("expected_f3") and len(F3_SAMPLES) != config["expected_f3"]:
    raise ValueError(f"expected {config['expected_f3']} F3 samples, found {len(F3_SAMPLES)}")

PILOT_SAMPLES = config.get("pilot_samples", F3_SAMPLES[:8])
if not set(PILOT_SAMPLES).issubset(F3_SAMPLES):
    raise ValueError("unknown pilot sample")
REMOTE_PREFIX = config.get("rustfs", {}).get("remote", "rustfs/tu-eqtl") + "/"
_CLUSTER = config.get("cluster") or {}
NODES = _CLUSTER.get("nodes") or {}
SAMPLE_NODES = assign_nodes(F3_SAMPLES, NODES) if NODES else {}
_configured_default_node = _CLUSTER.get("default_node")
if _configured_default_node is not None:
    if NODES and _configured_default_node not in NODES:
        raise ValueError(
            f"cluster.default_node {_configured_default_node!r} not in cluster.nodes: {sorted(NODES)}"
        )
    DEFAULT_NODE = _configured_default_node
elif NODES:
    DEFAULT_NODE = "node2" if "node2" in NODES else next(iter(NODES))
else:
    DEFAULT_NODE = "node2"
SHARDS = [*config.get("gatk", {}).get("scatter_primary", []), "other"]


def fq(sample: str, read: int) -> str:
    source = str(_samples.loc[sample, f"fq{read}"])
    if (
        source.startswith(REMOTE_PREFIX)
        or (_samples.loc[sample].get(f"md5_{read}", "") and Path(source.split(";")[0]).is_absolute())
        or (
            config.get("stage_local_fastqs", False)
            and _samples.loc[sample, "role"] == "f3"
            and Path(source.split(";")[0]).is_absolute()
        )
    ):
        return str(WORK / "staging" / f"{sample}_R{read}.fq.gz")
    if ";" in source:
        raise ValueError("multiple local FASTQ paths require explicit merging")
    return source


def fq1(sample: str) -> str:
    return fq(sample, 1)


def fq2(sample: str) -> str:
    return fq(sample, 2)


def parent_fq(parent: str, read: int) -> str:
    if config.get("parent_qc", {}).get("fastp", False):
        return str(WORK / "staging" / f"{parent}.trimmed_R{read}.fq.gz")
    return fq(parent, read)


def job_node(wildcards):
    sample = getattr(wildcards, "sample", None)
    return SAMPLE_NODES.get(sample, DEFAULT_NODE)


def node_budget(wildcards, value, node):
    return value if NODES and job_node(wildcards) == node else 0


def strandedness_report():
    return str(WORK / "qc" / "strandedness.json")


def strandedness(wildcards, input):
    mode = config["htseq"]["stranded"]
    if mode != "auto":
        return mode
    import json
    with open(input.strand[0]) as handle:
        return json.load(handle)["stranded"]


def star_sa_index_nbases() -> int:
    raw = config.get("star", {}).get("genome_sa_index_nbases", "auto")
    if raw != "auto":
        return int(raw)
    length = 0
    with open(FASTA) as handle:
        for line in handle:
            if not line.startswith(">"):
                length += len(line.strip())
    length = max(length, 4)
    return max(1, min(14, int(math.log2(length) / 2 - 1)))


EQTL_REVIEW_SAMPLES = config.get("eqtl", {}).get("pending_review_samples", [])
if not isinstance(EQTL_REVIEW_SAMPLES, list) or set(EQTL_REVIEW_SAMPLES) - set(F3_SAMPLES):
    raise ValueError("pending eQTL review must list known F3 samples")


def all_targets():
    if EQTL_REVIEW_SAMPLES:
        return [
            RESULTS / "expression" / "readcount.xls",
            RESULTS / "genotype" / "all_genotype_block.txt",
            RESULTS / "plot" / "sample.block.num.stat",
        ]
    return [
        RESULTS / "eqtl" / "MatrixeQTL" / "all.parsed.txt",
        RESULTS / "plot" / "eQTL_gene.out",
        RESULTS / "plot" / "sample.block.num.stat",
    ]


wildcard_constraints:
    sample="(?:" + "|".join(_samples.index) + ")",
    parent="(?:" + "|".join(PARENTS) + ")",
