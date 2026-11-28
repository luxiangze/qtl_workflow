from snakemake.shell import shell


THREADS = {
    "star_index": 16,
    "mark_duplicates": 2,
    "gather_gvcf": 2,
    "joint_genotype": 2,
    "matrixeqtl": 4,
}

for job_rule in workflow.rules:
    name = job_rule.name
    if name in {"all", "pilot", "figures", "figure1"}:
        continue
    memory = MEMORY[name]
    if name in THREADS:
        job_rule.resources["_cores"] = THREADS[name]
    job_rule.resources.update({
        "mem_mb": memory,
        "runtime": 1440 if name == "haplotypecaller" else 720,
        "tmpdir": str(WORK / "tmp"),
    })
    is_local_rule = job_rule.group is None and (
        name in workflow._localrules or job_rule.norun or job_rule.is_template_engine
    )
    if NODES and not is_local_rule:
        job_rule.resources.update({
            "slurm_account": config["cluster"]["account"],
            "slurm_partition": lambda w: NODES[job_node(w)]["partition"],
            "slurm_extra": lambda w: "--nodelist=" + job_node(w),
        })
        for node in NODES:
            job_rule.resources[f"cpu_{node}"] = lambda w, threads, n=node: node_budget(w, threads, n)
            job_rule.resources[f"mem_{node}"] = lambda w, n=node, m=memory: node_budget(w, m, n)
    wildcards = ".".join("{" + key + "}" for key in sorted(job_rule.wildcard_names)) or "job"
    job_rule.log_modifier = job_rule.output_modifier
    job_rule.set_log(str(WORK / "logs" / name / f"{wildcards}.log"))

shell.prefix("set -euo pipefail; mkdir -p {WORK:q}/tmp; "
             "export TMPDIR={WORK:q}/tmp OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1; ")
