if config.get("stage_local_fastqs"):
    localrules:
        fetch_fastq,

_ALLOW_EMPTY_LOCAL_MD5 = config.get("allow_empty_local_md5")
if _ALLOW_EMPTY_LOCAL_MD5 is None:
    _ALLOW_EMPTY_LOCAL_MD5 = bool(config.get("stage_local_fastqs", False))

_MAX_STAGED_FASTQS = (
    0
    if not config.get("stage_local_fastqs")
    else (24 if config.get("max_staged_fastqs") is None else int(config["max_staged_fastqs"]))
)
_MAX_STAGED_WAIT = (
    1800
    if config.get("max_staged_wait_sec") is None
    else int(config["max_staged_wait_sec"])
)


rule fetch_fastq:
    output:
        r1=temp(WORK / "staging" / "{sample}_R1.fq.gz"),
        r2=temp(WORK / "staging" / "{sample}_R2.fq.gz"),
        receipt=WORK / "qc" / "checksums" / "{sample}.json",
    # Downloads are the head of the pipeline: every star_align job for a sample
    # waits for its FASTQ pair.  The greedy scheduler scores jobs by
    # (priority, temp-input size, total-input size) and star_align always wins
    # on input size, so without an explicit priority the fetch jobs are starved
    # while the alignment queue is non-empty.  When stage_local_fastqs is
    # enabled, keep priority=0 so consumers draining temp() inputs win and avoid
    # saturating the staging cap.
    priority: 0 if config.get("stage_local_fastqs") else 1
    params:
        script=str(SCRIPT_DIR / "fetch_rustfs.py"),
        samples=config["samples"],
        source_signature=lambda w: [
            _samples.loc[w.sample].get(col, "")
            for col in ("fq1", "fq2", "md5_1", "md5_2")
        ],
        rc=(config.get("rustfs") or {}).get("rc", str(Path.home() / ".local/bin/rc")),
        allow_empty_md5=lambda w: (
            "--allow-empty-md5"
            if _ALLOW_EMPTY_LOCAL_MD5 and _samples.loc[w.sample, "role"] == "f3"
            else ""
        ),
    threads: 1
    resources:
        rustfs_io=1,
        max_staged=_MAX_STAGED_FASTQS,
        max_staged_wait=_MAX_STAGED_WAIT,
    conda:
        str(ENV_DIR / "python.yaml")
    shell:
        """
        exec > {log:q} 2>&1
        python {params.script:q} --samples {params.samples:q} --sample {wildcards.sample:q} \
            --rc {params.rc:q} --r1 {output.r1:q} --r2 {output.r2:q} --receipt {output.receipt:q} \
            --max-staged {resources.max_staged} --max-staged-wait {resources.max_staged_wait} \
            {params.allow_empty_md5}
        """


rule fastp_parent:
    input:
        r1=lambda w: fq1(w.parent),
        r2=lambda w: fq2(w.parent),
    output:
        r1=temp(WORK / "staging" / "{parent}.trimmed_R1.fq.gz"),
        r2=temp(WORK / "staging" / "{parent}.trimmed_R2.fq.gz"),
        html=WORK / "qc" / "fastp" / "{parent}.html",
        json=WORK / "qc" / "fastp" / "{parent}.json",
    threads: 8
    group: "map"
    conda:
        str(ENV_DIR / "qc.yaml")
    shell:
        """
        exec > {log:q} 2>&1
        fastp --detect_adapter_for_pe --thread {threads} \
            --in1 {input.r1:q} --in2 {input.r2:q} --out1 {output.r1:q} --out2 {output.r2:q} \
            --html {output.html:q} --json {output.json:q}
        """
