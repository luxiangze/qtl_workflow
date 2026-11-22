rule fetch_fastq:
    output:
        r1=temp(WORK / "staging" / "{sample}_R1.fq.gz"),
        r2=temp(WORK / "staging" / "{sample}_R2.fq.gz"),
        receipt=WORK / "qc" / "checksums" / "{sample}.json",
    # Downloads are the head of the pipeline: every star_align job for a sample
    # waits for its FASTQ pair.  The greedy scheduler scores jobs by
    # (priority, temp-input size, total-input size) and star_align always wins
    # on input size, so without an explicit priority the fetch jobs are starved
    # while the alignment queue is non-empty.  priority=1 only orders the
    # candidates -- a fetch job is still skipped whenever the global
    # ``rustfs_io`` scope is exhausted.
    priority: 1
    params:
        script=str(SCRIPT_DIR / "fetch_rustfs.py"),
        samples=config["samples"],
        source_signature=lambda w: _samples.loc[w.sample, ["fq1", "fq2", "md5_1", "md5_2"]].tolist(),
        rc=config.get("rustfs", {}).get("rc", str(Path.home() / ".local/bin/rc")),
    threads: 1
    resources:
        rustfs_io=1,
    conda:
        str(ENV_DIR / "python.yaml")
    shell:
        """
        exec > {log:q} 2>&1
        python {params.script:q} --samples {params.samples:q} --sample {wildcards.sample:q} \
            --rc {params.rc:q} --r1 {output.r1:q} --r2 {output.r2:q} --receipt {output.receipt:q}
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
