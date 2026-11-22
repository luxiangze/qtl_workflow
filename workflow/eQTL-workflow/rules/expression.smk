rule htseq_count:
    input:
        bam=WORK / "star" / "{sample}" / "{sample}.sort.bam",
        bai=WORK / "star" / "{sample}" / "{sample}.sort.bam.bai",
        gtf=GTF,
        strand=lambda w: [strandedness_report()] if config["htseq"]["stranded"] == "auto" else [],
    output:
        counts=WORK / "expression" / "htseq-count" / "{sample}.count.txt",
    params:
        stranded=strandedness,
        feature=config["htseq"]["feature_type"],
        idattr=config["htseq"]["idattr"],
        extra=config["htseq"].get("extra", ""),
    conda:
        str(ENV_DIR / "htseq.yaml")
    shell:
        """
        exec 2> {log:q}
        htseq-count -f bam -r pos -s {params.stranded} \
            -t {params.feature} -i {params.idattr} {params.extra} \
            {input.bam} {input.gtf} > {output.counts}
        """


rule merge_counts:
    input:
        counts=expand(
            WORK / "expression" / "htseq-count" / "{sample}.count.txt",
            sample=F3_SAMPLES,
        ),
    output:
        table=WORK / "expression" / "readcount.xls",
    params:
        indir=WORK / "expression" / "htseq-count",
        script=str(SCRIPT_DIR / "merge_count.pl"),
    conda:
        str(ENV_DIR / "htseq.yaml")
    shell:
        "perl {params.script} {params.indir:q} {input.counts:q} > {output.table}"


rule deseq_norm:
    input:
        table=WORK / "expression" / "readcount.xls",
    output:
        norm=WORK / "expression" / "all_normalizedbyDESeq.txt",
    params:
        script=str(SCRIPT_DIR / "DESeq_norm.R"),
        prefix=lambda wildcards: str(WORK / "expression" / "all_normalizedbyDESeq"),
    conda:
        str(ENV_DIR / "r.yaml")
    shell:
        "Rscript {params.script} -count {input.table} -O {params.prefix}"


rule quantile_norm:
    input:
        norm=WORK / "expression" / "all_normalizedbyDESeq.txt",
    output:
        qn=WORK / "expression" / "all_quantile.txt",
    params:
        script=str(SCRIPT_DIR / "quantile_norm.R"),
        prefix=lambda wildcards: str(WORK / "expression" / "all_quantile"),
    conda:
        str(ENV_DIR / "r.yaml")
    shell:
        "Rscript {params.script} -norm_count {input.norm} -O {params.prefix}"
