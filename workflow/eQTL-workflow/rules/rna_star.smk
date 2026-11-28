rule star_align:
    input:
        r1=lambda wildcards: fq1(wildcards.sample),
        r2=lambda wildcards: fq2(wildcards.sample),
        index=WORK / "ref" / "star_index" / "Genome",
    output:
        bam=WORK / "star" / "{sample}" / "{sample}.sort.bam",
        bai=WORK / "star" / "{sample}" / "{sample}.sort.bam.bai",
        log=WORK / "star" / "{sample}" / "{sample}Log.final.out",
        counts=WORK / "star" / "{sample}" / "{sample}ReadsPerGene.out.tab",
    params:
        genome=WORK / "ref" / "star_index",
        prefix=lambda wildcards: str(WORK / "star" / wildcards.sample / wildcards.sample),
        intron=config["star"]["align_intron_max"],
        twopass="--twopassMode Basic" if config["star"]["twopass"] else "",
        sort_threads=lambda wildcards, threads: max(1, threads - 1),
    threads: config["star"]["threads"]
    conda:
        str(ENV_DIR / "align.yaml")
    shell:
        """
        exec > {log:q} 2>&1
        rm -rf {params.prefix:q}_STARtmp
        STAR --genomeDir {params.genome:q} \
            --readFilesIn {input.r1:q} {input.r2:q} \
            {params.twopass} --alignIntronMax {params.intron} \
            --runThreadN {threads} --readFilesCommand zcat \
            --quantMode GeneCounts --outSAMtype BAM Unsorted \
            --outSAMattrRGline ID:{wildcards.sample} SM:{wildcards.sample} PL:ILLUMINA \
            --outFileNamePrefix {params.prefix:q} --outTmpDir {params.prefix:q}_STARtmp
        samtools sort -@ {params.sort_threads} -m 512M -T {params.prefix:q}.sorttmp \
            -o {output.bam:q} {params.prefix:q}Aligned.out.bam
        samtools index {output.bam:q}
        rm -f {params.prefix:q}Aligned.out.bam
        """


rule infer_strandedness:
    input:
        expand(WORK / "star" / "{sample}" / "{sample}ReadsPerGene.out.tab", sample=PILOT_SAMPLES),
    output:
        report=strandedness_report(),
    params:
        script=str(SCRIPT_DIR / "infer_strandedness.py"),
    conda:
        str(ENV_DIR / "python.yaml")
    shell:
        "python {params.script:q} --counts {input:q} --output {output.report:q} > {log:q} 2>&1"
