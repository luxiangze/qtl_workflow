rule classify_cis_trans:
    input:
        parsed=WORK / "eqtl" / "MatrixeQTL" / "all.parsed.txt",
        info=WORK / "eqtl" / "bin_genotype.info",
        gtf=GTF,
    output:
        table=WORK / "plot" / "eQTL_gene.out",
    params:
        script=str(SCRIPT_DIR / "classify_cis_trans.py"),
        distance=config["eqtl"]["cis_distance"],
    conda:
        str(ENV_DIR / "python.yaml")
    shell:
        """
        exec > {log:q} 2>&1
        python {params.script} \
            --parsed {input.parsed} \
            --bin-info {input.info} \
            --gtf {input.gtf} \
            --cis-distance {params.distance} \
            -o {output.table}
        """


rule block_recombination_stats:
    input:
        expand(
            WORK / "genotype" / "block" / "{sample}_genotype_block.txt",
            sample=F3_SAMPLES,
        ),
    output:
        raw=WORK / "plot" / "sample.block.num",
        stat=WORK / "plot" / "sample.block.num.stat",
    params:
        script=str(SCRIPT_DIR / "block_recombination_stats.py"),
        block_dir=WORK / "genotype" / "block",
        samples=" ".join(F3_SAMPLES),
    conda:
        str(ENV_DIR / "python.yaml")
    shell:
        """
        exec > {log:q} 2>&1
        python {params.script} \
            --block-dir {params.block_dir} \
            --samples {params.samples} \
            --raw {output.raw} \
            --stat {output.stat}
        """
