rule allele_count:
    input:
        bam=WORK / "star" / "{sample}" / "{sample}.sort.bam",
        bai=WORK / "star" / "{sample}" / "{sample}.sort.bam.bai",
        snps=WORK / "snp" / "variant_RS.allele.txt",
    output:
        counts=WORK / "genotype" / "raw_count" / "{sample}_allele_count.txt",
    params:
        script=str(SCRIPT_DIR / "SNP_allele_count.py"),
        prefix=lambda wildcards: str(
            WORK / "genotype" / "raw_count" / f"{wildcards.sample}_allele_count"
        ),
    conda:
        str(ENV_DIR / "python.yaml")
    shell:
        """
        exec > {log:q} 2>&1
        python {params.script} \
            -V {input.snps} \
            -bam {input.bam} \
            -O {params.prefix}
        """


rule allele2genotype:
    input:
        counts=WORK / "genotype" / "raw_count" / "{sample}_allele_count.txt",
    output:
        geno=WORK / "genotype" / "raw_count_geno" / "{sample}_allele_count.geno.txt",
    params:
        script=str(SCRIPT_DIR / "allele2genotype.py"),
        zero=config["genotype"]["zero_allele"],
    conda:
        str(ENV_DIR / "python.yaml")
    shell:
        """
        exec > {log:q} 2>&1
        python {params.script} \
            -i {input.counts} \
            -o {output.geno} \
            --zero-allele {params.zero}
        """


rule genotype_block:
    input:
        geno=WORK / "genotype" / "raw_count_geno" / "{sample}_allele_count.geno.txt",
        chrlen=WORK / "ref" / "chrlen.txt",
    output:
        block=WORK / "genotype" / "block" / "{sample}_genotype_block.txt",
    params:
        script=str(SCRIPT_DIR / "genotype_block.py"),
        prefix=lambda wildcards: str(
            WORK / "genotype" / "block" / f"{wildcards.sample}_genotype_block"
        ),
        dilute="-dilute" if config["genotype"]["dilute"] else "",
        step=config["genotype"]["dilute_step"],
        ext_snp=config["genotype"]["extension_snp"],
        ext_range=config["genotype"]["extension_range"],
        seed=config["genotype"].get("seed", 20261007),
    conda:
        str(ENV_DIR / "python.yaml")
    shell:
        """
        exec > {log:q} 2>&1
        python {params.script} \
            {params.dilute} \
            -dilute_step {params.step} \
            -extension_SNP {params.ext_snp} \
            -extension_range {params.ext_range} --seed {params.seed} \
            -chrLen {input.chrlen} \
            -count {input.geno} \
            -O {params.prefix}
        """


rule merge_blocks:
    input:
        expand(
            WORK / "genotype" / "block" / "{sample}_genotype_block.txt",
            sample=F3_SAMPLES,
        ),
        chrlen=WORK / "ref" / "chrlen.txt",
    output:
        merged=WORK / "genotype" / "all_genotype_block.txt",
    params:
        script=str(SCRIPT_DIR / "merge_blocks.py"),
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
            -o {output.merged}
        """
