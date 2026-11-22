rule block2bin:
    input:
        blocks=WORK / "genotype" / "all_genotype_block.txt",
        chrlen=WORK / "ref" / "chrlen.txt",
    output:
        bins=WORK / "eqtl" / "genotype_bin.txt",
    params:
        script=str(SCRIPT_DIR / "block2bin.R"),
        prefix=lambda wildcards: str(WORK / "eqtl" / "genotype_bin"),
    conda:
        str(ENV_DIR / "r.yaml")
    shell:
        """
        exec > {log:q} 2>&1
        Rscript {params.script} \
            -genotype {input.blocks} \
            -chrLen {input.chrlen} \
            -out {params.prefix}
        """


rule bin_genotype:
    input:
        blocks=WORK / "genotype" / "all_genotype_block.txt",
        bins=WORK / "eqtl" / "genotype_bin.txt",
    output:
        matrix=WORK / "eqtl" / "bin_genotype.txt",
    params:
        script=str(SCRIPT_DIR / "bin_genotype.py"),
        prefix=lambda wildcards: str(WORK / "eqtl" / "bin_genotype"),
    conda:
        str(ENV_DIR / "python.yaml")
    shell:
        "python {params.script:q} -genotype {input.blocks:q} -bin {input.bins:q} -O {params.prefix:q} > {log:q} 2>&1"


rule rename_bins:
    input:
        matrix=WORK / "eqtl" / "bin_genotype.txt",
    output:
        geno=WORK / "eqtl" / "bin_genotype.new.txt",
        info=WORK / "eqtl" / "bin_genotype.info",
        csv=WORK / "eqtl" / "genotype_bin.new.csv",
    params:
        script=str(SCRIPT_DIR / "rename_bins.py"),
    conda:
        str(ENV_DIR / "python.yaml")
    shell:
        """
        exec > {log:q} 2>&1
        python {params.script} \
            --bin-genotype {input.matrix} \
            --geno-out {output.geno} \
            --info-out {output.info} \
            --rqtl-csv {output.csv}
        """


rule matrixeqtl:
    input:
        geno=WORK / "eqtl" / "bin_genotype.new.txt",
        expr=WORK / "expression" / "all_quantile.txt",
    output:
        linear=WORK / "eqtl" / "MatrixeQTL" / "all.linear.txt",
        anova=WORK / "eqtl" / "MatrixeQTL" / "all.anova.txt",
    params:
        script=str(SCRIPT_DIR / "eQTL_identify.R"),
        prefix=lambda wildcards: str(WORK / "eqtl" / "MatrixeQTL" / "all"),
        p=config["eqtl"]["pvalue"],
    conda:
        str(ENV_DIR / "r.yaml")
    shell:
        """
        exec > {log:q} 2>&1
        mkdir -p $(dirname {output.linear})
        Rscript {params.script} \
            -genotype {input.geno} \
            -expression {input.expr} \
            -p {params.p} \
            -O {params.prefix}
        """


rule marker_association:
    input:
        geno=WORK / "eqtl" / "bin_genotype.new.txt",
        csv=WORK / "eqtl" / "genotype_bin.new.csv",
    output:
        asso=WORK / "eqtl" / "marker_asso.txt",
        lg=WORK / "eqtl" / "linkage_group.txt",
    params:
        script=str(SCRIPT_DIR / "marker_association.R"),
        max_rf=config["eqtl"]["max_rf"],
        min_lod=config["eqtl"]["min_lod"],
    conda:
        str(ENV_DIR / "r.yaml")
    shell:
        """
        exec > {log:q} 2>&1
        Rscript {params.script} \
            -genotype {input.geno} \
            -csv {input.csv} \
            -asso {output.asso} \
            -lg {output.lg} \
            -max_rf {params.max_rf} \
            -min_lod {params.min_lod}
        """


rule parse_eqtl:
    input:
        linear=WORK / "eqtl" / "MatrixeQTL" / "all.linear.txt",
        asso=WORK / "eqtl" / "marker_asso.txt",
    output:
        parsed=WORK / "eqtl" / "MatrixeQTL" / "all.parsed.txt",
    params:
        script=str(SCRIPT_DIR / "eQTL_parse.py"),
        prefix=lambda wildcards: str(WORK / "eqtl" / "MatrixeQTL" / "all.parsed"),
        fdr=config["eqtl"]["fdr"],
    conda:
        str(ENV_DIR / "python.yaml")
    shell:
        """
        exec > {log:q} 2>&1
        python {params.script} \
            -eQTL {input.linear} \
            -assoc {input.asso} \
            -FDR {params.fdr} \
            -O {params.prefix}
        """
