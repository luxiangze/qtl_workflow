FINAL_FILES = [
    "eqtl/MatrixeQTL/all.parsed.txt",
    "plot/eQTL_gene.out",
    "plot/sample.block.num.stat",
    "eqtl/MatrixeQTL/all.linear.txt",
    "eqtl/MatrixeQTL/all.anova.txt",
    "expression/readcount.xls",
    "expression/all_normalizedbyDESeq.txt",
    "expression/all_quantile.txt",
    "eqtl/bin_genotype.new.txt",
    "eqtl/bin_genotype.info",
    "eqtl/genotype_bin.new.csv",
    "eqtl/linkage_group.txt",
    "snp/filtered.snp.vcf.gz",
    "snp/filtered.snp.vcf.gz.tbi",
    "snp/variant_RS.allele.txt",
]

if EQTL_REVIEW_SAMPLES:
    FINAL_FILES = [
        "expression/readcount.xls",
        "expression/all_normalizedbyDESeq.txt",
        "expression/all_quantile.txt",
        "genotype/all_genotype_block.txt",
        "plot/sample.block.num.stat",
        "snp/filtered.snp.vcf.gz",
        "snp/filtered.snp.vcf.gz.tbi",
        "snp/variant_RS.allele.txt",
    ]

if WORK != RESULTS:
    rule publish_results:
        input:
            [WORK / path for path in FINAL_FILES],
        output:
            [RESULTS / path for path in FINAL_FILES],
        params:
            script=str(SCRIPT_DIR / "publish_results.py"),
            work=str(WORK),
            results=str(RESULTS),
        conda:
            str(ENV_DIR / "python.yaml")
        shell:
            "python {params.script:q} --work {params.work:q} --results {params.results:q} --files {input:q} > {log:q} 2>&1"
