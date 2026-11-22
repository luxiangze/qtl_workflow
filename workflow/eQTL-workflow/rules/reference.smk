if config.get("reference_sources"):
    rule reference_fasta:
        input:
            config["reference_sources"]["fasta_gz"],
        output:
            fasta=FASTA,
        shell:
            "gzip -dc {input:q} > {output.fasta:q} 2> {log:q}"


    rule reference_gtf:
        input:
            gff=config["reference_sources"]["gff3"],
            fai=str(FASTA) + ".fai",
        output:
            gtf=GTF,
        params:
            script=str(SCRIPT_DIR / "add_gtf_genes.py"),
        conda:
            str(ENV_DIR / "align.yaml")
        shell:
            """
            exec > {log:q} 2>&1
            gffread {input.gff:q} -T -o {output.gtf:q}
            python {params.script:q} --gff {input.gff:q} --gtf {output.gtf:q} --fai {input.fai:q}
            """
