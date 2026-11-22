rule faidx:
    input:
        fasta=FASTA,
    output:
        fai=str(FASTA) + ".fai",
    conda:
        str(ENV_DIR / "align.yaml")
    shell:
        "samtools faidx {input.fasta:q} > {log:q} 2>&1"


rule dict:
    input:
        fasta=FASTA,
    output:
        dict=str(FASTA).rsplit(".", 1)[0] + ".dict",
    conda:
        str(ENV_DIR / "gatk.yaml")
    shell:
        "gatk --java-options '-Xmx2g -XX:ParallelGCThreads=1 -Djava.io.tmpdir={resources.tmpdir}' CreateSequenceDictionary -R {input.fasta:q} -O {output.dict:q} > {log:q} 2>&1"


rule chrlen:
    input:
        fai=str(FASTA) + ".fai",
    output:
        chrlen=WORK / "ref" / "chrlen.txt",
    params:
        script=str(SCRIPT_DIR / "write_chrlen.py"),
    shell:
        "python {params.script} -i {input.fai} -o {output.chrlen}"


rule bwa_index:
    input:
        fasta=FASTA,
    output:
        amb=str(FASTA) + ".amb",
        ann=str(FASTA) + ".ann",
        bwt=str(FASTA) + ".bwt",
        pac=str(FASTA) + ".pac",
        sa=str(FASTA) + ".sa",
    conda:
        str(ENV_DIR / "align.yaml")
    shell:
        "bwa index {input.fasta}"


rule star_index:
    input:
        fasta=FASTA,
        gtf=GTF,
    output:
        ok=WORK / "ref" / "star_index" / "Genome",
    params:
        genome=WORK / "ref" / "star_index",
        overhang=config["star"]["sjdb_overhang"],
        nbases=star_sa_index_nbases(),
    threads: config["star"]["threads"]
    conda:
        str(ENV_DIR / "align.yaml")
    shell:
        """
        exec > {log:q} 2>&1
        mkdir -p {params.genome}
        STAR --runMode genomeGenerate \
            --runThreadN {threads} \
            --genomeDir {params.genome} \
            --genomeFastaFiles {input.fasta} \
            --sjdbGTFfile {input.gtf} \
            --sjdbOverhang {params.overhang} \
            --genomeSAindexNbases {params.nbases}
        """
