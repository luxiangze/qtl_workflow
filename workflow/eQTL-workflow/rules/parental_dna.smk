if config.get("parental_vcf"):
    _EXT_CHROM_MAP = config.get("parental_vcf_chrom_map") or ""

    rule prepare_external_parental_vcf:
        input:
            vcf=config["parental_vcf"],
            fai=str(FASTA) + ".fai",
            chrom_map=_EXT_CHROM_MAP if _EXT_CHROM_MAP else [],
        output:
            snp=WORK / "snp" / "SNP.vcf.gz",
            tbi=WORK / "snp" / "SNP.vcf.gz.tbi",
        params:
            sample_order=f"{PARENT_R},{PARENT_S}",
            chrom_map=_EXT_CHROM_MAP,
            has_chrom_map="1" if _EXT_CHROM_MAP else "0",
        conda:
            str(ENV_DIR / "python.yaml")
        shell:
            """
            exec > {log:q} 2>&1
            if [ {params.has_chrom_map} = 1 ]; then
                bcftools annotate --rename-chrs {params.chrom_map:q} -Ov {input.vcf:q}
            else
                bcftools view -Ov {input.vcf:q}
            fi \
            | awk -F '\t' 'NR==FNR{{keep[$1]=1; next}} /^##contig=<ID=/{{c=$0; sub(/^##contig=<ID=/,"",c); sub(/[,>].*/,"",c); if(!(c in keep)) next}} /^#/ || ($1 in keep)' {input.fai:q} - \
            | bcftools view -a -s {params.sample_order:q} -Ou \
            | bcftools view -V indels,mnps,other -i 'TYPE="snp" && STRLEN(REF)=1' -Oz -o {output.snp:q}
            bcftools index -f -t {output.snp:q}
            """
else:
    rule bwa_mem:
        input:
            fasta=FASTA,
            fai=str(FASTA) + ".fai",
            idx=str(FASTA) + ".bwt",
            r1=lambda w: parent_fq(w.parent, 1),
            r2=lambda w: parent_fq(w.parent, 2),
        output:
            bam=WORK / "bwa" / "{parent}.sort.bam",
            bai=WORK / "bwa" / "{parent}.sort.bam.bai",
        params:
            rg=lambda w: f"@RG\\tID:{w.parent}\\tLB:{w.parent}\\tSM:{w.parent}\\tPL:ILLUMINA",
            bwa_threads=lambda w, threads: max(1, threads - 3),
        threads: config["bwa"]["threads"]
        group: "map"
        conda:
            str(ENV_DIR / "align.yaml")
        shell:
            """
            exec > {log:q} 2>&1
            bwa mem -t {params.bwa_threads} -k 32 -M -R '{params.rg}' \
                {input.fasta:q} {input.r1:q} {input.r2:q} \
            | samtools sort -@ 2 -m 1G -T {output.bam:q}.sorttmp -o {output.bam:q} -
            samtools index {output.bam:q}
            """


    rule mark_duplicates:
        input:
            bam=WORK / "bwa" / "{parent}.sort.bam",
            bai=WORK / "bwa" / "{parent}.sort.bam.bai",
        output:
            bam=WORK / "bwa" / "{parent}.marked_dups.bam",
            bai=WORK / "bwa" / "{parent}.marked_dups.bam.bai",
            metrics=WORK / "bwa" / "{parent}.metrics.txt",
        params:
            xmx=config["gatk"]["markdup_java_xmx"],
            tmp=lambda w: str(WORK / "tmp" / f"markdup-{w.parent}"),
        conda:
            str(ENV_DIR / "gatk.yaml")
        shell:
            """
            exec > {log:q} 2>&1
            mkdir -p {params.tmp:q}
            gatk --java-options '-Xmx{params.xmx} -XX:ParallelGCThreads=2 -Djava.io.tmpdir={resources.tmpdir}' MarkDuplicates \
                -I {input.bam:q} -O {output.bam:q} -M {output.metrics:q} --TMP_DIR {params.tmp:q}
            samtools index {output.bam:q}
            """


    if config["gatk"].get("scatter_primary"):
        rule scatter_intervals:
            input:
                fai=str(FASTA) + ".fai",
            output:
                expand(WORK / "ref" / "intervals" / "{shard}.list", shard=SHARDS),
            params:
                script=str(SCRIPT_DIR / "scatter_intervals.py"),
                primary=config["gatk"]["scatter_primary"],
                directory=WORK / "ref" / "intervals",
            conda:
                str(ENV_DIR / "python.yaml")
            shell:
                "python {params.script:q} --fai {input.fai:q} --primary {params.primary:q} --output-dir {params.directory:q}"


        rule haplotypecaller:
            input:
                fasta=FASTA,
                fai=str(FASTA) + ".fai",
                dict=str(FASTA).rsplit(".", 1)[0] + ".dict",
                bam=WORK / "bwa" / "{parent}.marked_dups.bam",
                bai=WORK / "bwa" / "{parent}.marked_dups.bam.bai",
                interval=WORK / "ref" / "intervals" / "{shard}.list",
            output:
                gvcf=WORK / "snp" / "shards" / "{parent}.{shard}.g.vcf.gz",
                tbi=WORK / "snp" / "shards" / "{parent}.{shard}.g.vcf.gz.tbi",
            params:
                xmx=config["gatk"]["haplotypecaller_java_xmx"],
            threads: 4
            conda:
                str(ENV_DIR / "gatk.yaml")
            shell:
                """
                exec > {log:q} 2>&1
                gatk --java-options '-Xmx{params.xmx} -XX:ParallelGCThreads=2 -Djava.io.tmpdir={resources.tmpdir}' HaplotypeCaller \
                    -R {input.fasta:q} -ERC GVCF -I {input.bam:q} -L {input.interval:q} \
                    --native-pair-hmm-threads {threads} -O {output.gvcf:q}
                """


        rule gather_gvcf:
            input:
                gvcfs=lambda w: expand(WORK / "snp" / "shards" / "{parent}.{shard}.g.vcf.gz", parent=w.parent, shard=SHARDS),
                indices=lambda w: expand(WORK / "snp" / "shards" / "{parent}.{shard}.g.vcf.gz.tbi", parent=w.parent, shard=SHARDS),
            output:
                gvcf=WORK / "snp" / "{parent}.g.vcf.gz",
                tbi=WORK / "snp" / "{parent}.g.vcf.gz.tbi",
            params:
                inputs=lambda w, input: " ".join("-I " + str(path) for path in input.gvcfs),
                xmx=config["gatk"]["haplotypecaller_java_xmx"],
            conda:
                str(ENV_DIR / "gatk.yaml")
            shell:
                """
                exec > {log:q} 2>&1
                gatk --java-options '-Xmx{params.xmx} -XX:ParallelGCThreads=2 -Djava.io.tmpdir={resources.tmpdir}' GatherVcfs {params.inputs} -O {output.gvcf:q}
                bcftools index -f -t {output.gvcf:q}
                """
    else:
        rule haplotypecaller:
            input:
                fasta=FASTA,
                fai=str(FASTA) + ".fai",
                dict=str(FASTA).rsplit(".", 1)[0] + ".dict",
                bam=WORK / "bwa" / "{parent}.marked_dups.bam",
                bai=WORK / "bwa" / "{parent}.marked_dups.bam.bai",
            output:
                gvcf=WORK / "snp" / "{parent}.g.vcf.gz",
                tbi=WORK / "snp" / "{parent}.g.vcf.gz.tbi",
            params:
                xmx=config["gatk"]["haplotypecaller_java_xmx"],
            conda:
                str(ENV_DIR / "gatk.yaml")
            shell:
                "gatk --java-options '-Xmx{params.xmx}' HaplotypeCaller -R {input.fasta:q} -ERC GVCF -I {input.bam:q} -O {output.gvcf:q}"


    rule joint_genotype:
        input:
            fasta=FASTA,
            fai=str(FASTA) + ".fai",
            dict=str(FASTA).rsplit(".", 1)[0] + ".dict",
            r_gvcf=WORK / "snp" / f"{PARENT_R}.g.vcf.gz",
            s_gvcf=WORK / "snp" / f"{PARENT_S}.g.vcf.gz",
            r_tbi=WORK / "snp" / f"{PARENT_R}.g.vcf.gz.tbi",
            s_tbi=WORK / "snp" / f"{PARENT_S}.g.vcf.gz.tbi",
        output:
            gvcf=WORK / "snp" / "SNP.g.vcf.gz",
            raw=WORK / "snp" / "SNP.raw.vcf.gz",
            snp=WORK / "snp" / "SNP.vcf.gz",
            tbi=WORK / "snp" / "SNP.vcf.gz.tbi",
        params:
            xmx=config["gatk"]["joint_java_xmx"],
            sample_order=f"{PARENT_R},{PARENT_S}",
            selected=WORK / "snp" / "SNP.selected.vcf.gz",
        conda:
            str(ENV_DIR / "gatk.yaml")
        shell:
            """
            exec > {log:q} 2>&1
            gatk --java-options '-Xmx{params.xmx} -XX:ParallelGCThreads=2 -Djava.io.tmpdir={resources.tmpdir}' CombineGVCFs \
                -R {input.fasta:q} -V {input.r_gvcf:q} -V {input.s_gvcf:q} -O {output.gvcf:q}
            gatk --java-options '-Xmx{params.xmx} -XX:ParallelGCThreads=2 -Djava.io.tmpdir={resources.tmpdir}' GenotypeGVCFs \
                -R {input.fasta:q} -V {output.gvcf:q} -O {output.raw:q} -G StandardAnnotation
            gatk --java-options '-Xmx{params.xmx} -XX:ParallelGCThreads=2 -Djava.io.tmpdir={resources.tmpdir}' SelectVariants \
                -R {input.fasta:q} -V {output.raw:q} --select-type-to-include SNP -O {params.selected:q}
            bcftools view -s {params.sample_order:q} -Oz -o {output.snp:q} {params.selected:q}
            bcftools index -f -t {output.snp:q}
            """


rule filter_parental_snps:
    input:
        vcf=WORK / "snp" / "SNP.vcf.gz",
        tbi=WORK / "snp" / "SNP.vcf.gz.tbi",
    output:
        vcf=WORK / "snp" / "filtered.snp.vcf.gz",
        tbi=WORK / "snp" / "filtered.snp.vcf.gz.tbi",
        allele=WORK / "snp" / "variant_RS.allele.txt",
    params:
        prefix=str(WORK / "snp" / "filtered.snp"),
        retrieve_prefix=str(WORK / "snp" / "variant_RS"),
        mq=config["vcf_filter"]["mapping_quality"],
        qd=config["vcf_filter"]["qualdepth"],
        sor=config["vcf_filter"]["strandodds"],
        script_filter=str(SCRIPT_DIR / "vcf_filter_2sample.py"),
        script_retrieve=str(SCRIPT_DIR / "variant_retrieve.py"),
    conda:
        str(ENV_DIR / "python.yaml")
    shell:
        """
        exec > {log:q} 2>&1
        python {params.script_filter:q} -vcf {input.vcf:q} -map_quality {params.mq} \
            -qualdepth {params.qd} -strandodds {params.sor} -O {params.prefix:q}
        bcftools sort -Oz -o {output.vcf:q} {params.prefix:q}.vcf
        bcftools index -f -t {output.vcf:q}
        python {params.script_retrieve:q} -vcf {output.vcf:q} -O {params.retrieve_prefix:q}
        """
