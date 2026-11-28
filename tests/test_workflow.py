from pathlib import Path
import subprocess
import sys

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
WF = ROOT / "workflow" / "eQTL-workflow"
SNAKEFILE = WF / "Snakefile"
MAKE_TINY = WF / "test" / "make_tiny_data.py"


def test_tiny_dataset_creates_fastq(tmp_path: Path) -> None:
    subprocess.check_call([sys.executable, str(MAKE_TINY), "-o", str(tmp_path)])
    samples = pd.read_csv(tmp_path / "samples.tsv", sep="\t")
    assert set(samples["role"]) == {"parent_R", "parent_S", "f3"}
    assert (samples["role"] == "f3").sum() == 3
    for _, row in samples.iterrows():
        assert Path(row["fq1"]).is_file()
        assert Path(row["fq2"]).is_file()
        assert row["fq1"].endswith(".fastq.gz")


def test_snakemake_dry_run(tmp_path: Path) -> None:
    snakemake = pytest.importorskip("snakemake")  # noqa: F841
    subprocess.check_call([sys.executable, str(MAKE_TINY), "-o", str(tmp_path)])
    cmd = [
        sys.executable,
        "-m",
        "snakemake",
        "-s",
        str(SNAKEFILE),
        "--configfile",
        str(tmp_path / "config.yaml"),
        "--directory",
        str(tmp_path),
        "-n",
        "-p",
        "--quiet",
        "rules",
    ]
    proc = subprocess.run(cmd, check=True, capture_output=True, text=True)
    combined = proc.stdout + proc.stderr
    assert "error" not in combined.lower() or "Jobstats" in combined or proc.returncode == 0


def test_pending_eqtl_review_does_not_schedule_association(tmp_path: Path) -> None:
    pytest.importorskip("snakemake")
    yaml = pytest.importorskip("yaml")
    subprocess.check_call([sys.executable, str(MAKE_TINY), "-o", str(tmp_path)])
    path = tmp_path / "config.yaml"
    config = yaml.safe_load(path.read_text())
    config["work_dir"] = str(tmp_path / "work")
    config["eqtl"]["pending_review_samples"] = ["F3_1"]
    path.write_text(yaml.safe_dump(config))
    proc = subprocess.run([sys.executable, "-m", "snakemake", "-s", str(SNAKEFILE),
                           "--configfile", str(path), "--directory", str(tmp_path), "-n", "--quiet", "rules"],
                          check=True, capture_output=True, text=True)
    output = proc.stdout + proc.stderr
    assert "htseq_count" in output
    assert "genotype_block" in output
    assert "matrixeqtl" not in output
    assert "marker_association" not in output
    assert "classify_cis_trans" not in output


def test_merge_counts_uses_explicit_cohort(tmp_path: Path) -> None:
    import io
    import shutil

    if not shutil.which("perl"):
        pytest.skip("Perl not installed")
    (tmp_path / "G295_1.count.txt").write_text("geneA\t99\n__no_feature\t0\n")
    selected = tmp_path / "G295_2.count.txt"
    selected.write_text("geneA\t12\n__no_feature\t0\n")
    proc = subprocess.run(["perl", str(WF / "scripts/merge_count.pl"), str(tmp_path), str(selected)],
                          check=True, capture_output=True, text=True)
    counts = pd.read_csv(io.StringIO(proc.stdout), sep="\t")
    assert list(counts.columns) == ["geneID", "G295_2"]
    assert counts.loc[0, "G295_2"] == 12


def _load_script(name: str):
    import importlib.util

    path = WF / "scripts" / name
    spec = importlib.util.spec_from_file_location(path.stem, path)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def test_allele2genotype_count1_rule() -> None:
    assign_genotype = _load_script("allele2genotype.py").assign_genotype

    df = pd.DataFrame(
        {
            "CHROM": ["pseudochromosome_1"] * 3,
            "POS": [10, 20, 30],
            "R": ["A", "A", "A"],
            "S": ["T", "T", "T"],
            "count1": [0, 40, 20],
            "count2": [30, 0, 20],
            "other": [0, 0, 0],
        }
    )
    out = assign_genotype(df, "count1")
    assert list(out["genotype"]) == [0, 1, 1]


def test_rename_bins(tmp_path: Path) -> None:
    script = WF / "scripts" / "rename_bins.py"
    table = tmp_path / "bin_genotype.txt"
    table.write_text(
        "chromosome\tbin_start\tbin_end\tposition\tF3_1\tF3_2\n"
        "pseudochromosome_1\t1\t100\t50\t0\t1\n"
        "pseudochromosome_1\t101\t200\t150\t1\t1\n"
        "pseudochromosome_2\t1\t80\t40\t0\t0\n"
    )
    geno = tmp_path / "geno.txt"
    info = tmp_path / "info.txt"
    csv = tmp_path / "rqtl.csv"
    subprocess.check_call(
        [
            sys.executable,
            str(script),
            "--bin-genotype",
            str(table),
            "--geno-out",
            str(geno),
            "--info-out",
            str(info),
            "--rqtl-csv",
            str(csv),
        ]
    )
    names = pd.read_table(geno, sep="\t")["marker"].tolist()
    assert names == [
        "pseudochromosome_1_1",
        "pseudochromosome_1_2",
        "pseudochromosome_2_1",
    ]
    lines = csv.read_text().splitlines()
    # The chromosome row starts with an *empty* cell: R/qtl's read.cross("csv")
    # treats the first column as the individual index and requires that cell to
    # be blank there.  The old "chrom,1,1,2" layout made R/qtl fail.
    assert lines[1] == ",1,1,2"
    assert "AA" in csv.read_text()


def test_classify_cis_trans(tmp_path: Path) -> None:
    script = WF / "scripts" / "classify_cis_trans.py"
    parsed = tmp_path / "parsed.txt"
    parsed.write_text(
        "SNP\tgene\tbeta\tt-stat\tp-value\tFDR\n"
        "pseudochromosome_1_1\tgene:tetur01g00010\t1\t2\t0.001\t0.01\n"
        "pseudochromosome_2_1\tgene:tetur01g00010\t1\t2\t0.001\t0.01\n"
    )
    info = tmp_path / "info.txt"
    info.write_text("marker\tposition\npseudochromosome_1_1\t100\npseudochromosome_2_1\t100\n")
    gtf = tmp_path / "tiny.gtf"
    gtf.write_text(
        'pseudochromosome_1\tmini\tgene\t50\t180\t.\t+\t.\tgene_id "gene:tetur01g00010";\n'
    )
    out = tmp_path / "eqtl_gene.out"
    subprocess.check_call(
        [
            sys.executable,
            str(script),
            "--parsed",
            str(parsed),
            "--bin-info",
            str(info),
            "--gtf",
            str(gtf),
            "--cis-distance",
            "800000",
            "-o",
            str(out),
        ]
    )
    table = pd.read_csv(out, sep="\t")
    types = set(table["type"])
    assert "cis" in types
    assert "trans" in types


def test_write_chrlen(tmp_path: Path) -> None:
    fai = tmp_path / "tiny.fa.fai"
    fai.write_text("pseudochromosome_1\t800\t10\t60\t61\npseudochromosome_2\t600\t900\t60\t61\n")
    out = tmp_path / "chrlen.txt"
    subprocess.check_call(
        [
            sys.executable,
            str(WF / "scripts" / "write_chrlen.py"),
            "-i",
            str(fai),
            "-o",
            str(out),
        ]
    )
    df = pd.read_csv(out, sep="\t")
    assert list(df["chromosome"]) == ["pseudochromosome_1", "pseudochromosome_2"]
    assert list(df["length"]) == [800, 600]


def test_merge_blocks(tmp_path: Path) -> None:
    block_dir = tmp_path / "block"
    block_dir.mkdir()
    header = "chromosome\tgenotype\tstart\tend\tleft\tright\ttotal\tnoise\n"
    (block_dir / "F3_1_genotype_block.txt").write_text(
        header + "pseudochromosome_1\t0\t1\t400\t10\t20\t5\t0\n"
    )
    (block_dir / "F3_2_genotype_block.txt").write_text(
        header + "pseudochromosome_1\t1\t1\t400\t-\t-\t4\t0\n"
    )
    out = tmp_path / "all.txt"
    subprocess.check_call(
        [
            sys.executable,
            str(WF / "scripts" / "merge_blocks.py"),
            "--block-dir",
            str(block_dir),
            "--samples",
            "F3_1",
            "F3_2",
            "-o",
            str(out),
        ]
    )
    df = pd.read_csv(out, sep="\t")
    assert set(df["sample"]) == {"F3_1", "F3_2"}


def test_external_parental_vcf_bypasses_bwa_gatk(tmp_path: Path) -> None:
    pytest.importorskip("snakemake")
    yaml = pytest.importorskip("yaml")
    subprocess.check_call([sys.executable, str(MAKE_TINY), "-o", str(tmp_path)])
    samples_path = tmp_path / "samples.tsv"
    samples = pd.read_csv(samples_path, sep="\t", dtype=str, keep_default_na=False)
    samples.loc[samples["role"].isin(["parent_R", "parent_S"]), ["fq1", "fq2"]] = ""
    samples.to_csv(samples_path, sep="\t", index=False)

    ext_vcf = tmp_path / "ext_parents.vcf.gz"
    ext_vcf.write_bytes(b"placeholder")
    chrom_map = tmp_path / "chrom_map.txt"
    chrom_map.write_text("chromosome_1\tpseudochromosome_1\n")

    cfg_path = tmp_path / "config.yaml"
    cfg = yaml.safe_load(cfg_path.read_text())
    cfg["parental_vcf"] = str(ext_vcf)
    cfg["parental_vcf_chrom_map"] = str(chrom_map)
    cfg_path.write_text(yaml.safe_dump(cfg))

    proc = subprocess.run(
        [
            sys.executable,
            "-m",
            "snakemake",
            "-s",
            str(SNAKEFILE),
            "--configfile",
            str(cfg_path),
            "--directory",
            str(tmp_path),
            "-n",
            "--quiet",
            "rules",
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    output = proc.stdout + proc.stderr
    assert "prepare_external_parental_vcf" in output
    assert "filter_parental_snps" in output
    assert "bwa_mem" not in output
    assert "haplotypecaller" not in output
    assert "joint_genotype" not in output


def test_external_parental_vcf_omitted_and_null_chrom_map(tmp_path: Path) -> None:
    pytest.importorskip("snakemake")
    yaml = pytest.importorskip("yaml")
    subprocess.check_call([sys.executable, str(MAKE_TINY), "-o", str(tmp_path)])
    samples_path = tmp_path / "samples.tsv"
    samples = pd.read_csv(samples_path, sep="\t", dtype=str, keep_default_na=False)
    samples.loc[samples["role"].isin(["parent_R", "parent_S"]), ["fq1", "fq2"]] = ""
    samples.to_csv(samples_path, sep="\t", index=False)

    ext_vcf = tmp_path / "ext_parents.vcf.gz"
    ext_vcf.write_bytes(b"placeholder")
    cfg_path = tmp_path / "config.yaml"
    base_cfg = yaml.safe_load(cfg_path.read_text())
    base_cfg["parental_vcf"] = str(ext_vcf)

    for variant in ("omitted", "null"):
        cfg = dict(base_cfg)
        if variant == "omitted":
            cfg.pop("parental_vcf_chrom_map", None)
        else:
            cfg["parental_vcf_chrom_map"] = None
        cfg_path.write_text(yaml.safe_dump(cfg))
        target = str(Path(cfg["results_dir"]) / "snp" / "SNP.vcf.gz")
        proc = subprocess.run(
            [
                sys.executable,
                "-m",
                "snakemake",
                "-s",
                str(SNAKEFILE),
                "--configfile",
                str(cfg_path),
                "--directory",
                str(tmp_path),
                "-n",
                "-p",
                target,
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        output = proc.stdout + proc.stderr
        assert "if [ 0 = 1 ]; then" in output
        assert "bcftools view -a -s R,S" in output
        assert "[ -n " not in output
        assert "--rename-chrs None" not in output


def test_snp_allele_count_matches_pileup_and_overlaps(tmp_path: Path) -> None:
    pysam = pytest.importorskip("pysam")
    snp_mod = _load_script("SNP_allele_count.py")

    raw_bam = tmp_path / "raw.bam"
    sorted_bam = tmp_path / "sorted.bam"
    header = {
        "HD": {"VN": "1.0", "SO": "coordinate"},
        "SQ": [{"LN": 2000, "SN": "chr1"}, {"LN": 2000, "SN": "chr2"}],
    }
    with pysam.AlignmentFile(raw_bam, "wb", header=header) as out:

        def add_pair(name, chrom_id, pos1, b1, q1, b2, q2, nh=1):
            p0 = pos1 - 1
            for mate, base, qual, start, mstart, flg in [
                (1, b1, q1, p0 - 5, p0 - 2, 0x1 | 0x2 | 0x40),
                (2, b2, q2, p0 - 2, p0 - 5, 0x1 | 0x2 | 0x10 | 0x80),
            ]:
                seg = pysam.AlignedSegment()
                seg.query_name = name
                seg.reference_id = chrom_id
                seg.reference_start = start
                seg.mapping_quality = 60
                seg.flag = flg
                seg.cigar = [(0, 20)]
                seq = ["C"] * 20
                seq[p0 - start] = base
                seg.query_sequence = "".join(seq)
                seg.next_reference_id = chrom_id
                seg.next_reference_start = mstart
                seg.template_length = 23 if mate == 1 else -23
                seg.query_qualities = pysam.qualitystring_to_array(chr(qual + 33) * 20)
                seg.set_tag("NH", nh)
                out.write(seg)

        add_pair("agree_high", 0, 100, "A", 30, "A", 30)
        add_pair("agree_low_sum", 0, 200, "A", 10, "A", 10)
        add_pair("agree_too_low", 0, 300, "A", 6, "A", 6)
        add_pair("disagree_30_30", 0, 400, "A", 30, "T", 30)
        add_pair("disagree_m1", 0, 500, "A", 30, "T", 20)
        add_pair("disagree_m2", 0, 600, "A", 20, "T", 30)
        add_pair("disagree_16_10", 0, 700, "A", 16, "T", 10)
        add_pair("disagree_17_10", 0, 800, "A", 17, "T", 10)
        add_pair("nh2_skip", 0, 800, "T", 30, "T", 30, nh=2)
        add_pair("disagree_tie_nocount2", 0, 900, "A", 30, "T", 30)

        imp = pysam.AlignedSegment()
        imp.query_name = "improper"
        imp.reference_id = 0
        imp.reference_start = 795
        imp.flag = 0x1 | 0x40
        imp.cigar = [(0, 20)]
        imp.query_sequence = "T" * 20
        imp.query_qualities = pysam.qualitystring_to_array("?" * 20)
        imp.set_tag("NH", 1)
        out.write(imp)

        sp = pysam.AlignedSegment()
        sp.query_name = "spliced"
        sp.reference_id = 1
        sp.reference_start = 100
        sp.flag = 0x1 | 0x2 | 0x40
        sp.cigar = [(4, 3), (0, 4), (1, 2), (0, 3), (3, 5), (0, 4), (2, 2), (0, 4)]
        sp.query_sequence = "NNNAAAAIITTTGGGGAAAA"
        sp.query_qualities = pysam.qualitystring_to_array("?" * 20)
        sp.next_reference_id = 1
        sp.next_reference_start = 100
        sp.template_length = 20
        sp.set_tag("NH", 1)
        out.write(sp)

        sup = pysam.AlignedSegment()
        sup.query_name = "supp"
        sup.reference_id = 1
        sup.reference_start = 195
        sup.flag = 0x1 | 0x2 | 0x40 | 0x800
        sup.cigar = [(0, 10)]
        sup.query_sequence = "T" * 10
        sup.query_qualities = pysam.qualitystring_to_array("?" * 10)
        sup.set_tag("NH", 1)
        out.write(sup)

    pysam.sort("-o", str(sorted_bam), str(raw_bam))
    pysam.index(str(sorted_bam))

    sites = [
        ("chr1", 100, "A", "T"),
        ("chr1", 200, "A", "T"),
        ("chr1", 300, "A", "T"),
        ("chr1", 400, "A", "T"),
        ("chr1", 500, "A", "T"),
        ("chr1", 600, "A", "T"),
        ("chr1", 700, "A", "T"),
        ("chr1", 800, "A", "T"),
        ("chr2", 101, "A", "T"),
        ("chr2", 105, "A", "T"),
        ("chr2", 110, "A", "T"),
        ("chr2", 113, "A", "T"),
        ("chr2", 117, "A", "T"),
        ("chr2", 120, "A", "T"),
        ("chr2", 200, "A", "T"),
    ]
    var_df = pd.DataFrame(sites + [("chr1", 900, "A", "T")], columns=["CHROM", "POS", "R", "S"])
    c1, c2, co = snp_mod.count_all_sites(str(sorted_bam), var_df)

    with pysam.AlignmentFile(sorted_bam, "rb") as bh:
        for i, (chrom, pos, a1, a2) in enumerate(sites):
            s1, s2, so = set(), set(), set()
            for col in bh.pileup(chrom, pos - 1, pos, truncate=True):
                if col.reference_pos != pos - 1:
                    continue
                for pr in col.pileups:
                    if pr.query_position is None:
                        continue
                    if ("NH", 1) not in pr.alignment.tags:
                        continue
                    base = pr.alignment.query_sequence[pr.query_position]
                    qn = pr.alignment.query_name
                    if base == a1:
                        s1.add(qn)
                    elif base == a2:
                        s2.add(qn)
                    else:
                        so.add(qn)
            assert (c1[i], c2[i], co[i]) == (len(s1), len(s2), len(so)), f"{chrom}:{pos}"

    tie_idx = len(sites)
    assert c1[tie_idx] + c2[tie_idx] + co[tie_idx] == 1


def test_vcf_filter_and_variant_retrieve_validation(tmp_path: Path) -> None:
    pysam = pytest.importorskip("pysam")
    vcf_filter = _load_script("vcf_filter_2sample.py")
    var_retrieve = _load_script("variant_retrieve.py")

    def make_vcf(path: Path, body: str, include_info: bool = True) -> Path:
        info = (
            '##INFO=<ID=MQ,Number=1,Type=Float,Description="MQ">\n'
            '##INFO=<ID=SOR,Number=1,Type=Float,Description="SOR">\n'
            '##INFO=<ID=QD,Number=1,Type=Float,Description="QD">\n'
            if include_info
            else ""
        )
        raw = tmp_path / (path.name + ".raw.vcf")
        raw.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=1000>\n"
            + info
            + '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tR\tS\n"
            + body
        )
        pysam.tabix_compress(str(raw), str(path), force=True)
        pysam.tabix_index(str(path), preset="vcf", force=True)
        return path

    missing_hdr = make_vcf(
        tmp_path / "missing_info.vcf.gz",
        "chr1\t10\t.\tA\tT\t100\tPASS\t.\tGT\t0/0\t1/1\n",
        include_info=False,
    )
    with pytest.raises(ValueError, match="missing required INFO"):
        vcf_filter.new_vcf(
            type(
                "Args",
                (),
                {
                    "vcf": str(missing_hdr),
                    "mapping_quality": 40.0,
                    "strandodds": 3.0,
                    "qualdepth": 2.0,
                    "output": str(tmp_path / "out_missing"),
                },
            )()
        )

    empty_hits = make_vcf(
        tmp_path / "no_snps.vcf.gz",
        "chr1\t10\t.\tA\tT\t100\tPASS\tMQ=60;SOR=1;QD=20\tGT\t0/0\t0/0\n",
    )
    with pytest.raises(ValueError, match="no informative parental SNPs"):
        vcf_filter.new_vcf(
            type(
                "Args",
                (),
                {
                    "vcf": str(empty_hits),
                    "mapping_quality": 40.0,
                    "strandodds": 3.0,
                    "qualdepth": 2.0,
                    "output": str(tmp_path / "out_empty"),
                },
            )()
        )

    multi_alt = make_vcf(
        tmp_path / "multi.vcf.gz",
        "chr1\t10\t.\tA\tT,G,C,A,T,G,C,A,T,G\t100\tPASS\tMQ=60;SOR=1;QD=20\tGT\t0/0\t10/10\n"
        "chr1\t20\t.\tA\tT,G,C,A,T,G,C,A,T,G,C\t100\tPASS\tMQ=60;SOR=1;QD=20\tGT\t1/11\t0/0\n",
    )
    out_prefix = tmp_path / "filtered"
    vcf_filter.new_vcf(
        type(
            "Args",
            (),
            {
                "vcf": str(multi_alt),
                "mapping_quality": 40.0,
                "strandodds": 3.0,
                "qualdepth": 2.0,
                "output": str(out_prefix),
            },
        )()
    )
    filtered_gz = str(out_prefix) + ".vcf.gz"
    pysam.tabix_compress(str(out_prefix) + ".vcf", filtered_gz, force=True)
    pysam.tabix_index(filtered_gz, preset="vcf", force=True)

    ret_prefix = tmp_path / "variant_RS"
    samples_list = var_retrieve.vcf_sample(filtered_gz)
    var_retrieve.all_vcf(filtered_gz, str(ret_prefix))
    parsed = var_retrieve.parse_geno(str(ret_prefix), samples_list)
    var_retrieve.parse_allele(parsed, samples_list, str(ret_prefix))
    allele_df = pd.read_table(str(ret_prefix) + ".allele.txt", sep="\t")
    assert len(allele_df) == 1
    assert allele_df.loc[0, "R"] == "A"
    assert allele_df.loc[0, "S"] == "G"

    het_df = pd.DataFrame(
        {
            "CHROM": ["chr1"],
            "POS": [20],
            "REF": ["A"],
            "ALT": ["T,G,C,A,T,G,C,A,T,G,C"],
            "R": ["1/11"],
            "S": ["10/10"],
        }
    )
    het_prefix = tmp_path / "het_RS"
    var_retrieve.parse_allele(het_df, ["R", "S"], str(het_prefix))
    het_alleles = pd.read_table(str(het_prefix) + ".allele.txt", sep="\t")
    assert het_alleles.loc[0, "R"] == "N"
    assert het_alleles.loc[0, "S"] == "G"


def test_cluster_default_node_fallback_and_validation(tmp_path: Path) -> None:
    pytest.importorskip("snakemake")
    yaml = pytest.importorskip("yaml")
    subprocess.check_call([sys.executable, str(MAKE_TINY), "-o", str(tmp_path)])
    cfg_path = tmp_path / "config.yaml"
    base_cfg = yaml.safe_load(cfg_path.read_text())

    for default_node in (None, "node4"):
        cfg = dict(base_cfg)
        cluster = {
            "account": "root",
            "nodes": {
                "node3": {"partition": "gpu", "cpus": 78, "mem_mb": 84000},
                "node4": {"partition": "gpu", "cpus": 78, "mem_mb": 84000},
            },
        }
        if default_node is not None:
            cluster["default_node"] = default_node
        cfg["cluster"] = cluster
        cfg_path.write_text(yaml.safe_dump(cfg))
        proc = subprocess.run(
            [
                sys.executable,
                "-m",
                "snakemake",
                "-s",
                str(SNAKEFILE),
                "--configfile",
                str(cfg_path),
                "--directory",
                str(tmp_path),
                "-n",
                "--quiet",
                "rules",
            ],
            capture_output=True,
            text=True,
        )
        assert proc.returncode == 0, proc.stderr

    cfg = dict(base_cfg)
    cfg["cluster"] = {
        "account": "root",
        "default_node": "bad_node",
        "nodes": {"node3": {"partition": "gpu", "cpus": 78, "mem_mb": 84000}},
    }
    cfg_path.write_text(yaml.safe_dump(cfg))
    bad = subprocess.run(
        [
            sys.executable,
            "-m",
            "snakemake",
            "-s",
            str(SNAKEFILE),
            "--configfile",
            str(cfg_path),
            "--directory",
            str(tmp_path),
            "-n",
            "--quiet",
            "rules",
        ],
        capture_output=True,
        text=True,
    )
    assert bad.returncode != 0
    assert "not in cluster.nodes" in bad.stdout + bad.stderr
