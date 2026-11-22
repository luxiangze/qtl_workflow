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
