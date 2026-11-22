import gzip
import hashlib
import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "workflow/eQTL-workflow/scripts" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_manifest_pairs_and_roles():
    module = load("make_samples_rustfs")
    keys = [
        "batch/G295-1/laneB_1.fq.gz", "batch/G295-1/laneB_2.fq.gz",
        "batch/G295-1/laneA_1.fq.gz", "batch/G295-1/laneA_2.fq.gz",
        "HRKF_000_2608421B01/WGS/22i/RawData/22i_WGS_1_R1.fq.gz",
        "HRKF_000_2608421B01/WGS/22i/RawData/22i_WGS_1_R2.fq.gz",
        "HRKF_000_2608421B01/WGS/SSi/RawData/SSi_WGS_1_R1.fq.gz",
        "HRKF_000_2608421B01/WGS/SSi/RawData/SSi_WGS_1_R2.fq.gz",
    ]
    snapshot = {"truncated": False, "items": [{"key": k, "size_bytes": 1, "is_dir": False} for k in keys]}
    md5 = {k: "a" * 32 for k in keys}
    rows, excluded = module.build_samples(snapshot, {"G295-1": {"NAME": "1-1-1"}, "G295-2": {}}, md5, "rustfs/tu-eqtl")
    assert [r["role"] for r in rows] == ["parent_R", "parent_S", "f3"]
    assert rows[0]["orig_id"] == "22i"
    assert rows[1]["orig_id"] == "SSi"
    assert rows[2]["sample"] == "G295_1"
    assert rows[2]["fq1"].split(";")[0].endswith("laneA_1.fq.gz")
    assert excluded == [{"orig_id": "G295-2", "reason": "missing from bucket"}]
    snapshot["truncated"] = True
    with pytest.raises(ValueError, match="truncated"):
        module.build_samples(snapshot, {}, md5, "rustfs/tu-eqtl")
    snapshot["truncated"] = False
    del md5[keys[0]]
    with pytest.raises(ValueError, match="checksum"):
        module.build_samples(snapshot, {"G295-1": {}}, md5, "rustfs/tu-eqtl")


def test_local_batch_manifest_and_multilane(tmp_path):
    module = load("make_samples_rustfs")
    batch = tmp_path / "batch310"
    sample = batch / "G295-1"
    sample.mkdir(parents=True)
    sums = []
    for lane in ["laneB", "laneA"]:
        for read in [1, 2]:
            path = sample / f"{lane}_{read}.fq.gz"
            path.write_bytes(gzip.compress(b"reads"))
            sums.append(f"{hashlib.md5(path.read_bytes()).hexdigest()}  G295-1/{path.name}\n")
    (batch / "md5.txt").write_text("".join(sums))
    rows, excluded = module.add_local_batches([], {"G295-1": {"NAME": "1-1-1"}}, [batch])
    assert not excluded
    assert rows[0]["sample"] == "G295_1"
    assert rows[0]["name"] == "1-1-1"
    assert rows[0]["fq1"].split(";")[0].endswith("laneA_1.fq.gz")
    assert Path(rows[0]["fq1"].split(";")[0]).is_absolute()
    assert module.add_local_batches(rows, {"G295-1": {"NAME": "1-1-1"}}, [batch])[0] == rows
    with pytest.raises(ValueError, match="manifest"):
        module.add_local_batches([], {"G295-2": {}}, [batch])
    (sample / "laneA_2.fq.gz").unlink()
    with pytest.raises(ValueError, match="missing"):
        module.add_local_batches([], {"G295-1": {}}, [batch])


def test_local_fetch_checksum_preserves_sources(tmp_path, monkeypatch):
    module = load("fetch_rustfs")
    sources = []
    for name, text in [("laneA", b"first"), ("laneB", b"second")]:
        path = tmp_path / f"{name}.gz"
        path.write_bytes(gzip.compress(text))
        sources.append(path)
    original = [path.read_bytes() for path in sources]
    sums = [hashlib.md5(data).hexdigest() for data in original]
    monkeypatch.setattr(module.subprocess, "run", lambda *a, **k: pytest.fail("local data must not use rc"))
    output = tmp_path / "merged.gz"
    module.fetch_read([str(path) for path in sources], sums, output, "rc")
    assert gzip.decompress(output.read_bytes()) == b"firstsecond"
    assert [path.read_bytes() for path in sources] == original
    with pytest.raises(ValueError, match="MD5"):
        module.fetch_read([str(sources[0])], ["0" * 32], output, "rc")
    assert gzip.decompress(output.read_bytes()) == b"firstsecond"
    assert [path.read_bytes() for path in sources] == original


def test_verify_local_batch_success_and_mismatch(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "workflow/eQTL-workflow/scripts"))
    module = load("verify_local_batch")
    batch = tmp_path / "batch"
    folder = batch / "G295-1"
    folder.mkdir(parents=True)
    sums = []
    for read in [1, 2]:
        source = folder / f"lane_{read}.fq.gz"
        source.write_bytes(gzip.compress(b"reads"))
        sums.append(f"{hashlib.md5(source.read_bytes()).hexdigest()}  G295-1/{source.name}\n")
    (batch / "md5.txt").write_text("".join(sums))
    output = tmp_path / "checksums.json"
    assert module.verify(batch, output, 2)["status"] == "passed"
    source.write_bytes(b"corrupt")
    with pytest.raises(ValueError, match="MD5"):
        module.verify(batch, output, 2)
    import json
    report = json.loads(output.read_text())
    assert report["status"] == "failed"
    assert len(report["failed"]) == 1
    assert source.read_bytes() == b"corrupt"


def test_fetch_order_checksum_and_proxy(tmp_path, monkeypatch):
    module = load("fetch_rustfs")
    sources = []
    sums = []
    for text in ["first", "second"]:
        path = tmp_path / f"{text}.gz"
        path.write_bytes(gzip.compress(text.encode()))
        sources.append(f"rustfs/test/{text}.gz")
        sums.append(hashlib.md5(path.read_bytes()).hexdigest())
    calls = []

    def download(command, check, env):
        calls.append(command)
        assert not any(key.lower().endswith("_proxy") for key in env)
        Path(command[-1]).write_bytes((tmp_path / command[-2].rsplit("/", 1)[-1]).read_bytes())

    monkeypatch.setenv("HTTPS_PROXY", "http://example.invalid")
    monkeypatch.setattr(module.subprocess, "run", download)
    output = tmp_path / "merged.gz"
    receipt = module.fetch_read(sources, sums, output, "rc")
    assert gzip.decompress(output.read_bytes()) == b"firstsecond"
    assert len(receipt) == 2
    original = output.read_bytes()
    with pytest.raises(ValueError, match="MD5"):
        module.fetch_read(sources, ["0" * 32, sums[1]], output, "rc")
    assert output.read_bytes() == original
    assert len(calls) == 3


def test_scatter_preserves_reference_order(tmp_path):
    module = load("scatter_intervals")
    fai = tmp_path / "ref.fai"
    fai.write_text("pseudochromosome_1\t100\t0\t0\t0\npseudochromosome_2\t80\t0\t0\t0\nscaffold_42\t5\t0\t0\t0\n")
    shards = module.scatter(fai, ["pseudochromosome_1", "pseudochromosome_2"])
    assert shards == {"pseudochromosome_1": ["pseudochromosome_1:1-100"], "pseudochromosome_2": ["pseudochromosome_2:1-80"], "other": ["scaffold_42:1-5"]}


def test_genotype_block_accepts_allele_count_coordinates(tmp_path):
    import subprocess
    import sys

    counts = tmp_path / "geno.tsv"
    counts.write_text("CHROM\tPOS\t22i\tSSi\tcount1\tcount2\tother\ttotal_allele\tgenotype\n" +
                      "".join(f"pseudochromosome_1\t{pos}\tA\tT\t0\t20\t0\t20\t0\n" for pos in range(10, 110, 10)))
    lengths = tmp_path / "chrlen.txt"
    lengths.write_text("chromosome\tlength\npseudochromosome_1\t1000\n")
    prefix = tmp_path / "block"
    proc = subprocess.run([sys.executable, str(ROOT / "workflow/eQTL-workflow/scripts/genotype_block.py"),
                           "-count", str(counts), "-chrLen", str(lengths), "-O", str(prefix),
                           "-dilute", "-dilute_step", "10", "-extension_SNP", "3",
                           "-extension_range", "50", "--seed", "7"], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    assert "pseudochromosome_1" in prefix.with_suffix(".txt").read_text()


def test_gtf_contigs_and_gene_features(tmp_path):
    module = load("add_gtf_genes")
    gff = tmp_path / "ref.gff3"
    gff.write_text("scaffold_042\tsrc\tgene\t1\t100\t.\t+\t.\tID=gene:g1\n")
    gtf = tmp_path / "ref.gtf"
    gtf.write_text('scaffold_042\tsrc\texon\t2\t90\t.\t+\t.\tgene_id "gene:g1"; transcript_id "t1";\n')
    fai = tmp_path / "ref.fai"
    fai.write_text("scaffold_42\t120\t0\t0\t0\n")
    module.add_genes(gff, gtf, fai)
    lines = gtf.read_text().splitlines()
    assert len(lines) == 2
    assert all(line.startswith("scaffold_42\t") for line in lines)
    assert lines[0].split("\t")[2] == "gene"


def test_pilot_qc_reports_failure_without_bypassing_gate(tmp_path):
    import json

    module = load("pilot_qc")
    work = tmp_path / "work"
    results = tmp_path / "results"
    (work / "qc/fastp").mkdir(parents=True)
    (work / "qc/strandedness.json").write_text('{"stranded": "no"}')
    for parent in ["22i", "SSi"]:
        (work / "qc/fastp" / f"{parent}.json").write_text(json.dumps({"summary": {
            "before_filtering": {"total_reads": 100}, "after_filtering": {"total_reads": 90}}}))
    (work / "snp").mkdir()
    (work / "snp/variant_RS.allele.txt").write_text("CHROM\tPOS\t22i\tSSi\n" + "chr1\t1\tA\tT\n" * 1001)
    (work / "genotype/block").mkdir(parents=True)
    samples = ["G295_210", "G295_107"]
    for sample, mapped in zip(samples, [41.79, 80]):
        folder = work / "star" / sample
        folder.mkdir(parents=True)
        (folder / f"{sample}Log.final.out").write_text(f"Uniquely mapped reads % | {mapped}%\n")
        (work / "genotype/block" / f"{sample}_genotype_block.txt").write_text("chromosome\nchr1\nchr2\nchr3\n")
    config = {"work_dir": str(work), "results_dir": str(results), "expected_f3": 500,
              "pilot_samples": samples, "gatk": {"scatter_primary": ["chr1", "chr2", "chr3"]}}
    with pytest.raises(ValueError, match="mapping"):
        module.validate(config)
    report = json.loads((results / "pilot_qc.json").read_text())
    assert report["status"] == "failed"
    assert set(report["rna"]) == set(samples)
    assert len(report["checks"]) == 1
    config["pilot_qc"] = {"low_unique_mapping_warnings": {"G295_210": "User approved retention pending final eQTL review"}}
    config["eqtl"] = {"pending_review_samples": ["G295_210"]}
    report = module.validate(config)
    assert report["status"] == "passed_with_warnings"
    assert report["eqtl_pending_review_samples"] == ["G295_210"]
    assert not report["checks"]
    assert len(report["warnings"]) == 1
    assert report["warnings"][0]["sample"] == "G295_210"
    assert report["warnings"][0]["threshold_percent"] == 50
    assert report["warnings"][0]["reason"] == config["pilot_qc"]["low_unique_mapping_warnings"]["G295_210"]
    (work / "star/G295_107/G295_107Log.final.out").write_text("Uniquely mapped reads % | 40%\n")
    with pytest.raises(ValueError, match="G295_107"):
        module.validate(config)
    (work / "star/G295_107/G295_107Log.final.out").write_text("Uniquely mapped reads % | 80%\n")
    (work / "genotype/block/G295_210_genotype_block.txt").write_text("chromosome\nchr1\n")
    with pytest.raises(ValueError, match="missing primary chromosome"):
        module.validate(config)


def test_node_budgets_and_distribution():
    module = load("hpc_resources")
    nodes = {"node2": {"cpus": 112}, "node3": {"cpus": 78}, "node4": {"cpus": 78}}
    mapping = module.assign_nodes([f"G295_{i}" for i in range(1, 501)], nodes)
    from collections import Counter
    counts = Counter(mapping.values())
    assert abs(counts["node3"] - counts["node4"]) <= 1
    assert 200 < counts["node2"] < 215


def test_node_weight_override_shifts_load():
    module = load("hpc_resources")
    nodes = {"node2": {"cpus": 112, "weight": 400}, "node3": {"cpus": 78}, "node4": {"cpus": 78}}
    from collections import Counter
    counts = Counter(module.assign_nodes([f"G295_{i}" for i in range(1, 501)], nodes).values())
    assert counts["node2"] > 330
    assert abs(counts["node3"] - counts["node4"]) <= 1


def test_fetch_job_memory_covers_client_buffer():
    module = load("hpc_resources")
    assert module.MEMORY["fetch_fastq"] >= 2048


def test_strandedness_consensus(tmp_path):
    module = load("infer_strandedness")
    paths = []
    for i in range(2):
        path = tmp_path / f"{i}.txt"
        path.write_text("N_unmapped\t0\t0\t0\ngene1\t100\t3\t97\ngene2\t100\t3\t97\n")
        paths.append(path)
    assert module.infer(paths)["stranded"] == "reverse"
    paths[1].write_text("gene1\t100\t97\t3\n")
    with pytest.raises(ValueError, match="disagree"):
        module.infer(paths)
