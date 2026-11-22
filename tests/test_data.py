from pathlib import Path


def test_workflow_layout_exists() -> None:
    root = Path(__file__).resolve().parents[1]
    wf = root / "workflow" / "eQTL-workflow"
    assert (wf / "Snakefile").is_file()
    assert (wf / "config" / "config.yaml").is_file()
    assert (wf / "scripts" / "allele2genotype.py").is_file()
