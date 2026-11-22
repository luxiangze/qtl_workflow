"""Regression checks for scientific table selection and circle geometry."""
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
WF = ROOT / "workflow/eQTL-workflow"
SCRIPTS = WF / "scripts/figures"
FIG_R = ROOT / ".pixi/envs/r/bin/Rscript"


def test_focus_circle_keeps_targets_on_other_chromosomes(tmp_path):
    (tmp_path / "bins").write_text(
        "chromosome\tbin_start\tbin_end\n"
        "pseudochromosome_1\t1\t99\n"
        "pseudochromosome_2\t1\t99\n")
    (tmp_path / "info").write_text(
        "marker\tposition\npseudochromosome_1_1\t50\npseudochromosome_2_1\t50\n")
    (tmp_path / "parsed").write_text(
        "SNP\tgene\tbeta\tt-stat\tp-value\tFDR\n"
        "pseudochromosome_1_1\tgene:g1\t1\t4\t0.001\t0.002\n"
        "pseudochromosome_2_1\tgene:g1\t-1\t-4\t0.001\t0.002\n")
    (tmp_path / "gtf").write_text(
        'pseudochromosome_2\ttest\tgene\t45\t55\t.\t+\t.\tgene_id "gene:g1";\n')
    (tmp_path / "chrlen").write_text(
        "chromosome\tlength\n" + "".join(f"pseudochromosome_{i}\t100\n" for i in (1, 2, 3)))
    (tmp_path / "detox").write_text("gene\tname\ng1\tCYP392A12\n")
    (tmp_path / "geno").write_text(
        "marker\ts1\ts2\npseudochromosome_1_1\t0\t1\npseudochromosome_2_1\t1\t0\n")
    (tmp_path / "expr").write_text("gene\ts1\ts2\ng1\t10\t20\n")
    blocks = tmp_path / "blocks"
    blocks.mkdir()
    for sample in ("s1", "s2"):
        (blocks / f"{sample}_genotype_block.txt").write_text(
            "chromosome\tgenotype\tstart\tend\tleft\tright\n" +
            "".join(f"pseudochromosome_{i}\t0\t1\t40\t1\t40\n"
                    f"pseudochromosome_{i}\t1\t41\t100\t41\t100\n" for i in (1, 2, 3)))
    cmd = [sys.executable, str(SCRIPTS / "prep_figure_tables.py")]
    for flag, name in [("parsed", "parsed"), ("bins", "bins"), ("bin-info", "info"),
                       ("bin-genotype", "geno"), ("expression", "expr"), ("gtf", "gtf"),
                       ("chrlen", "chrlen"), ("detox", "detox"), ("blocks-dir", "blocks"),
                       ("outdir", "out")]:
        cmd += [f"--{flag}", str(tmp_path / name)]
    subprocess.run(cmd + ["--cis-distance", "10", "--hotspot-min-trans", "1"], check=True,
                   capture_output=True, text=True)
    circle = pd.read_table(tmp_path / "out/fig4a_circle.tsv")
    assert list(circle["gene"]) == ["g1"]
    assert circle.iloc[0]["gene_chromosome"] == "pseudochromosome_2"
    assert circle.iloc[0]["trans_marker"] == "pseudochromosome_1_1"
    assert circle.iloc[0]["cis_marker"] == "pseudochromosome_2_1"


def test_circle_links_have_two_coordinates_and_one_page(tmp_path):
    rscript = str(FIG_R) if FIG_R.exists() else shutil.which("Rscript")
    if not rscript:
        pytest.skip("figure R environment unavailable")
    tables = tmp_path / "tables"
    tables.mkdir()
    (tables / "fig4a_circle.tsv").write_text(
        "gene\teQTL\tgene_chromosome\tgene_start\tgene_end\tgene_label\tCis_effect\tTrans_effect\tlog2FC_RS_vs._SS_\n"
        "g1\tchromosome_1:20-40\tchromosome_2\t30\t40\tnon-detox\tcis+\ttrans+\t1\n"
        "g2\tchromosome_1:20-40\tchromosome_3\t50\t60\tdetox\tcis-\ttrans-\t-1\n")
    (tmp_path / "chrlen").write_text(
        "chromosome\tlength\n" + "".join(f"chromosome_{i}\t100\n" for i in (1, 2, 3)))
    # Trace the actual drawing call: a vector silently makes lines() use 1..N as x.
    wrapper = tmp_path / "check.R"
    wrapper.write_text('''
args <- commandArgs(TRUE)
script <- args[1]
cli_args <- args[-1]
commandArgs <- function(trailingOnly = FALSE) {
    if (trailingOnly) cli_args else paste0("--file=", script)
}
link_count <- 0L
lines <- function(x, ...) {
    dots <- list(...)
    if (identical(dots$lwd, 0.4) && length(dots) == 2L) {
        stopifnot(is.matrix(x), identical(dim(x), c(60L, 2L)), max(abs(x)) < 1.1)
        link_count <<- link_count + 1L
    }
    graphics::lines(x, ...)
}
source(script)
stopifnot(link_count == 4L)
''')
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    script = Path(os.environ.get("FIGURE_CIRCLE_SCRIPT", SCRIPTS / "fig4a_circle.R"))
    subprocess.run([rscript, str(wrapper), str(script), "--tables", str(tables),
                    "--chrlen", str(tmp_path / "chrlen"), "--outdir", str(tmp_path / "out")],
                   check=True, capture_output=True, text=True, env=env, cwd=ROOT)  # .Rprofile -> renv
    if shutil.which("pdfinfo"):
        info = subprocess.check_output(["pdfinfo", str(tmp_path / "out/fig4a_circle_links.pdf")], text=True)
        assert "Pages:           1" in info


def test_figure_target_reuses_completed_inputs(tmp_path):
    pytest.importorskip("snakemake")
    # Tiny workflow dry-run checks the figure DAG without launching analysis.
    subprocess.run([sys.executable, str(WF / "test/make_tiny_data.py"),
                    "-o", str(tmp_path)], check=True, capture_output=True)
    proc = subprocess.run([sys.executable, "-m", "snakemake", "-s", str(WF / "Snakefile"),
                           "--configfile", str(tmp_path / "config.yaml"), "--directory", str(tmp_path),
                           "-n", "figures", "--quiet", "rules"],
                          check=True, capture_output=True, text=True)
    assert "prepare_figure_tables" in proc.stdout + proc.stderr
    assert "render_figures" in proc.stdout + proc.stderr
