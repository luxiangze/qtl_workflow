"""Optional paper figure reproduction: invoke the explicit `figures` target."""
FIGURE_PANELS = [
    "fig1b_recombination_histogram", "fig1c_recombination_genotype_ratio",
    "fig2a_eqtl_scatter", "fig2b_trans_eqtl_significance", "fig2c_trans_eqtl_hotspots",
    "fig3c_hs1_log2fc", "fig4a_circle_links", "fig4b_epistasis_boxplot",
    "figure1_recombination", "figure2_eqtl_atlas", "figure4_hotspot_expression",
]
FIGURE_TABLES = [
    "bins.tsv", "eqtl_table.tsv", "recombination_histogram.tsv",
    "recombination_density.tsv", "genotype_ratio.tsv", "trans_window_counts.tsv",
    "hotspot_windows.tsv", "hs1_log2fc.tsv", "fig4a_circle.tsv",
    "fig4b_epistasis_boxplot.tsv", "figure_summary.json",
]
FIGURE_IMAGES = [panel + "." + ext for panel in FIGURE_PANELS for ext in ("pdf", "png")]
FIGURE_FILES = FIGURE_TABLES + ["out/" + name for name in FIGURE_IMAGES]
FIGURE_WORK = WORK / "figures"
FIGURE_SCRIPTS = SCRIPT_DIR / "figures"
# The project root holds the single pixi workspace (default + r environments) and renv.
PROJECT_ROOT = next(p for p in WORKDIR.parents if (p / "pixi.toml").exists())
PROJECT_MANIFEST = PROJECT_ROOT / "pixi.toml"


rule figures:
    input:
        [RESULTS / "figures" / name for name in FIGURE_FILES],


rule prepare_figure_tables:
    input:
        parsed=WORK / "eqtl/MatrixeQTL/all.parsed.txt",
        bins=WORK / "eqtl/genotype_bin.txt",
        info=WORK / "eqtl/bin_genotype.info",
        geno=WORK / "eqtl/bin_genotype.new.txt",
        expr=WORK / "expression/all_normalizedbyDESeq.txt",
        gtf=GTF,
        chrlen=WORK / "ref/chrlen.txt",
        detox=WORKDIR / "config/figures/detox_genes.tsv",
        blocks=expand(WORK / "genotype/block/{sample}_genotype_block.txt", sample=F3_SAMPLES),
        script=FIGURE_SCRIPTS / "prep_figure_tables.py",
    output:
        [FIGURE_WORK / name for name in FIGURE_TABLES],
    params:
        controller=str(PROJECT_MANIFEST),
        block_dir=str(WORK / "genotype/block"),
        outdir=str(FIGURE_WORK),
        samples=",".join(F3_SAMPLES),
    shell:
        """
        pixi run --manifest-path {params.controller:q} python {input.script:q} \
            --parsed {input.parsed:q} --bins {input.bins:q} --bin-info {input.info:q} \
            --bin-genotype {input.geno:q} --expression {input.expr:q} --gtf {input.gtf:q} \
            --chrlen {input.chrlen:q} --detox {input.detox:q} --blocks-dir {params.block_dir:q} \
            --samples {params.samples:q} --focus auto --outdir {params.outdir:q} > {log:q} 2>&1
        """


rule render_figures:
    input:
        tables=[FIGURE_WORK / name for name in FIGURE_TABLES],
        scripts=list(FIGURE_SCRIPTS.glob("*.R")),
        chrlen=WORK / "ref/chrlen.txt",
    output:
        [FIGURE_WORK / "out" / name for name in FIGURE_IMAGES],
    params:
        root=str(PROJECT_ROOT),
        script=str(FIGURE_SCRIPTS / "render_all.R"),
        tables=str(FIGURE_WORK),
        outdir=str(FIGURE_WORK / "out"),
        hotspots=str(FIGURE_WORK / "hotspot_windows.tsv"),
    shell:
        # Resolve paths first, then run R from the project root so .Rprofile activates renv.
        """
        tables=$(realpath -m {params.tables:q}); outdir=$(realpath -m {params.outdir:q})
        chrlen=$(realpath -m {input.chrlen:q}); hotspots=$(realpath -m {params.hotspots:q})
        logfile=$(realpath -m {log:q})
        cd {params.root:q} && pixi run --manifest-path pixi.toml -e r Rscript {params.script:q} \
            "$tables" "$outdir" "$chrlen" "$hotspots" > "$logfile" 2>&1
        """


if WORK != RESULTS:
    rule publish_figures:
        input:
            [FIGURE_WORK / name for name in FIGURE_FILES],
        output:
            [RESULTS / "figures" / name for name in FIGURE_FILES],
        params:
            script=str(FIGURE_SCRIPTS / "publish_figures.py"),
            controller=str(PROJECT_MANIFEST),
            work=str(FIGURE_WORK),
            results=str(RESULTS / "figures"),
            files=FIGURE_FILES,
        shell:
            "pixi run --manifest-path {params.controller:q} python {params.script:q} --work {params.work:q} --results {params.results:q} --files {params.files:q} > {log:q} 2>&1"


FIGURE1_PANELS = [
    "fig1b_recombination_histogram",
    "fig1c_recombination_genotype_ratio",
    "figure1_recombination",
]
FIGURE1_TABLES = [
    "recombination_histogram.tsv",
    "recombination_density.tsv",
    "genotype_ratio.tsv",
    "figure1_summary.json",
]
FIGURE1_IMAGES = [panel + "." + ext for panel in FIGURE1_PANELS for ext in ("pdf", "png")]
FIGURE1_FILES = FIGURE1_TABLES + ["out/" + name for name in FIGURE1_IMAGES]
FIGURE1_WORK = WORK / "figures_fig1"
FIGURE1_RESULTS = (RESULTS / "figures_fig1") if WORK != RESULTS else FIGURE1_WORK


rule figure1:
    input:
        [FIGURE1_RESULTS / name for name in FIGURE1_FILES],


rule prepare_figure1_tables:
    input:
        chrlen=WORK / "ref/chrlen.txt",
        blocks=expand(WORK / "genotype/block/{sample}_genotype_block.txt", sample=F3_SAMPLES),
        script=FIGURE_SCRIPTS / "prep_figure_tables.py",
    output:
        [FIGURE1_WORK / name for name in FIGURE1_TABLES],
    params:
        controller=str(PROJECT_MANIFEST),
        block_dir=str(WORK / "genotype/block"),
        outdir=str(FIGURE1_WORK),
        samples=",".join(F3_SAMPLES),
    shell:
        """
        pixi run --manifest-path {params.controller:q} python {input.script:q} \
            --recomb-only --chrlen {input.chrlen:q} --blocks-dir {params.block_dir:q} \
            --samples {params.samples:q} --outdir {params.outdir:q} > {log:q} 2>&1
        """


rule render_figure1:
    input:
        tables=[FIGURE1_WORK / name for name in FIGURE1_TABLES],
        script=FIGURE_SCRIPTS / "fig1_recombination.R",
        helper=FIGURE_SCRIPTS / "figure_helpers.R",
    output:
        [FIGURE1_WORK / "out" / name for name in FIGURE1_IMAGES],
    params:
        root=str(PROJECT_ROOT),
        tables=str(FIGURE1_WORK),
        outdir=str(FIGURE1_WORK / "out"),
    shell:
        """
        tables=$(realpath -m {params.tables:q}); outdir=$(realpath -m {params.outdir:q})
        logfile=$(realpath -m {log:q})
        cd {params.root:q} && pixi run --manifest-path pixi.toml -e r Rscript {input.script:q} \
            --tables "$tables" --outdir "$outdir" > "$logfile" 2>&1
        """


if WORK != RESULTS:
    rule publish_figure1:
        input:
            [FIGURE1_WORK / name for name in FIGURE1_FILES],
        output:
            [FIGURE1_RESULTS / name for name in FIGURE1_FILES],
        params:
            script=str(FIGURE_SCRIPTS / "publish_figures.py"),
            controller=str(PROJECT_MANIFEST),
            work=str(FIGURE1_WORK),
            results=str(FIGURE1_RESULTS),
            files=FIGURE1_FILES,
        shell:
            "pixi run --manifest-path {params.controller:q} python {params.script:q} --work {params.work:q} --results {params.results:q} --files {params.files:q} > {log:q} 2>&1"
