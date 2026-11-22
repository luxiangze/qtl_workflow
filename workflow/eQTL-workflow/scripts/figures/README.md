# Ji et al. 2023 figure reproduction

These scripts redraw the panels supported by the F3 genotype and expression
data. The same R code reads our prepared tables and the paper's extracted
Source Data. Each panel is saved as a vector PDF and a 300 dpi PNG.

The 2026-10-23 visual revision uses a shared white-background theme, compact
panel tags, muted ordinary-gene points and highlighted detoxification genes.
Three assembled plates are also generated: `figure1_recombination`,
`figure2_eqtl_atlas`, and `figure4_hotspot_expression` (PDF and PNG). Circle
chromosome sectors share one radius, separated by 5-degree gaps. Link color
encodes trans direction, radial placement encodes cis direction, and filled
purple symbols identify detoxification genes. Gene labels fall back to IDs
when a specific gene name is unavailable. Association counts and thresholds
are unchanged. Previous renders are retained in `previous_style/`.

Figure 2 hotspot labels anchor to the maximum window count in each merged
region; selection and directional tests still use the full merged-region
counts. RDS files written alongside scratch renders allow lossless vector
composition and are not required to view the delivered PDF/PNG files.

## Panel mapping

| Panel | Script | Quantity |
|---|---|---|
| 1b | `fig1_recombination.R` | Recombination events per family and chromosome |
| 1c | `fig1_recombination.R` | Events in 200 kb windows (100 kb step); RS proportion every 50 kb |
| 2a | `fig2_eqtl_atlas.R` | Gene position versus eQTL position; cis/trans and detox classes |
| 2b | `fig2_eqtl_atlas.R` | Trans association significance |
| 2c | `fig2_eqtl_atlas.R` | Up/down trans associations in 200 kb windows; threshold 100, adjacent windows merged |
| 3c | `fig3c_hs1_log2fc.R` | RS/SS mean-expression log2 fold change at the focus window |
| 4a | `fig4a_circle.R` | Focus-window trans targets that also carry a significant cis eQTL |
| 4b analogue | `fig4b_epistasis_boxplot.R` | Expression stratified by local and focus-marker genotype |

Fig. 1a is a crossing schematic. Fig. 3a/b/d/e, 4c/d, 5, 6 and 7 need NIL,
RNAi, qPCR or structural data absent from this re-analysis.

## Interpretation

`--focus auto` selects the highest-count merged hotspot from this run. Its HS
numbering is local to this analysis and does not identify a paper HS locus.
`--focus manual` defaults to the paper HS1 interval, Chr. 1:12.4–12.6 Mb.
Both are retained in the delivered figures, with the interval in each caption.
The original paper selected HS1 for its detoxification effects; automatic
selection of our strongest hotspot is an exploratory analogue.

Our current table has 24,831 chromosome-level associations (2,439 cis; 22,392
trans), 2,174 bins and 30 merged hotspot regions. The paper Source Data panel
2a/b has 16,248 labeled associations (5,685 cis; 10,563 trans). Supplementary
Data 3 has 16,722 rows, including rows outside these two labels. Do not equate
the raw supplementary row count with the labeled panel count.

The strongest run hotspot is Chr. 1:26.6–26.8 Mb, with 1,665 associations to
1,665 distinct genes; 68 of these genes also carry a cis eQTL. The paper HS1
interval has 14 associations and one gene with both cis and trans eQTLs in our
run, versus 182 and 79 in the paper. Differences in sample count alone have
not been shown to explain these discrepancies.

CYP392A12 (`tetur03g00830`) has no significant cis association in our current
results. The prior fallback to its strongest association at Chr. 1:22.674 Mb
was incorrect: that association is trans under the 800 kb definition. Our
boxplots now use the bin overlapping CYP392A12, `pseudochromosome_1_570`, and
label it **local bin**. The focus marker is selected by total trans target
count in the chosen interval. These boxplots are descriptive and include no
interaction test; they do not establish epistasis or a significant association
between CYP392A12 and the chosen hotspot.

The standalone preparation can include all 500 archived genotype-block files
for recombination panels, with 496 matched expression libraries. The Snakemake
target passes the configured F3 cohort explicitly (496 in production), so its
recombination panels use that cohort. The summary JSON records the counts.

## Reproduce

Table preparation runs in the root pixi `default` environment. Rendering runs in
the root pixi `r` environment, whose R packages are locked by `renv.lock`; run R
from the repository root so `.Rprofile` activates the renv library
(`pixi run -e r r-restore` rebuilds it).

The optional workflow target prepares tables from the configured cohort,
renders all panels and publishes under `<results_dir>/figures/`:

```bash
pixi run snakemake \
  -s workflow/eQTL-workflow/Snakefile \
  --configfile workflow/eQTL-workflow_20261106/config/tu-eqtl.yaml \
  --directory workflow/eQTL-workflow_20261106/work --cores 1 figures \
  --allowed-rules figures prepare_figure_tables render_figures publish_figures
```

This invocation reuses completed analysis inputs and limits execution to the
figure rules. If upstream inputs are missing, it stops instead of re-running
alignment or association. Omit `--allowed-rules` only when intentionally
scheduling upstream analysis as part of a full workflow run.

For tables already prepared in `workflow/eQTL-workflow_20261106/work/figures/`:

```bash
pixi run -e r Rscript \
  workflow/eQTL-workflow/scripts/figures/render_all.R \
  workflow/eQTL-workflow_20261106/work/figures \
  workflow/eQTL-workflow_20261106/work/figures/out \
  workflow/eQTL-workflow_20261106/work/tu-eqtl/ref/chrlen.txt \
  workflow/eQTL-workflow_20261106/work/figures/hotspot_windows.tsv

pixi run -e r Rscript \
  workflow/eQTL-workflow/scripts/figures/render_all.R \
  workflow/eQTL-workflow/config/figures/paper_source \
  workflow/eQTL-workflow_20261106/work/figures/paper_reference \
  workflow/eQTL-workflow_20261106/work/tu-eqtl/ref/chrlen.txt \
  workflow/eQTL-workflow/config/figures/paper_hotspots.tsv
```

`make_comparison.py` makes side-by-side PNGs with Pillow, using the system
Python where Pillow is already available. All generated tables and rendering
logs stay under the instance `work/` directory; delivered copies stay under
the instance `results/` directory. No source data is modified. The optional
figure target does not alter the default preprocessing/association targets or
the pending-review configuration.

## Sources and provenance

- Ji et al. 2023, *Nature Communications* 14:4990:
  https://doi.org/10.1038/s41467-023-40778-w (CC BY 4.0; retain attribution).
- Supplementary Data workbook:
  https://static-content.springer-cdn.com/esm/art%3A10.1038%2Fs41467-023-40778-w/MediaObjects/41467_2023_40778_MOESM5_ESM.xlsx
- Source Data workbook:
  https://static-content.springer-cdn.com/esm/art%3A10.1038%2Fs41467-023-40778-w/MediaObjects/41467_2023_40778_MOESM6_ESM.xlsx
- Visualization notebooks: https://github.com/rmclarklab/mite_eQTL,
  commit `ac3cbf6`, MIT. Archive: https://doi.org/10.5281/zenodo.7992545.
- Figshare annotation and marker resources: https://doi.org/10.6084/m9.figshare.21651434.v1
  (assembly identifiers follow the production reference configuration).

`extract_paper_tables.R` extracts the small TSVs stored in
`workflow/eQTL-workflow/config/figures/`. Original workbooks remain external. Chromosome
annotations such as `Chr. 1 (HS1)` in Source Data are normalized to `Chr. 1`
when plotting. Code provenance is also recorded in `../THIRD_PARTY.md`.

## Verification

`tests/test_figures.py` checks that cross-chromosome targets survive the
cis/trans join, circle links contain two coordinates throughout and the PDF
has one page. Its geometry test was run against an isolated copy with the
old vector formula and failed; it passes with the corrected formula. PNGs
are opened for visual inspection, including comparison against Source Data.
