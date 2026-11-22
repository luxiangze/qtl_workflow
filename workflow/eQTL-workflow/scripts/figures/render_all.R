#!/usr/bin/env Rscript
## Render every supported panel in a fresh R process using one table directory.
args <- commandArgs(TRUE)
if (length(args) != 4) stop("usage: render_all.R TABLES OUTDIR CHRLEN HOTSPOTS")
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
scripts <- dirname(normalizePath(sub("^--file=", "", file_arg[1])))
dir.create(args[2], recursive = TRUE, showWarnings = FALSE)
for (script in c("fig1_recombination.R", "fig2_eqtl_atlas.R", "fig3c_hs1_log2fc.R",
                 "fig4b_epistasis_boxplot.R", "fig4a_circle.R")) {
    status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(c(
        file.path(scripts, script), "--tables", args[1], "--outdir", args[2],
        "--chrlen", args[3], "--hotspots", args[4])))
    if (status != 0) stop(script, " failed (exit ", status, ")")
}
