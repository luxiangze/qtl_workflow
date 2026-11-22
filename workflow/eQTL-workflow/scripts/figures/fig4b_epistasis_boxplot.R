#!/usr/bin/env Rscript
## Fig. 4b of Ji et al. 2023, Nat Commun 14:4990.
##
## Boxplot of the DESeq2 normalised expression of a gene (CYP392A12 in the
## paper) across the F3 families, conditioned on the four possible genotypes at
## the trans hotspot (HS1) and at the cis eQTL of the gene. All data points are
## shown, sample sizes are given on top.
##
## usage: Rscript fig4b_epistasis_boxplot.R --tables <dir> --outdir <dir>
##                                 [--gene <name>] [--prefix <name>]

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else "."
source(file.path(script_dir, "figure_helpers.R"))

cli <- parse_cli()
tables <- cli$tables
outdir <- cli$outdir
prefix <- cli$prefix
if (!nzchar(prefix)) prefix <- "fig4b"

tab <- read_table(resolve_table(tables, "fig4b_epistasis_boxplot.tsv"))
cis_col <- grep("_(cis|local)_$", names(tab), value = TRUE)[1]
trans_col <- grep("_trans_$", names(tab), value = TRUE)[1]
if (is.na(cis_col) || is.na(trans_col)) stop("cis / trans genotype columns not found")
gene_name <- sub("_(cis|local)_$", "", cis_col)
local_label <- if (grepl("_local_$", cis_col)) "local bin" else "cis"
hotspot_name <- sub("_trans_$", "", trans_col)

tab$cis <- factor(tab[[cis_col]], levels = c("SS", "RS"))
tab$trans <- factor(tab[[trans_col]], levels = c("SS", "RS"))
tab$combination <- factor(
    paste(tab$cis, tab$trans, sep = " / "),
    levels = c("SS / SS", "SS / RS", "RS / SS", "RS / RS")
)
counts <- as.data.frame(table(tab$combination))
names(counts) <- c("combination", "n")
counts$ypos <- max(tab$normalized_expression, na.rm = TRUE) * 1.08

fig4b <- ggplot(tab, aes(x = combination, y = normalized_expression)) +
    geom_boxplot(
        outlier.shape = NA, width = 0.5, fill = "#EACBA8",
        colour = "#9B6735", linewidth = 0.45
    ) +
    geom_point(position = position_jitter(width = 0.18, height = 0, seed = 1),
               size = 0.65, colour = "#4C5960", alpha = 0.4) +
    geom_text(
        data = counts, aes(x = combination, y = ypos, label = paste0("n = ", n)),
        inherit.aes = FALSE, size = 2.6
    ) +
    scale_x_discrete(labels = c("SS\nSS", "SS\nRS", "RS\nSS", "RS\nRS")) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.16))) +
    labs(
        x = paste0("Top row: ", local_label, " genotype   ·   Bottom row: hotspot genotype"),
        y = "Normalized expression",
        title = gene_name, tag = "b",
        subtitle = focus_caption(tables),
        caption = if (local_label == "local bin")
            "Local bin overlaps gene; no significant cis eQTL detected.\nDescriptive groups; no interaction test performed."
        else "Genotype-stratified expression; no interaction test performed"
    ) +
    paper_theme() +
    theme(plot.title = element_text(face = "italic", size = 11),
          axis.title.x = element_text(size = 7), plot.caption = element_text(size = 6.5))
save_figure(fig4b, file.path(outdir, paste0(prefix, "_epistasis_boxplot.pdf")), width = 4.5, height = 4.5)

message("fig4b done")
