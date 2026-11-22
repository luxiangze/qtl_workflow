#!/usr/bin/env Rscript
## Fig. 3c of Ji et al. 2023, Nat Commun 14:4990.
##
## For the genes with trans eQTLs overlapping the HS1 window (genotype bins are
## drawn in alternating grey and white, bin midpoints in kb are indicated at the
## bottom) the log2 fold change attributable to the genotype at the trans eQTL
## locus is shown on the y axis. Genes within a bin are jittered, detoxification
## genes are drawn as filled circles.
##
## usage: Rscript fig3c_hs1_log2fc.R --tables <dir> --outdir <dir> [--prefix <name>]

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else "."
source(file.path(script_dir, "figure_helpers.R"))

cli <- parse_cli()
tables <- cli$tables
outdir <- cli$outdir
prefix <- cli$prefix
if (!nzchar(prefix)) prefix <- "fig3c"

tab <- read_table(resolve_table(tables, "hs1_log2fc.tsv"))

## bin midpoint from the "chromosome:start-end" bin label
mid_from_bin <- function(x) {
    parts <- regmatches(x, regexec(":([0-9]+)-([0-9]+)$", x))
    vapply(parts, function(p) {
        if (length(p) == 0) return(NA_real_)
        (as.numeric(p[2]) + as.numeric(p[3])) / 2
    }, numeric(1))
}
tab$bin_midpoint <- if (!is.null(tab$bin_midpoint) && !all(is.na(tab$bin_midpoint))) {
    tab$bin_midpoint
} else {
    mid_from_bin(tab$eQTL_genotype_bin_)
}
tab$bin_kb <- tab$bin_midpoint / 1000
tab$gene_label <- factor(tab$gene_label, levels = c("non-detox", "detox"))
bin_order <- unique(tab$eQTL_genotype_bin_[order(tab$bin_midpoint)])
tab$bin <- factor(tab$eQTL_genotype_bin_, levels = bin_order)

## alternating grey / white bands, one per genotype bin
bin_levels <- levels(tab$bin)
bin_bands <- do.call(rbind, lapply(seq_along(bin_levels), function(i) {
    rows <- tab[tab$bin == bin_levels[i], ]
    data.frame(
        bin = bin_levels[i],
        xmin = as.numeric(sub(".*:([0-9]+)-[0-9]+$", "\\1", bin_levels[i])) / 1000,
        xmax = as.numeric(sub(".*-([0-9]+)$", "\\1", bin_levels[i])) / 1000,
        band = ifelse(i %% 2 == 1, "grey90", "white")
    )
}))
# Jitter stays inside the actual bin, including narrow bins.
set.seed(1)
band_index <- match(tab$eQTL_genotype_bin_, bin_bands$bin)
jitter_width <- pmin(8, (bin_bands$xmax - bin_bands$xmin)[band_index] * 0.35)
tab$x_jitter <- tab$bin_kb + runif(nrow(tab), -1, 1) * jitter_width
tab$display_label <- gene_display_names(tab)

## label the detoxification genes with the strongest fold changes
label_genes <- tab[tab$gene_label == "detox", ]
label_genes <- label_genes[order(-abs(label_genes$log2FC_RS_vs._SS_)), ]
labelled <- head(unique(label_genes$gene), 5)

fig3c <- ggplot() +
    geom_rect(
        data = bin_bands[bin_bands$band == "grey90", ],
        aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
        fill = "#F2F4F5", inherit.aes = FALSE
    ) +
    geom_rect(
        data = bin_bands[bin_bands$band == "white", ],
        aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
        fill = "white", inherit.aes = FALSE
    ) +
    geom_point(
        data = tab[tab$gene_label == "non-detox", ],
        aes(x = x_jitter, y = log2FC_RS_vs._SS_),
        shape = 16, size = 0.65, colour = "#83969F", alpha = 0.45
    ) +
    geom_hline(yintercept = 0, colour = "#BAC2C6", linewidth = 0.3, linetype = "dashed") +
    geom_point(
        data = tab[tab$gene_label == "detox", ],
        aes(x = x_jitter, y = log2FC_RS_vs._SS_),
        shape = 21, size = 2.1, colour = "white", fill = "#484C83", stroke = 0.35
    ) +
    ggrepel::geom_text_repel(
        data = tab[tab$gene %in% labelled, ],
        aes(x = x_jitter, y = log2FC_RS_vs._SS_, label = display_label),
        size = 2.6, max.overlaps = Inf, box.padding = 0.8, point.padding = 0.4,
        colour = "#34395E", segment.color = "#87949C", segment.size = 0.25,
        min.segment.length = 0, seed = 1
    ) +
    labs(
        x = "Genotype bin midpoint (kb, chromosome 1)",
        y = expression(log[2] * "FC (focus trans eQTL, RS vs. SS)"),
        tag = "c",
        subtitle = focus_caption(tables)
    ) +
    paper_theme() +
    theme(legend.position = "none")
save_figure(fig3c, file.path(outdir, paste0(prefix, "_hs1_log2fc.pdf")), width = 6, height = 4.5)

message("fig3c done")
