#!/usr/bin/env Rscript
## Fig. 2 of Ji et al. 2023, Nat Commun 14:4990.
##
## 2a  Scatter plot of the position of significant eQTLs (x axis) and the
##     position of the respective target genes (y axis), grouped by chromosome.
## 2b  -log10(adj-p) of the trans eQTLs by genomic position.
## 2c  Number of trans eQTLs per 200 kb window, split by the direction of the
##     effect (up / down), with the trans eQTL hotspots labelled.
##
## usage: Rscript fig2_eqtl_atlas.R --tables <dir> --outdir <dir>
##                            [--hotspots <file>] [--prefix <name>]

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else "."
source(file.path(script_dir, "figure_helpers.R"))

cli <- parse_cli()
tables <- cli$tables
outdir <- cli$outdir
prefix <- cli$prefix
if (!nzchar(prefix)) prefix <- "fig2"
hotspot_file <- cli$hotspots
top_n <- if (is.null(cli$top_hotspots) || !nzchar(cli$top_hotspots)) 9 else as.integer(cli$top_hotspots)

eqtl <- read_table(resolve_table(tables, "eqtl_table.tsv"))
eqtl$eQTL_chromosome <- chrom_label(eqtl$eQTL_chromosome)
eqtl$gene_chromosome <- chrom_label(eqtl$gene_chromosome)
eqtl$eQTL_pos_Mb <- eqtl$eQTL_position / 1e6
eqtl$gene_pos_Mb <- (eqtl$gene_start + eqtl$gene_end) / 2e6
eqtl$eQTL_class <- ifelse(
    eqtl$eQTL_label == "cis",
    ifelse(eqtl$gene_label == "detox", "detox cis", "cis"),
    ifelse(eqtl$gene_label == "detox", "detox trans", "trans")
)
eqtl$eQTL_class <- factor(
    eqtl$eQTL_class,
    levels = c("cis", "trans", "detox cis", "detox trans")
)
class_colors <- c(
    "cis" = FIG_COLORS$cis,
    "trans" = FIG_COLORS$trans,
    "detox cis" = FIG_COLORS$detox_cis,
    "detox trans" = FIG_COLORS$detox_trans
)
class_labels <- c(
    "cis" = "cis (non-detox gene)",
    "trans" = "trans (non-detox gene)",
    "detox cis" = "cis (detox gene)",
    "detox trans" = "trans (detox gene)"
)

## --------------------------------------------------------------------- Fig 2a
## the paper puts the gene chromosome on the right hand side (rows are ordered
## Chr. 3, Chr. 2, Chr. 1 from top to bottom) and the eQTL chromosome on top
eqtl$gene_chromosome <- factor(eqtl$gene_chromosome, levels = c("Chr. 3", "Chr. 2", "Chr. 1"))
eqtl <- eqtl[order(eqtl$gene_label == "detox"), ]
chrom_bounds <- data.frame(
    eQTL_chromosome = factor(rep(c("Chr. 1", "Chr. 2", "Chr. 3"), each = 2),
                             levels = c("Chr. 1", "Chr. 2", "Chr. 3")),
    position = c(0, 32.654540, 0, 29.215314, 0, 23.884949))

fig2a <- ggplot(eqtl, aes(x = eQTL_pos_Mb, y = gene_pos_Mb, colour = eQTL_class)) +
    geom_point(data = eqtl[eqtl$gene_label != "detox", ], size = 0.27, alpha = 0.45, stroke = 0) +
    geom_point(data = eqtl[eqtl$gene_label == "detox", ], size = 0.72, alpha = 0.95, stroke = 0) +
    facet_grid(gene_chromosome ~ eQTL_chromosome, scales = "free") +
    geom_blank(data = chrom_bounds, aes(x = position, y = 0), inherit.aes = FALSE) +
    scale_x_continuous(breaks = seq(0, 35, 5), expand = expansion(mult = 0.015)) +
    scale_colour_manual(values = class_colors, labels = class_labels, name = "eQTL type") +
    labs(
        x = "eQTL position (Mb)",
        y = "Gene position (Mb)",
        tag = "a"
    ) +
    paper_theme() +
    theme(
        legend.position = "bottom",
        panel.spacing = grid::unit(2, "mm")
    ) +
    guides(colour = guide_legend(nrow = 1, override.aes = list(size = 1.8, alpha = 1)))
save_figure(fig2a, file.path(outdir, paste0(prefix, "a_eqtl_scatter.pdf")), width = 7, height = 6.5)

## --------------------------------------------------------------------- Fig 2b
trans <- eqtl[eqtl$eQTL_label == "trans", ]
trans$minus_log10_adjp <- -log10(trans$`adj-p`)

fig2b <- ggplot(trans, aes(x = eQTL_pos_Mb, y = minus_log10_adjp, colour = eQTL_class)) +
    geom_point(data = trans[trans$gene_label != "detox", ], size = 0.38, alpha = 0.4, stroke = 0) +
    geom_point(data = trans[trans$gene_label == "detox", ], size = 0.85, alpha = 0.95, stroke = 0) +
    facet_wrap(~ eQTL_chromosome, nrow = 1, scales = "free_x") +
    geom_blank(data = chrom_bounds, aes(x = position, y = 0), inherit.aes = FALSE) +
    scale_x_continuous(breaks = seq(0, 35, 5), expand = expansion(mult = 0.015)) +
    scale_colour_manual(values = class_colors, labels = class_labels, name = "eQTL type") +
    labs(
        x = "eQTL position (Mb)",
        y = expression(-log[10] * "(adjusted P)"),
        tag = "b"
    ) +
    paper_theme() +
    guides(colour = guide_legend(nrow = 1, override.aes = list(size = 1.8, alpha = 1)))
save_figure(fig2b, file.path(outdir, paste0(prefix, "b_trans_eqtl_significance.pdf")), width = 8, height = 3.6)

## --------------------------------------------------------------------- Fig 2c
win <- read_table(resolve_table(tables, "trans_window_counts.tsv"))
win$Chromosome <- chrom_label(win$Chromosome)
win$mid_Mb <- win$Window_start / 1e6

long <- win %>%
    pivot_longer(
        c("up-regulated_genes", "down-regulated_genes"),
        names_to = "direction", values_to = "count"
    )
long$direction <- factor(
    long$direction,
    levels = c("up-regulated_genes", "down-regulated_genes"),
    labels = c("upregulation", "downregulation")
)

## hotspot annotation -------------------------------------------------------
labels_df <- data.frame()
if (!is.null(hotspot_file) && nzchar(hotspot_file) && file.exists(hotspot_file)) {
    hs <- read_table(hotspot_file)
    hs$Chromosome <- chrom_label(hs$Chromosome)
    rows <- list()
    for (i in seq_len(nrow(hs))) {
        sel <- long[long$Chromosome == hs$Chromosome[i], ]
        sel <- sel[sel$Window_start >= hs$Window_start[i] & sel$Window_end <= hs$Window_end[i], ]
        if (nrow(sel) == 0) next
        up <- sum(sel$count[sel$direction == "upregulation"])
        down <- sum(sel$count[sel$direction == "downregulation"])
        test <- suppressWarnings(chisq.test(c(up, down), p = c(0.5, 0.5)))
        p_adj <- min(test$p.value * nrow(hs), 1)
        direction <- if (up >= down) "up" else "down"
        suffix <- if (p_adj < 0.05) paste0(" (", direction, "*)") else paste0(" (", direction, ")")
        rows[[length(rows) + 1]] <- data.frame(
            Chromosome = hs$Chromosome[i],
            x = (hs$Window_start[i] + hs$Window_end[i]) / 2e6,
            y = max(sel$count[sel$direction == "upregulation"] + sel$count[sel$direction == "downregulation"]),
            total = up + down,
            label = paste0(hs$hotspot[i], suffix)
        )
    }
    if (length(rows) > 0) labels_df <- do.call(rbind, rows)
}

## The current run yields more windows above the threshold, so only the
## strongest ones are annotated to keep the panel readable
if (nrow(labels_df) > 0 && !is.na(top_n) && top_n > 0 && nrow(labels_df) > top_n) {
    labels_df <- labels_df[order(-labels_df$total), ][seq_len(top_n), ]
}

fig2c <- ggplot(long, aes(x = mid_Mb, y = count, fill = direction)) +
    geom_col(width = 0.2) +
    geom_hline(yintercept = 100, linetype = "dashed", colour = "#ABB3B9", linewidth = 0.25) +
    facet_wrap(~ Chromosome, nrow = 1, scales = "free_x") +
    geom_blank(data = transform(chrom_bounds, Chromosome = eQTL_chromosome),
               aes(x = position, y = 0), inherit.aes = FALSE) +
    scale_x_continuous(breaks = seq(0, 35, 5), expand = expansion(mult = 0.015)) +
    scale_fill_manual(values = c("upregulation" = "#344955", "downregulation" = "#B5C4CB")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.23))) +
    labs(
        x = "eQTL position (Mb)",
        y = "Trans eQTLs / 200 kb",
        fill = "trans eQTL effect (RS vs. SS)",
        tag = "c"
    ) +
    paper_theme()
if (nrow(labels_df) > 0) {
    fig2c <- fig2c +
        ggrepel::geom_text_repel(
            data = labels_df, aes(x = x, y = y, label = label),
            colour = "#A14D38", size = 2.5, nudge_y = max(win$total_genes) * 0.08,
            direction = "both", min.segment.length = 0, segment.size = 0.25,
            box.padding = 0.4, seed = 1, max.overlaps = Inf, inherit.aes = FALSE
        )
}
save_figure(fig2c, file.path(outdir, paste0(prefix, "c_trans_eqtl_hotspots.pdf")), width = 9, height = 3.6)

# One aligned plate; common legend above the atlas, effect legend under hotspots.
plate <- gridExtra::arrangeGrob(grobs = align_plot_widths(list(
    fig2a + labs(x = NULL) + theme(legend.position = "top"),
    fig2b + labs(x = NULL) + theme(legend.position = "none"),
    fig2c)), ncol = 1, heights = c(5.8, 2.0, 2.4))
save_figure(plate, file.path(outdir, "figure2_eqtl_atlas.pdf"), width = 7.4, height = 10.2)

message("fig2 done")
