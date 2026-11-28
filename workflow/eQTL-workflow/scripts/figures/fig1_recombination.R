#!/usr/bin/env Rscript
## Fig. 1b and 1c of Ji et al. 2023, Nat Commun 14:4990.
##
## 1b  Histogram of the recombination events for each of the three chromosomes
##     as assessed with the F3 families using RNA-seq based genotypes.
## 1c  Distribution of recombination events (200 kb window, 100 kb step; orange
##     area, left axes) and the proportion of RS genotypes every 50 kb (black
##     line, right axes).
##
## usage: Rscript fig1_recombination.R --tables <dir> --outdir <dir> [--prefix <name>]

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else "."
source(file.path(script_dir, "figure_helpers.R"))

cli <- parse_cli()
tables <- cli$tables
outdir <- cli$outdir
prefix <- cli$prefix
if (!nzchar(prefix)) prefix <- "fig1"

## --------------------------------------------------------------------- Fig 1b
hist_tab <- read_table(resolve_table(tables, "recombination_histogram.tsv"))
hist_tab$Chromosome <- chrom_label(hist_tab$Chromosome)
hist_tab$Chromosome <- as.character(hist_tab$Chromosome)

x_breaks <- if (nrow(hist_tab) > 0) seq(0, max(hist_tab$Recombination_events, na.rm = TRUE), by = 2) else 0

fig1b <- ggplot(hist_tab, aes(x = Recombination_events, y = Number_of_F3_families, fill = Chromosome)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.6, colour = "black", linewidth = 0.3) +
    scale_fill_manual(
        values = c("Chr. 1" = "white", "Chr. 2" = "grey70", "Chr. 3" = "black"),
        labels = c("Chr. 1", "Chr. 2", "Chr. 3")
    ) +
    scale_x_continuous(breaks = x_breaks) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(
        x = "Recombination events",
        y = "F3 families",
        tag = "b"
    ) +
    paper_theme() +
    theme(legend.position = "top", legend.title = element_blank())
save_figure(fig1b, file.path(outdir, paste0(prefix, "b_recombination_histogram.pdf")), width = 5, height = 4)

## --------------------------------------------------------------------- Fig 1c
dens <- read_table(resolve_table(tables, "recombination_density.tsv"))
ratio <- read_table(resolve_table(tables, "genotype_ratio.tsv"))
dens$chromosome <- as.character(chrom_label(dens$Chromosome))
ratio$chromosome <- as.character(chrom_label(ratio$chromosome))

dens$mid_Mb <- (dens$Win_start + dens$Win_end) / 2e6
ratio$mid_Mb <- ratio$position / 1e6
ratio$RS_proportion <- ratio$heterozygous_RS_ / (ratio$homozygous_SS_ + ratio$heterozygous_RS_)

## the recombination density is drawn on the same axis as the RS proportion; the
## factor keeps the areas inside the [0, 1] range of the right hand axis and
## turns the left hand axis back into real event counts.
max_events <- max(dens$Recombination_events, na.rm = TRUE)
k <- if (is.finite(max_events) && max_events > 0) 0.95 / max_events else 1
dens$y_scaled <- dens$Recombination_events * k

fig1c <- ggplot() +
    geom_area(
        data = dens,
        aes(x = mid_Mb, y = y_scaled, group = chromosome),
        fill = "#e5855d", alpha = 0.5
    ) +
    geom_line(
        data = dens,
        aes(x = mid_Mb, y = y_scaled, group = chromosome),
        colour = "#dd6e4c", linewidth = 0.3
    ) +
    geom_line(
        data = ratio,
        aes(x = mid_Mb, y = RS_proportion, group = chromosome),
        colour = "#452a3d", linewidth = 0.4
    ) +
    facet_wrap(~ chromosome, ncol = 1, strip.position = "left") +
    scale_y_continuous(
        position = "right",
        name = "Proportion of RS genotypes",
        limits = c(0, 1),
        sec.axis = sec_axis(~ . / k, name = "Recombination events in 200 kb windows")
    ) +
    labs(
        x = "Chromosome position (Mb)",
        tag = "c"
    ) +
    paper_theme() +
    theme(
        legend.position = "none",
        strip.background = element_rect(fill = "#F1F3F4", colour = NA),
        strip.text = element_text(face = "bold")
    )
save_figure(fig1c, file.path(outdir, paste0(prefix, "c_recombination_genotype_ratio.pdf")), width = 8, height = 6)
plate <- gridExtra::arrangeGrob(fig1b, fig1c, nrow = 1, widths = c(0.9, 1.8))
save_figure(plate, file.path(outdir, "figure1_recombination.pdf"), width = 10.5, height = 4.5)

message("fig1 done")
