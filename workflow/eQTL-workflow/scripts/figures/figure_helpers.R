## Shared helpers for the figure scripts that reproduce the panels of
## Ji et al. 2023, Nat Commun 14:4990 (doi:10.1038/s41467-023-40778-w).
##
## The plotting scripts are deliberately data-source agnostic: they read the tidy
## tables produced by
##   * workflow/eQTL-workflow/scripts/figures/prep_figure_tables.py   (our re-analysis), and
##   * workflow/eQTL-workflow/scripts/figures/extract_paper_tables.R   (the paper's Source Data),
## and use the same column names in both cases.

suppressMessages({
    library(ggplot2)
    library(dplyr)
    library(tidyr)
})

## Consistent colors for association classes; retain warm cis / cool trans.
FIG_COLORS <- list(
    cis = "#E9AE57",
    trans = "#79BEC9",
    detox_cis = "#B64D2E",
    detox_trans = "#484C83"
)

paper_theme <- function(base_size = 9) {
    theme_classic(base_size = base_size, base_family = "sans") +
        theme(
            panel.grid = element_blank(),
            axis.line = element_line(colour = "#535B62", linewidth = 0.3),
            axis.ticks = element_line(colour = "#737B82", linewidth = 0.25),
            axis.ticks.length = grid::unit(1.2, "mm"),
            axis.text = element_text(colour = "#39424A", size = base_size - 1),
            axis.title = element_text(colour = "#29333B", size = base_size),
            axis.title.x = element_text(margin = margin(t = 6)),
            axis.title.y = element_text(margin = margin(r = 6)),
            strip.background = element_rect(fill = "#F1F3F4", colour = NA),
            strip.text = element_text(colour = "#303B43", size = base_size, margin = margin(4, 3, 4, 3)),
            panel.spacing = grid::unit(2.5, "mm"),
            legend.position = "bottom",
            legend.title = element_blank(),
            legend.text = element_text(size = base_size - 1, colour = "#39424A"),
            legend.key.height = grid::unit(3, "mm"),
            legend.key.width = grid::unit(5, "mm"),
            legend.margin = margin(2, 0, 0, 0),
            plot.title = element_text(size = base_size + 1, face = "bold", colour = "#263540"),
            plot.subtitle = element_text(size = base_size - 1, colour = "#67737C"),
            plot.caption = element_text(size = base_size - 2, colour = "#67737C", hjust = 0),
            plot.tag = element_text(size = base_size + 3, face = "bold", colour = "#202B33"),
            plot.tag.position = "topleft",
            plot.margin = margin(7, 10, 6, 7)
        )
}

read_table <- function(path) {
    if (!file.exists(path)) stop("missing input table: ", path)
    read.delim(path, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
}

## the tables of the paper keep the file names of the published Source Data
## workbooks; the alias map lets the very same plotting code read either the
## tables of our own analysis or the paper's tables
TABLE_ALIASES <- list(
    "recombination_histogram.tsv" = "fig1b_recombination_histogram.tsv",
    "recombination_density.tsv" = "fig1c1_recombination_density.tsv",
    "genotype_ratio.tsv" = "fig1c2_genotype_ratio.tsv",
    "eqtl_table.tsv" = "fig2ab_eqtl_table.tsv",
    "trans_window_counts.tsv" = "fig2c_trans_window_counts.tsv",
    "hs1_log2fc.tsv" = "fig3c_hs1_log2fc.tsv",
    "fig4a_circle.tsv" = "fig4a_hs1_circle.tsv",
    "fig4b_epistasis_boxplot.tsv" = "fig4b_epistasis_boxplot.tsv"
)

## resolve a canonical table name inside a table directory
resolve_table <- function(tables, name) {
    path <- file.path(tables, name)
    if (file.exists(path)) return(path)
    alias <- TABLE_ALIASES[[name]]
    if (!is.null(alias)) {
        alt <- file.path(tables, alias)
        if (file.exists(alt)) return(alt)
    }
    stop("missing input table: ", name)
}

## chromosome naming: our run uses "pseudochromosome_1", the paper uses
## "chromosome_1" or "Chr. 1"; normalise everything to "Chr. 1" ... "Chr. 3"
chrom_label <- function(x) {
    chr <- as.character(x)
    chr <- sub(" *\\(HS[0-9]+\\)$", "", chr)
    chr <- sub("^pseudochromosome_", "chromosome_", chr)
    chr <- sub("^Chr\\.? *", "chromosome_", chr)
    chr <- sub("^chromosome_", "Chr. ", chr)
    chr <- gsub("^Chr\\. ([0-9]+)$", "Chr. \\1", chr)
    factor(chr, levels = c("Chr. 1", "Chr. 2", "Chr. 3"))
}

## numeric chromosome for sorting
chrom_number <- function(x) {
    as.numeric(gsub(".*?([0-9]+)$", "\\1", as.character(x)))
}

save_figure <- function(plot, path, width = 7, height = 5, dpi = 300) {
    dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
    ggsave(path, plot, width = width, height = height, units = "in",
           device = "pdf", useDingbats = FALSE)
    ggsave(sub("\\.pdf$", ".png", path), plot, width = width, height = height,
           units = "in", dpi = dpi)
    saveRDS(plot, sub("\\.pdf$", ".rds", path))
    message("wrote ", path)
}

## command line: --tables <dir> --outdir <dir> [--prefix <name>]
parse_cli <- function() {
    args <- commandArgs(trailingOnly = TRUE)
    out <- list(tables = ".", outdir = ".", prefix = "", hotspots = "", top_hotspots = "", chrlen = "")
    i <- 1
    while (i <= length(args)) {
        key <- args[[i]]
        if (key %in% c("--tables", "--outdir", "--prefix", "--hotspots", "--top-hotspots", "--chrlen")) {
            if (i == length(args)) stop("missing value for ", key)
            out[[gsub("-", "_", sub("^--", "", key))]] <- args[[i + 1]]
            i <- i + 2
        } else {
            i <- i + 1
        }
    }
    out
}

focus_caption <- function(tables) {
    summary_file <- file.path(tables, "figure_summary.json")
    if (!file.exists(summary_file)) return("Paper HS1 · Chr. 1: 12.4–12.6 Mb")
    lines <- readLines(summary_file, warn = FALSE)
    window <- sub('.*"focus_window": "([^"]+)".*', '\\1', grep('"focus_window"', lines, value = TRUE))
    parts <- regmatches(window, regexec("pseudochromosome_([0-9]+):([0-9]+)-([0-9]+)", window))[[1]]
    interval <- if (length(parts) == 4) sprintf("Chr. %s: %.1f–%.1f Mb", parts[2],
                    as.numeric(parts[3]) / 1e6, as.numeric(parts[4]) / 1e6) else window
    mode <- if (any(grepl('"focus_mode": "auto"', lines))) "Run hotspot" else "Paper HS1 locus"
    paste(mode, interval, sep = " · ")
}

gene_display_names <- function(tab) {
    label <- tab$gene
    if ("detox_family_name_" %in% names(tab)) {
        candidate <- as.character(tab$detox_family_name_)
        specific <- !is.na(candidate) & grepl("[0-9]", candidate)
        candidate <- sub(".*\\(([^()]*)\\).*", "\\1", candidate)
        label[specific] <- candidate[specific]
    }
    label
}

align_plot_widths <- function(plots) {
    grobs <- lapply(plots, ggplotGrob)
    left <- lapply(grobs, function(g) {
        first <- min(g$layout$l[grepl("^panel", g$layout$name)])
        sum(g$widths[seq_len(first - 1)])
    })
    right <- lapply(grobs, function(g) {
        last <- max(g$layout$r[grepl("^panel", g$layout$name)])
        sum(g$widths[seq.int(last + 1, length(g$widths))])
    })
    max_left <- do.call(grid::unit.pmax, left)
    max_right <- do.call(grid::unit.pmax, right)
    lapply(seq_along(grobs), function(i) {
        g <- grobs[[i]]
        g$widths[1] <- g$widths[1] + max_left - left[[i]]
        g$widths[length(g$widths)] <- g$widths[length(g$widths)] + max_right - right[[i]]
        g
    })
}
