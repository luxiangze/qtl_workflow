#!/usr/bin/env Rscript
# Extract the tables behind the figures of
#   Ji et al. 2023, Nat Commun 14:4990
#   "A nuclear receptor HR96-related gene underlies large trans-driven differences
#    in detoxification gene expression in a generalist herbivore"
#   doi:10.1038/s41467-023-40778-w
#
# Inputs (download once, see workflow/eQTL-workflow/scripts/figures/README.md):
#   * supplementary data workbook  (41467_2023_40778_MOESM5_ESM.xlsx)
#   * source data workbook        (41467_2023_40778_MOESM6_ESM.xlsx)
#
# Outputs (workflow/eQTL-workflow/config/figures/):
#   detox_genes.tsv        paper's 723 detoxification genes (Supplementary Data 5)
#   paper_bins.tsv         paper's 1889 genotype bins (Supplementary Data 2)
#   paper_eqtl.tsv         paper's eQTL table (Supplementary Data 3)
#   paper_hotspot_genes.tsv paper's hotspot gene table (Supplementary Data 6)
#   paper_source/*.tsv     per-panel source data (Fig 1b, 1c1, 1c2, 2ab, 2c, 3c, 4a, 4b)
#
# The extracted tables are stored in the repository so that the reference figures
# can be regenerated offline; the workbooks themselves are not redistributed.
suppressMessages(library(readxl))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
    stop("usage: extract_paper_tables.R <supp_data.xlsx> <source_data.xlsx> <outdir>")
}
supp_file <- args[[1]]
source_file <- args[[2]]
outdir <- args[[3]]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "paper_source"), showWarnings = FALSE, recursive = TRUE)

clean_names <- function(df) {
    names(df) <- gsub("[^A-Za-z0-9._-]+", "_", names(df))
    df
}

write_tsv <- function(df, path) {
    df <- as.data.frame(df)
    for (col in names(df)) {
        if (is.list(df[[col]])) df[[col]] <- vapply(df[[col]], function(x) paste(x, collapse = ";"), "")
    }
    write.table(clean_names(df), file = path, sep = "\t", quote = FALSE, row.names = FALSE)
    message("wrote ", path, " (", nrow(df), " x ", ncol(df), ")")
}

## ---------------------------------------------------------------- supplementary
detox <- as.data.frame(read_excel(supp_file, sheet = "Supplementary Data 5"))
write_tsv(detox, file.path(outdir, "detox_genes.tsv"))

bins <- as.data.frame(read_excel(supp_file, sheet = "Supplementary Data 2"))
write_tsv(bins, file.path(outdir, "paper_bins.tsv"))

eqtl <- as.data.frame(read_excel(supp_file, sheet = "Supplementary Data 3"))
write_tsv(eqtl, file.path(outdir, "paper_eqtl.tsv"))

hotspots <- as.data.frame(read_excel(supp_file, sheet = "Supplementary Data 6"))
write_tsv(hotspots, file.path(outdir, "paper_hotspot_genes.tsv"))

## hotspot coordinates are encoded in the "HS" label, e.g.
## "HS1 (Chr. 1, 12.4 - 12.6 Mb, n=182, detox=56)"; parse them into a table
## with the same schema as the hotspot table of our own analysis.
hs_rows <- list()
for (label in unique(as.character(hotspots$HS))) {
    if (is.na(label) || !grepl("^HS", label)) next
    m <- regmatches(
        label,
        regexec("^(HS[0-9]+) \\(Chr\\. ([0-9]+), *([0-9.]+) *- *([0-9.]+) Mb, n=([0-9]+), detox=([0-9]+)\\)", label)
    )[[1]]
    if (length(m) == 0) next
    hs_rows[[length(hs_rows) + 1]] <- data.frame(
        hotspot = m[2],
        Chromosome = paste("Chr.", m[3]),
        Window_start = as.numeric(m[4]) * 1e6,
        Window_end = as.numeric(m[5]) * 1e6,
        n_genes = as.integer(m[6]),
        detox = as.integer(m[7])
    )
}
hs_table <- do.call(rbind, hs_rows)
if (!is.null(hs_table)) {
    hs_table <- hs_table[order(hs_table$hotspot), ]
    write_tsv(hs_table, file.path(outdir, "paper_hotspots.tsv"))
}

## ---------------------------------------------------------------- source data
source_sheets <- c(
    "Fig. 1b" = "fig1b_recombination_histogram",
    "Fig. 1c1" = "fig1c1_recombination_density",
    "Fig. 1c2" = "fig1c2_genotype_ratio",
    "Fig. 2ab" = "fig2ab_eqtl_table",
    "Fig. 2c" = "fig2c_trans_window_counts",
    "Fig. 3c" = "fig3c_hs1_log2fc",
    "Fig. 4a" = "fig4a_hs1_circle",
    "Fig. 4b" = "fig4b_epistasis_boxplot"
)
for (sheet in names(source_sheets)) {
    if (!sheet %in% excel_sheets(source_file)) {
        warning("missing sheet: ", sheet)
        next
    }
    df <- as.data.frame(read_excel(source_file, sheet = sheet))
    write_tsv(df, file.path(outdir, "paper_source", paste0(source_sheets[[sheet]], ".tsv")))
}
message("done")
