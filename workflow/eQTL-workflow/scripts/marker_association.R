#!/usr/bin/env Rscript
# Vendored/adapted from eQTL-10cc872 and the local 06.eQTL/shell/marker_association.R
suppressMessages(library("argparse"))
suppressMessages(library("reshape2"))
suppressMessages(library("qtl"))

parse_arg <- function() {
    parser <- ArgumentParser(description = "R/qtl recombination fractions and linkage groups")
    parser$add_argument("-genotype", "--genotype", help = "unused; kept for compatibility")
    parser$add_argument("-csv", "--csv", required = TRUE, help = "R/qtl CSV with chrom row")
    parser$add_argument("-asso", "--asso", required = TRUE)
    parser$add_argument("-lg", "--lg", required = TRUE)
    parser$add_argument("-max_rf", "--max_rf", type = "double", default = 0.4)
    parser$add_argument("-min_lod", "--min_lod", type = "double", default = 3)
    parser$parse_args()
}

args <- parse_arg()
mapthis <- read.cross(
    "csv",
    file = args$csv,
    genotypes = c("AA", "AB"),
    alleles = c("A", "B"),
    estimate.map = FALSE,
    crosstype = "bc"
)
rf <- est.rf(mapthis)
rf.rf <- pull.rf(rf, what = "rf")
rf.lod <- pull.rf(rf, what = "lod")

prf <- as.data.frame(rf.rf)
plod <- as.data.frame(rf.lod)
prf["marker1"] <- rownames(prf)
plod["marker1"] <- rownames(plod)
rf.melt <- melt(prf, id = c("marker1"), na.rm = TRUE)
colnames(rf.melt) <- c("marker1", "marker2", "rf")
lod.melt <- melt(plod, id = c("marker1"), na.rm = TRUE)
colnames(lod.melt) <- c("marker1", "marker2", "LOD")
marker_asso <- merge(rf.melt, lod.melt, by = c("marker1", "marker2"))
write.table(marker_asso, file = args$asso, sep = "\t", quote = FALSE, row.names = FALSE)

lg <- formLinkageGroups(rf, max.rf = args$max_rf, min.lod = args$min_lod)
write.table(lg, file = args$lg, sep = "\t", quote = FALSE)
