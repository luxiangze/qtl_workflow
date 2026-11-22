#!/usr/bin/env Rscript
## Fig. 4a of Ji et al. 2023, Nat Commun 14:4990.
##
## Circle plot of the genes that are trans regulated by the HS1 hotspot and
## that carry a cis eQTL at the same time. Curved links connect HS1 with the
## genomic position of every gene; the colour of a link gives the direction of
## the trans effect (black: upregulation by the RS genotype, red:
## downregulation), the position of a gene relative to the chromosome ring
## gives the direction of the cis effect (outer circle: upregulation, inner
## circle: downregulation) and filled symbols mark detoxification genes.
##
## The plot is drawn with base R graphics (the upstream original used the
## ggbio package, which is not available in the conda-forge environment).
##
## usage: Rscript fig4a_circle.R --tables <dir> --chrlen <file> --outdir <dir>
##                              [--prefix <name>]

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else "."
source(file.path(script_dir, "figure_helpers.R"))

cli <- parse_cli()
tables <- cli$tables
outdir <- cli$outdir
prefix <- cli$prefix
if (!nzchar(prefix)) prefix <- "fig4a"
chrlen_file <- cli$chrlen
if (!nzchar(chrlen_file)) stop("--chrlen is required")

tab <- read_table(resolve_table(tables, "fig4a_circle.tsv"))

## ----------------------------------------------------------------- geometry
normalise_chr <- function(x) {
    chr <- as.character(x)
    chr <- sub("^pseudochromosome_", "chromosome_", chr)
    chr <- sub("^Chr\\.? *", "chromosome_", chr)
    sub("^chromosome_", "Chr. ", chr)
}
parse_bin <- function(x) {
    m <- regmatches(x, regexec("^(.+):([0-9]+)-([0-9]+)$", x))
    vapply(m, function(p) {
        if (length(p) == 0) return(c(NA_character_, NA_real_, NA_real_))
        c(p[2], as.numeric(p[3]), as.numeric(p[4]))
    }, character(3))
}

bin_info <- parse_bin(tab$eQTL)
tab$hs_chromosome <- normalise_chr(bin_info[1, ])
tab$hs_mid <- (as.numeric(bin_info[2, ]) + as.numeric(bin_info[3, ])) / 2
tab$gene_chromosome <- normalise_chr(tab$gene_chromosome)
tab$gene_mid <- (tab$gene_start + tab$gene_end) / 2

chrlen <- read_table(chrlen_file)
chrlen$Chromosome <- normalise_chr(chrlen$chromosome)
chroms <- c("Chr. 1", "Chr. 2", "Chr. 3")
lengths <- setNames(
    as.numeric(chrlen$length[match(chroms, chrlen$Chromosome)]),
    chroms
)
if (any(is.na(lengths))) stop("chromosome lengths missing in ", chrlen_file)
total <- sum(lengths)
cum_start <- setNames(c(0, cumsum(lengths)[-length(lengths)]), chroms)

angle_of <- function(chrom, pos) {
    gap <- 5
    90 - (360 - 3 * gap) * (cum_start[[chrom]] + pos) / total -
        (match(chrom, chroms) - 1) * gap
}
xy_of <- function(chrom, pos, radius) {
    ang <- angle_of(chrom, pos) * pi / 180
    c(radius * cos(ang), radius * sin(ang))
}
ring_radius <- setNames(rep(0.92, 3), chroms)

## ----------------------------------------------------------------- drawing
pdf_path <- file.path(outdir, paste0(prefix, "_circle_links.pdf"))
dir.create(dirname(pdf_path), showWarnings = FALSE, recursive = TRUE)
png_path <- sub("\\.pdf$", ".png", pdf_path)

draw_circle <- function(device_file, device_fun, embedded = FALSE, ...) {
    device_fun(device_file, ...)
    par(mar = c(0, 0, 0, 0), xpd = NA, bg = "white", family = "sans")
    plot.new()
    plot.window(xlim = c(-1.22, 1.22), ylim = c(-1.23, 1.18), asp = 1)

    ## chromosome rings and their scales
    for (chrom in chroms) {
        r <- ring_radius[[chrom]]
        pos <- seq(0, lengths[[chrom]], length.out = 400)
        outer <- t(vapply(pos, function(p) xy_of(chrom, p, r + 0.012), numeric(2)))
        inner <- t(vapply(rev(pos), function(p) xy_of(chrom, p, r - 0.012), numeric(2)))
        polygon(rbind(outer, inner), col = "#E5E9EC", border = "#A6B0B7", lwd = 0.45)
        ## ticks every 5 Mb, labels every 10 Mb
        for (p in seq(0, lengths[[chrom]], by = 1e6)) {
            a <- angle_of(chrom, p) * pi / 180
            lines(
                c(r + 0.014, r + if (p %% 5e6 == 0) 0.04 else 0.025) * cos(a),
                c(r + 0.014, r + if (p %% 5e6 == 0) 0.04 else 0.025) * sin(a),
                col = "#7E8C95", lwd = 0.4
            )
        }
        for (p in seq(0, lengths[[chrom]], by = 10e6)) {
            a <- angle_of(chrom, p) * pi / 180
            text(
                (r + 0.07) * cos(a), (r + 0.07) * sin(a),
                labels = sprintf("%.0f", p / 1e6), cex = 0.55, col = "#687780"
            )
        }
        mid_ang <- angle_of(chrom, lengths[[chrom]] / 2) * pi / 180
        text(
            (if (sin(mid_ang) < -0.85) 1.035 else 1.1) * cos(mid_ang),
            (if (sin(mid_ang) < -0.85) 1.035 else 1.1) * sin(mid_ang), labels = chrom,
            cex = 0.78, font = 2, col = "#384A56"
        )
    }

    ## HS1 anchor
    hs <- tab[1, ]
    anchor <- xy_of(hs$hs_chromosome, hs$hs_mid, ring_radius[[hs$hs_chromosome]])

    ## links and gene symbols
    for (i in seq_len(nrow(tab))) {
        gene_pos <- xy_of(
            tab$gene_chromosome[i], tab$gene_mid[i],
            ring_radius[[tab$gene_chromosome[i]]]
        )
        offset <- if (grepl("\\+$", tab$Cis_effect[i])) 0.028 else -0.028
        gene_pos <- gene_pos + offset * c(
            cos(angle_of(tab$gene_chromosome[i], tab$gene_mid[i]) * pi / 180),
            sin(angle_of(tab$gene_chromosome[i], tab$gene_mid[i]) * pi / 180)
        )
        ## quadratic Bezier link, control point pulled towards the centre
        row_anchor <- xy_of(tab$hs_chromosome[i], tab$hs_mid[i],
                            ring_radius[[tab$hs_chromosome[i]]])
        control <- (row_anchor + gene_pos) / 2 * 0.38
        t <- seq(0, 1, length.out = 60)
        curve <- outer((1 - t)^2, row_anchor) +
            outer(2 * (1 - t) * t, control) + outer(t^2, gene_pos)
        stopifnot(identical(dim(curve), c(60L, 2L)),
                  max(abs(curve[1, ] - row_anchor)) < 1e-10,
                  max(abs(curve[60, ] - gene_pos)) < 1e-10)
        filled <- identical(tab$gene_label[i], "detox")
        link_col <- if (grepl("\\+$", tab$Trans_effect[i])) "#526873" else "#B86A55"
        link_col <- adjustcolor(link_col, alpha.f = if (filled) 0.95 else 0.43)
        lines(curve, col = link_col, lwd = 0.4)

        filled <- identical(tab$gene_label[i], "detox")
        ## symbols() defaults to add=FALSE; points() preserves the current page.
        points(
            gene_pos[1], gene_pos[2],
            pch = 21, cex = if (filled) 0.72 else 0.46, lwd = 0.45,
            bg = if (filled) "#484C83" else "white",
            col = if (filled) "#484C83" else "#84959F"
        )
    }

    ## HS1 label with an arrow
    a_anchor <- angle_of(hs$hs_chromosome, hs$hs_mid) * pi / 180
    text(
        anchor[1] + 0.17 * cos(a_anchor), anchor[2] + 0.17 * sin(a_anchor),
        if (file.exists(file.path(tables, "figure_summary.json"))) "Hotspot" else "HS1",
        col = "#3B6A8B", cex = 0.72, font = 2, adj = c(0.5, 0.5)
    )
    arrows(
        anchor[1] + 0.12 * cos(a_anchor), anchor[2] + 0.12 * sin(a_anchor),
        anchor[1] + 0.02 * cos(a_anchor), anchor[2] + 0.02 * sin(a_anchor),
        col = "#3B6A8B", length = 0.06, lwd = 0.7
    )

    ## labels of the strongest detoxification genes
    lfc_col <- intersect(c("log2FC_RS_vs._SS_", "log2FC"), names(tab))
    if (length(lfc_col) == 0) {
        hs_tab <- resolve_table(tables, "hs1_log2fc.tsv")
        if (file.exists(hs_tab)) {
            extra <- read_table(hs_tab)
            extra$gene <- as.character(extra$gene)
            tab$gene <- as.character(tab$gene)
            tab <- merge(tab, extra[, c("gene", "log2FC_RS_vs._SS_")], by = "gene", all.x = TRUE)
            lfc_col <- "log2FC_RS_vs._SS_"
        }
    }
    lab <- tab[tab$gene_label == "detox", ]
    if (nrow(lab) > 0 && length(lfc_col) > 0) {
        lab$abs_lfc <- abs(lab[[lfc_col[1]]])
        lab <- lab[order(-lab$abs_lfc), ]
        lab <- lab[!duplicated(lab$gene), ][seq_len(min(5, nrow(lab))), ]
        lab$label <- gene_display_names(lab)
        lab$angle <- vapply(seq_len(nrow(lab)), function(i)
            angle_of(lab$gene_chromosome[i], lab$gene_mid[i]) * pi / 180, numeric(1))
        lab$x <- 0.92 * cos(lab$angle)
        lab$y <- 0.92 * sin(lab$angle)
        for (side in c(-1, 1)) {
            ids <- which(ifelse(lab$x < 0, -1, 1) == side)
            ids <- ids[order(lab$y[ids])]
            ys <- lab$y[ids]
            if (length(ys) > 1) for (k in 2:length(ys)) ys[k] <- max(ys[k], ys[k - 1] + 0.09)
            for (k in seq_along(ids)) {
                i <- ids[k]
                tx <- side * 1.01
                segments(lab$x[i], lab$y[i], tx, ys[k], col = "#9DAAB2", lwd = 0.45)
                text(tx, ys[k], lab$label[i], adj = c(if (side > 0) 0 else 1, 0.5),
                     cex = 0.57, col = "#34395E", font = if (lab$gene[i] == "tetur03g00830") 2 else 1)
            }
        }
    }

    text(-1.17, 1.13, "a", cex = 1.1, font = 2, adj = 0, col = "#202B33")

    ## Compact legend in two rows, keeping all labels inside the canvas.
    segments(-0.95, -1.08, -0.87, -1.08, col = "#526873", lwd = 1)
    text(-0.84, -1.08, "trans +", adj = 0, cex = 0.6, col = "#43545E")
    segments(-0.39, -1.08, -0.31, -1.08, col = "#B86A55", lwd = 1)
    text(-0.28, -1.08, "trans −", adj = 0, cex = 0.6, col = "#43545E")
    points(0.19, -1.08, pch = 21, bg = "#484C83", col = "#484C83", cex = 0.7)
    text(0.25, -1.08, "detox", adj = 0, cex = 0.6, col = "#43545E")
    points(0.67, -1.08, pch = 21, bg = "white", col = "#84959F", cex = 0.6)
    text(0.73, -1.08, "other", adj = 0, cex = 0.6, col = "#43545E")
    text(0, -1.17, "cis + outside ring    ·    cis − inside ring", cex = 0.6, col = "#677780")
    if (!embedded) dev.off()
}
draw_circle(pdf_path, function(f, ...) grDevices::pdf(f, width = 6.2, height = 6.2, useDingbats = FALSE, ...))
draw_circle(png_path, function(f, ...) grDevices::png(f, width = 6.2, height = 6.2, units = "in", res = 300, ...))

# Place native base-R vector drawing and ggplot on one device.
box_rds <- file.path(outdir, "fig4b_epistasis_boxplot.rds")
if (file.exists(box_rds)) {
    draw_plate <- function(path, png = FALSE) {
        if (png) grDevices::png(path, width = 10, height = 6, units = "in", res = 300)
        else grDevices::pdf(path, width = 10, height = 6, useDingbats = FALSE)
        par(fig = c(0, 0.61, 0, 1), new = FALSE)
        draw_circle(NULL, function(...) NULL, embedded = TRUE)
        grid::pushViewport(grid::viewport(x = 0.80, y = 0.51, width = 0.39, height = 0.93))
        grid::grid.draw(ggplotGrob(readRDS(box_rds)))
        grid::popViewport()
        dev.off()
    }
    draw_plate(file.path(outdir, "figure4_hotspot_expression.pdf"))
    draw_plate(file.path(outdir, "figure4_hotspot_expression.png"), png = TRUE)
}
message("wrote ", pdf_path)
message("fig4a done")
