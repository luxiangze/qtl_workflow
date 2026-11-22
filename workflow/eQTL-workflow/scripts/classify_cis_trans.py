#!/usr/bin/env python
"""Classify parsed eQTLs as cis/trans using gene coordinates and 800 kb cutoff."""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def load_gene_pos(gtf: str) -> pd.DataFrame:
    rows = []
    with open(gtf) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            chrom, _src, feature, start, end, _score, _strand, _frame, attrs = line.rstrip("\n").split("\t")
            if feature != "gene":
                continue
            gene_id = None
            for part in attrs.split(";"):
                part = part.strip()
                if part.startswith("gene_id"):
                    gene_id = part.split(" ", 1)[1].strip().strip("\"'")
                    break
                if part.startswith("ID="):
                    gene_id = part.split("=", 1)[1]
            if gene_id:
                rows.append(
                    {
                        "gene": gene_id,
                        "CHR_gene": chrom,
                        "start_gene": int(start),
                        "end_gene": int(end),
                    }
                )
    return pd.DataFrame(rows).drop_duplicates("gene")


def marker_chrom(marker: str) -> str:
    # pseudochromosome_1_12 -> pseudochromosome_1
    parts = str(marker).split("_")
    if parts[-1].isdigit():
        return "_".join(parts[:-1])
    return str(marker)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--parsed", required=True)
    parser.add_argument("--bin-info", required=True)
    parser.add_argument("--gtf", required=True)
    parser.add_argument("--cis-distance", type=int, default=800000)
    parser.add_argument("-o", "--output", required=True)
    args = parser.parse_args()

    parsed = pd.read_table(args.parsed, sep="\t", header=0)
    info = pd.read_table(args.bin_info, sep="\t", header=0)
    info = info.rename(columns={"marker": "SNP", "position": "pos_qtl"})
    genes = load_gene_pos(args.gtf)

    merged = parsed.merge(info, on="SNP", how="left")
    # gene names in MatrixEQTL may be gene:tetur... or GTF gene_id
    merged["gene_key"] = merged["gene"].str.replace(r"^gene:", "", regex=True)
    genes["gene_key"] = genes["gene"].str.replace(r"^gene:", "", regex=True)
    merged = merged.merge(genes, on="gene_key", how="left", suffixes=("", "_gtf"))

    out_rows = []
    for row in merged.itertuples(index=False):
        chr_qtl = marker_chrom(row.SNP)
        pos = getattr(row, "pos_qtl", None)
        chr_gene = getattr(row, "CHR_gene", None)
        start = getattr(row, "start_gene", None)
        end = getattr(row, "end_gene", None)
        gene_id = getattr(row, "gene", None)
        if pd.isna(pos) or pd.isna(chr_gene) or pd.isna(start):
            continue
        if "scaffold" in str(chr_qtl) or "scaffold" in str(chr_gene):
            continue
        d1 = abs(pos - start)
        d2 = abs(end - pos) if not pd.isna(end) else d1
        is_cis = (chr_qtl == chr_gene) and (d1 < args.cis_distance or d2 < args.cis_distance)
        out_rows.append(
            {
                "CHR_qtl": chr_qtl,
                "pos_qtl": pos / 1_000_000,
                "CHR_gene": chr_gene,
                "start_gene": start / 1_000_000,
                "end_gene": (end / 1_000_000) if not pd.isna(end) else start / 1_000_000,
                "geneID": gene_id,
                "type": "cis" if is_cis else "trans",
            }
        )
    out = pd.DataFrame(out_rows)
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
