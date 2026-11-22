#!/usr/bin/env python
"""Name genotype bins and write MatrixEQTL + R/qtl inputs.

Reproduces the awk/perl steps in Tur_codes.sh / 06.eQTL/shell/work.sh:
  chromosome_1, chromosome_1, ... -> chromosome_1_1, chromosome_1_2
and the R/qtl CSV with a chromosome-number row.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from pathlib import Path

import pandas as pd


def chrom_number(chrom: str) -> str:
    parts = str(chrom).split("_")
    for part in reversed(parts):
        if part.isdigit():
            return part
    return parts[-1]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--bin-genotype", required=True)
    parser.add_argument("--geno-out", required=True)
    parser.add_argument("--info-out", required=True)
    parser.add_argument("--rqtl-csv", required=True)
    args = parser.parse_args()

    df = pd.read_table(args.bin_genotype, sep="\t", header=0)
    counts: dict[str, int] = defaultdict(int)
    names = []
    for chrom in df["chromosome"]:
        counts[chrom] += 1
        names.append(f"{chrom}_{counts[chrom]}")
    df = df.copy()
    df.insert(0, "marker", names)

    sample_cols = [c for c in df.columns if c not in {"marker", "chromosome", "bin_start", "bin_end", "position"}]
    geno = df[["marker", *sample_cols]].copy()
    # MatrixEQTL needs numeric 0/1; leftover "-" becomes NA then 0 would bias, keep as NA
    for col in sample_cols:
        geno[col] = pd.to_numeric(geno[col], errors="coerce")
    Path(args.geno_out).parent.mkdir(parents=True, exist_ok=True)
    geno.to_csv(args.geno_out, sep="\t", index=False)

    info = df[["marker", "position"]].copy()
    info.to_csv(args.info_out, sep="\t", index=False)

    # R/qtl csv: row0 marker names (with leading id column), row1 chrom numbers, then samples
    rqtl = geno.set_index("marker").T
    rqtl.index.name = "id"
    chrom_row = [chrom_number(name.rsplit("_", 1)[0]) for name in rqtl.columns]
    tmp = Path(args.rqtl_csv).with_suffix(".tmp.csv")
    rqtl_aa = rqtl.replace({0: "AA", 1: "AB", 0.0: "AA", 1.0: "AB"})
    rqtl_aa.to_csv(tmp)
    lines = Path(tmp).read_text().splitlines()
    header = lines[0]
    # The chromosome row must start with an *empty* first cell: R/qtl's
    # read.cross("csv") treats the first column as the individual index and
    # requires the chromosome row to be blank there ("You must include at
    # least a phenotype" otherwise).  See marker_association.R.
    chrom_line = "," + ",".join(chrom_row)
    Path(args.rqtl_csv).write_text("\n".join([header, chrom_line, *lines[1:]]) + "\n")
    tmp.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
