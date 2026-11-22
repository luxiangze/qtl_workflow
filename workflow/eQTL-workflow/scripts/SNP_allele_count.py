#!/usr/bin/env python
"""Count allele-specific RNA reads at parental SNP sites (eQTL-10cc872).

Serial rewrite of the original mpi4py script: one Snakemake job per sample,
BAM opened once. Output columns match the original.
"""
from __future__ import annotations

import argparse
import time

import pandas as pd
import pysam


def args_parser() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Allele-specific read count at retrieved SNP positions."
    )
    parser.add_argument("-V", "--variant", required=True)
    parser.add_argument("-bam", "--bam", required=True)
    parser.add_argument("-O", "--output", required=True)
    return parser.parse_args()


def count_site(bam_handle, chrom: str, pos: int, alt1: str, alt2: str) -> tuple[int, int, int]:
    alt1_read: set[str] = set()
    alt2_read: set[str] = set()
    other_read: set[str] = set()
    for read_column in bam_handle.pileup(chrom, pos - 1, pos, truncate=True):
        if read_column.reference_pos != pos - 1:
            continue
        for bam_read in read_column.pileups:
            if bam_read.query_position is None:
                continue
            if ("NH", 1) not in bam_read.alignment.tags:
                continue
            allele = bam_read.alignment.query_sequence[bam_read.query_position]
            name = bam_read.alignment.query_name
            if allele == alt1:
                alt1_read.add(name)
            elif allele == alt2:
                alt2_read.add(name)
            else:
                other_read.add(name)
    return len(alt1_read), len(alt2_read), len(other_read)


def main() -> None:
    args = args_parser()
    start = time.time()
    var_df = pd.read_table(args.variant, sep="\t", header=0)
    var_cols = var_df.columns.tolist()
    rows = []
    with pysam.AlignmentFile(args.bam, "rb") as bam_handle:
        for _, row in var_df.iterrows():
            chrom, pos, alt1, alt2 = row[var_cols]
            c1, c2, other = count_site(bam_handle, chrom, int(pos), str(alt1), str(alt2))
            rec = {col: row[col] for col in var_cols}
            rec.update({"count1": c1, "count2": c2, "other": other})
            rows.append(rec)
    out = pd.DataFrame(rows)
    out = out.sort_values(by=var_cols[:2])
    out.to_csv(args.output + ".txt", sep="\t", index=False)
    elapsed = time.time() - start
    print(f"Wrote {args.output}.txt ({len(out)} sites) in {elapsed:.1f}s")


if __name__ == "__main__":
    main()
