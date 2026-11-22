#!/usr/bin/env python
"""Convert allele counts to 0/1 genotypes (eQTL-10cc872 / local re-run).

Informative SNP: (other <= 5 or other/total < 1%) and (count1 >= 5 or count2 >= 5).
Genotype 0 if the chosen allele is rare (<8 reads and <5% of allele-supporting reads).

The local Clark-lab re-run used --zero-allele count1 (R allele rare => S-like).
The upstream eQTL-10cc872 repo used count2.
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd


def assign_genotype(df: pd.DataFrame, zero_allele: str) -> pd.DataFrame:
    work = df.copy()
    work["total_count"] = work["count1"] + work["count2"] + work["other"]
    work["total_allele"] = work["count1"] + work["count2"]
    informative = (
        ((work["other"] <= 5) | (work["other"] / work["total_count"] * 100 < 1))
        & ((work["count1"] >= 5) | (work["count2"] >= 5))
    )
    count_df = work.loc[informative].copy()
    rare = count_df[zero_allele]
    count_df["genotype"] = np.where(
        (rare < 8) & (rare / count_df["total_allele"] * 100 < 5),
        0,
        1,
    )
    return count_df


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input", required=True)
    parser.add_argument("-o", "--output", required=True)
    parser.add_argument(
        "--zero-allele",
        choices=("count1", "count2"),
        default="count1",
        help="Allele whose scarcity encodes genotype 0 (default: count1, local re-run).",
    )
    args = parser.parse_args()
    df = pd.read_table(args.input, sep="\t", header=0)
    out = assign_genotype(df, args.zero_allele)
    out.to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
