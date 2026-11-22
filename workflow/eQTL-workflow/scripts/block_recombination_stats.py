#!/usr/bin/env python
"""Count recombination blocks per chromosome per sample (fig1b input)."""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--block-dir", required=True)
    parser.add_argument("--samples", nargs="+", required=True)
    parser.add_argument("--raw", required=True)
    parser.add_argument("--stat", required=True)
    args = parser.parse_args()

    rows = []
    chroms_seen: set[str] = set()
    for sample in args.samples:
        path = Path(args.block_dir) / f"{sample}_genotype_block.txt"
        df = pd.read_table(path, sep="\t", header=0)
        df = df[df["left"].astype(str) != "-"]
        df = df[df["chromosome"].astype(str).str.contains("pseudochromosome|chromosome")]
        counts = df["chromosome"].value_counts().to_dict()
        chroms_seen.update(df["chromosome"].astype(str))
        # also record zeros later
        for chrom, n in counts.items():
            rows.append({"Chromosome": chrom, "block_num": int(n), "sample": sample})

    chroms = sorted(chroms_seen) or ["pseudochromosome_1", "pseudochromosome_2", "pseudochromosome_3"]
    present = {(r["Chromosome"], r["sample"]) for r in rows}
    for sample in args.samples:
        for chrom in chroms:
            if (chrom, sample) not in present:
                rows.append({"Chromosome": chrom, "block_num": 0, "sample": sample})

    raw = pd.DataFrame(rows)
    Path(args.raw).parent.mkdir(parents=True, exist_ok=True)
    raw.to_csv(args.raw, sep="\t", index=False)

    stat = (
        raw.groupby(["Chromosome", "block_num"])
        .size()
        .reset_index(name="sample_num")
        .sort_values(["Chromosome", "block_num"])
    )
    stat.to_csv(args.stat, sep="\t", index=False)


if __name__ == "__main__":
    main()
