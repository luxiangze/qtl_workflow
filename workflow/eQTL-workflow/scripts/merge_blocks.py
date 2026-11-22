#!/usr/bin/env python
"""Merge per-sample genotype_block.txt files and add a sample column."""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--block-dir", required=True)
    parser.add_argument("--samples", nargs="+", required=True)
    parser.add_argument("-o", "--output", required=True)
    args = parser.parse_args()
    frames = []
    for sample in args.samples:
        path = Path(args.block_dir) / f"{sample}_genotype_block.txt"
        df = pd.read_table(path, sep="\t", header=0)
        df["sample"] = sample
        frames.append(df)
    out = pd.concat(frames, ignore_index=True)
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
