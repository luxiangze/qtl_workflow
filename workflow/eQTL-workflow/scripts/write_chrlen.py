#!/usr/bin/env python
"""Write chromosome length table from a FASTA .fai index."""
import argparse
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--fai", required=True)
    parser.add_argument("-o", "--output", required=True)
    args = parser.parse_args()
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(args.fai) as fh, out.open("w") as oh:
        oh.write("chromosome\tlength\n")
        for line in fh:
            chrom, length, *_ = line.split()
            oh.write(f"{chrom}\t{length}\n")


if __name__ == "__main__":
    main()
