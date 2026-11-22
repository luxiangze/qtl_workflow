#!/usr/bin/env python3
"""Copy explicitly selected generated figure files to their results directory."""
import argparse
from pathlib import Path
import shutil


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--files", nargs="+", required=True)
    args = parser.parse_args()
    for name in args.files:
        source = args.work / name
        target = args.results / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, target)


if __name__ == "__main__":
    main()
