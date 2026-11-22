import argparse
from pathlib import Path


def scatter(fai, primary):
    shards = {name: [] for name in [*primary, "other"]}
    seen_other = False
    seen = []
    for line in Path(fai).read_text().splitlines():
        chrom, length, *_ = line.split("\t")
        if chrom in primary:
            if seen_other or primary[len(seen)] != chrom:
                raise ValueError("primary contigs must lead reference in configured order")
            seen.append(chrom)
            shard = chrom
        else:
            seen_other = True
            shard = "other"
        shards[shard].append(f"{chrom}:1-{length}")
    if seen != primary or not shards["other"]:
        raise ValueError("missing primary or other contigs")
    return shards


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--fai", required=True)
    parser.add_argument("--primary", nargs="+", required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for name, intervals in scatter(args.fai, args.primary).items():
        (args.output_dir / f"{name}.list").write_text("\n".join(intervals) + "\n")


if __name__ == "__main__":
    main()
