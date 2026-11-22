import argparse
import json
from pathlib import Path


def infer(paths):
    samples = []
    for path in paths:
        total = [0, 0, 0]
        for line in Path(path).read_text().splitlines():
            gene, *counts = line.split("\t")
            if not gene.startswith("N_"):
                total = [a + int(b) for a, b in zip(total, counts)]
        if len(total) != 3 or total[0] == 0:
            raise ValueError(f"no assigned reads in {path}")
        forward, reverse = total[1] / total[0], total[2] / total[0]
        if forward > 0.8 and reverse < 0.2:
            stranded = "yes"
        elif reverse > 0.8 and forward < 0.2:
            stranded = "reverse"
        elif 0.3 < forward < 0.7 and 0.3 < reverse < 0.7:
            stranded = "no"
        else:
            raise ValueError(f"ambiguous strandedness: {path}: {forward:.3f}/{reverse:.3f}")
        samples.append({"file": str(path), "stranded": stranded, "assigned": total[0],
                        "forward_fraction": forward, "reverse_fraction": reverse})
    if len({s["stranded"] for s in samples}) != 1:
        raise ValueError("pilot samples disagree on strandedness")
    return {"stranded": samples[0]["stranded"], "samples": samples}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--counts", nargs="+", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(infer(args.counts), indent=2) + "\n")


if __name__ == "__main__":
    main()
