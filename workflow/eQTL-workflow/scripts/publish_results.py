import argparse
import shutil
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--files", type=Path, nargs="+", required=True)
    args = parser.parse_args()
    for source in args.files:
        target = args.results / source.relative_to(args.work)
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, target)
    for folder in ["qc", "bwa"]:
        source = args.work / folder
        if source.is_dir():
            for pattern in (["**/*.json", "**/*.html"] if folder == "qc" else ["*.metrics.txt"]):
                for path in source.glob(pattern):
                    target = args.results / path.relative_to(args.work)
                    target.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(path, target)


if __name__ == "__main__":
    main()
