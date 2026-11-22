import argparse
import csv
import hashlib
import json
import os
import re
import subprocess
import tempfile
from pathlib import Path


def fetch_read(sources, checksums, output, rc):
    if not sources or len(sources) != len(checksums):
        raise ValueError("source/checksum lists differ")
    if any(not re.fullmatch(r"[0-9a-f]{32}", md5) for md5 in checksums):
        raise ValueError("invalid MD5 checksum")
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    env = {k: v for k, v in os.environ.items() if not k.lower().endswith("_proxy")}
    receipts = []
    with tempfile.TemporaryDirectory(prefix="fetch-", dir=output.parent) as tmp:
        merged = Path(tmp) / "merged.gz"
        with merged.open("wb") as handle:
            for source, expected in zip(sources, checksums):
                local = Path(source).is_absolute()
                part = Path(source) if local else Path(tmp) / "part.gz"
                if not local:
                    subprocess.run([rc, "get", source, str(part)], check=True, env=env)
                digest = hashlib.md5()
                with part.open("rb") as reader:
                    for chunk in iter(lambda: reader.read(8 * 1024 * 1024), b""):
                        digest.update(chunk)
                        handle.write(chunk)
                actual = digest.hexdigest()
                if actual != expected:
                    raise ValueError(f"MD5 mismatch: {source}: expected {expected}, got {actual}")
                receipts.append({"source": source, "md5": actual, "bytes": part.stat().st_size})
                if not local:
                    part.unlink()
        os.replace(merged, output)
    return receipts


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--samples", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--r1", type=Path, required=True)
    parser.add_argument("--r2", type=Path, required=True)
    parser.add_argument("--receipt", type=Path, required=True)
    parser.add_argument("--rc", required=True)
    args = parser.parse_args()
    with open(args.samples) as handle:
        rows = [row for row in csv.DictReader(handle, delimiter="\t") if row["sample"] == args.sample]
    if len(rows) != 1:
        raise ValueError(f"expected one row for {args.sample}")
    row = rows[0]
    receipt = {"sample": args.sample}
    for read, output in [(1, args.r1), (2, args.r2)]:
        receipt[f"R{read}"] = fetch_read(row[f"fq{read}"].split(";"), row[f"md5_{read}"].split(";"), output, args.rc)
    args.receipt.parent.mkdir(parents=True, exist_ok=True)
    args.receipt.write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main()
