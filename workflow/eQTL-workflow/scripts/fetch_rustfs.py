import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
import time


def wait_for_staging_slot(
    staging_dir: Path, max_staged: int, max_wait: float = 1800.0, poll: float = 15.0
) -> None:
    if max_staged <= 0:
        return
    staging_dir.mkdir(parents=True, exist_ok=True)
    start = time.monotonic()
    deadline = start + max_wait if max_wait > 0 else None
    reported = False
    while True:
        staged = sum(
            1
            for path in staging_dir.glob("*_R1.fq.gz")
            if not path.name.endswith(".trimmed_R1.fq.gz")
        )
        if staged < max_staged:
            return
        if not reported:
            print(
                f"Waiting for staging slot in {staging_dir}: {staged} >= {max_staged}",
                flush=True,
            )
            reported = True
        if deadline is not None:
            remaining = deadline - time.monotonic()
            if remaining <= 0:
                elapsed = time.monotonic() - start
                raise TimeoutError(
                    f"timed out after {elapsed:.1f}s waiting for staging slot in "
                    f"{staging_dir} ({staged} >= {max_staged})"
                )
            time.sleep(min(poll, remaining))
        else:
            time.sleep(poll)


def fetch_read(sources, checksums, output, rc, allow_empty_md5=False):
    if not sources or len(sources) != len(checksums):
        raise ValueError("source/checksum lists differ")
    if any(checksums) and not all(checksums):
        raise ValueError("partial MD5 checksums are not allowed")
    for source, md5 in zip(sources, checksums):
        if allow_empty_md5 and md5 == "" and Path(source).is_absolute():
            continue
        if not re.fullmatch(r"[0-9a-f]{32}", md5):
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
                if expected and actual != expected:
                    raise ValueError(f"MD5 mismatch: {source}: expected {expected}, got {actual}")
                receipts.append(
                    {
                        "source": source,
                        "md5": actual,
                        "bytes": part.stat().st_size,
                        "verified": bool(expected),
                    }
                )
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
    parser.add_argument("--allow-empty-md5", action="store_true")
    parser.add_argument("--max-staged", type=int, default=0)
    parser.add_argument("--max-staged-wait", type=float, default=1800.0)
    args = parser.parse_args()
    with open(args.samples) as handle:
        lines = (line for line in handle if line.strip() and not line.lstrip().startswith("#"))
        rows = [
            row
            for row in csv.DictReader(lines, delimiter="\t")
            if (row.get("sample") or "").strip() == args.sample
        ]
    if len(rows) != 1:
        raise ValueError(f"expected one row for {args.sample}")
    row = rows[0]
    raw_md5_1 = (row.get("md5_1") or "").strip()
    raw_md5_2 = (row.get("md5_2") or "").strip()
    if bool(raw_md5_1) != bool(raw_md5_2):
        raise ValueError("MD5 checksums must be provided for both mates or omitted for both")
    if args.max_staged > 0:
        wait_for_staging_slot(args.r1.parent, args.max_staged, args.max_staged_wait)
    receipt = {"sample": args.sample}
    for read, output, raw_md5 in [(1, args.r1, raw_md5_1), (2, args.r2, raw_md5_2)]:
        sources = [source.strip() for source in row[f"fq{read}"].split(";")]
        if raw_md5 == "" and args.allow_empty_md5:
            checksums = [""] * len(sources)
        else:
            checksums = [checksum.strip() for checksum in raw_md5.split(";")]
        receipt[f"R{read}"] = fetch_read(
            sources,
            checksums,
            output,
            args.rc,
            allow_empty_md5=args.allow_empty_md5,
        )
    args.receipt.parent.mkdir(parents=True, exist_ok=True)
    args.receipt.write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main()
