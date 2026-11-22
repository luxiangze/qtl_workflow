import argparse
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from make_samples_rustfs import read_local_checksums


def verify_file(item):
    path, expected = item
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    actual = digest.hexdigest()
    return {"source": str(path), "expected_md5": expected, "md5": actual,
            "bytes": path.stat().st_size, "passed": actual == expected}


def verify(batch, output, workers):
    checksums = read_local_checksums(batch)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        receipts = list(pool.map(verify_file, checksums.items()))
    failed = [row for row in receipts if not row["passed"]]
    report = {"batch": str(Path(batch).resolve()), "status": "failed" if failed else "passed",
              "files": len(receipts), "bytes": sum(row["bytes"] for row in receipts),
              "failed": failed, "checksums": receipts}
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2) + "\n")
    if failed:
        raise ValueError(f"MD5 mismatch in {len(failed)} files; see {output}")
    print(f"Verified {len(receipts)} FASTQs; {report['bytes']} bytes; all MD5 passed: {output}", flush=True)
    return report


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--batch", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    verify(args.batch, args.output, args.workers)


if __name__ == "__main__":
    main()
