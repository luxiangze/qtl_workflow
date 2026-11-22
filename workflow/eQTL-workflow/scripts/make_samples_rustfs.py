import argparse
import csv
import json
import os
import re
import subprocess
from collections import defaultdict
from pathlib import Path


FIELDS = ["sample", "role", "fq1", "fq2", "md5_1", "md5_2", "batch", "orig_id", "name"]


def rc_env():
    return {k: v for k, v in os.environ.items() if not k.lower().endswith("_proxy")}


def build_samples(snapshot, manifest, checksums, remote):
    if snapshot.get("truncated", True):
        raise ValueError("RustFS listing is truncated")
    pairs = defaultdict(lambda: defaultdict(dict))
    for item in snapshot["items"]:
        key = item["key"]
        if item["is_dir"] or not item["size_bytes"]:
            continue
        match = re.fullmatch(r"([^/]+)/(G295-\d+)/(.+)_([12])\.fq\.gz", key)
        if match:
            batch, sample, lane, read = match.groups()
            if read in pairs[sample][(batch, lane)]:
                raise ValueError(f"duplicate read: {key}")
            pairs[sample][(batch, lane)][read] = key
        match = re.fullmatch(r"HRKF_000_2608421B01/WGS/(22i|SSi)/RawData/(.+)_R([12])\.fq\.gz", key)
        if match:
            sample, lane, read = match.groups()
            pairs[sample][("HRKF_000_2608421B01/WGS", lane)][read] = key
    rows = []
    excluded = []
    unexpected = set(pairs) - set(manifest) - {"22i", "SSi"}
    if unexpected:
        raise ValueError(f"samples not in delivery manifest: {sorted(unexpected)}")
    for sample in ["22i", "SSi", *sorted(manifest, key=lambda s: int(s.split("-")[1]))]:
        lanes = pairs.get(sample, {})
        if not lanes or any(set(p) != {"1", "2"} for p in lanes.values()):
            reason = "missing from bucket" if not lanes else "incomplete read pair"
            if sample in {"22i", "SSi"}:
                raise ValueError(f"parent {sample}: {reason}")
            excluded.append({"orig_id": sample, "reason": reason})
            continue
        ordered = [lanes[k] for k in sorted(lanes)]
        row = {"sample": sample.replace("-", "_"), "orig_id": sample,
               "role": {"22i": "parent_R", "SSi": "parent_S"}.get(sample, "f3"),
               "name": manifest.get(sample, {}).get("NAME", sample),
               "batch": ";".join(sorted({k[0] for k in lanes}))}
        for read in ("1", "2"):
            keys = [lane[read] for lane in ordered]
            if any(k not in checksums for k in keys):
                raise ValueError(f"missing checksum for {sample}: {keys}")
            row[f"fq{read}"] = ";".join(f"{remote}/{k}" for k in keys)
            row[f"md5_{read}"] = ";".join(checksums[k] for k in keys)
        rows.append(row)
    return rows, excluded


def read_local_checksums(batch):
    batch = Path(batch).resolve()
    checksums = {}
    for line in (batch / "md5.txt").read_text(encoding="utf-8-sig").splitlines():
        if not line.strip():
            continue
        md5, name = line.split(maxsplit=1)
        name = name.lstrip("*")
        while name.startswith("./"):
            name = name[2:]
        if not re.fullmatch(r"G295-\d+/[^/;]+_[12]\.fq\.gz", name):
            raise ValueError(f"invalid local checksum path: {name}")
        if not re.fullmatch(r"[0-9a-fA-F]{32}", md5):
            raise ValueError(f"invalid MD5: {name}")
        path = (batch / name).resolve()
        if not path.is_relative_to(batch) or path in checksums:
            raise ValueError(f"unsafe or duplicate local path: {name}")
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f"missing or empty local FASTQ: {name}")
        checksums[path] = md5.lower()
    actual = {path.resolve() for path in batch.glob("G295-*/*.fq.gz")}
    if actual != set(checksums) or not checksums:
        raise ValueError(f"local FASTQ/checksum manifest mismatch: {batch}")
    return checksums


def add_local_batches(rows, manifest, batches):
    by_sample = {row["orig_id"]: row for row in rows}
    if len(by_sample) != len(rows) or set(by_sample) - set(manifest) - {"22i", "SSi"}:
        raise ValueError("duplicate existing samples or samples not in delivery manifest")
    for batch in batches:
        batch = Path(batch).resolve()
        checksums = read_local_checksums(batch)
        pairs = defaultdict(lambda: defaultdict(dict))
        for path in checksums:
            sample, filename = path.relative_to(batch).parts
            lane, read = filename.rsplit("_", 1)
            read = read[0]
            if sample not in manifest:
                raise ValueError(f"local sample not in delivery manifest: {sample}")
            pairs[sample][lane][read] = path
        for sample, lanes in pairs.items():
            if any(set(pair) != {"1", "2"} for pair in lanes.values()):
                raise ValueError(f"incomplete local read pair: {sample}")
            ordered = [lanes[lane] for lane in sorted(lanes)]
            row = {"sample": sample.replace("-", "_"), "orig_id": sample, "role": "f3",
                   "batch": batch.name, "name": manifest[sample].get("NAME", sample)}
            for read in ("1", "2"):
                sources = [pair[read] for pair in ordered]
                row[f"fq{read}"] = ";".join(str(path) for path in sources)
                row[f"md5_{read}"] = ";".join(checksums[path] for path in sources)
            if sample in by_sample and by_sample[sample] != row:
                raise ValueError(f"conflicting data sources for {sample}")
            by_sample[sample] = row
    ordered_ids = [s for s in ["22i", "SSi"] if s in by_sample]
    ordered_ids += sorted(set(by_sample) - {"22i", "SSi"}, key=lambda s: int(s.split("-")[1]))
    excluded = [{"orig_id": sample, "reason": "missing from all sources"}
                for sample in sorted(set(manifest) - set(by_sample), key=lambda s: int(s.split("-")[1]))]
    return [by_sample[sample] for sample in ordered_ids], excluded


def write_tsv(path, rows, fields):
    with path.open("w") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--inventory-dir", type=Path, required=True)
    parser.add_argument("--remote", default="rustfs/tu-eqtl")
    parser.add_argument("--rc", default=str(Path.home() / ".local/bin/rc"))
    parser.add_argument("--require-complete", action="store_true")
    parser.add_argument("--existing-samples", type=Path)
    parser.add_argument("--local-batch", type=Path, action="append", default=[])
    args = parser.parse_args()
    with args.manifest.open(encoding="utf-8-sig", newline="") as handle:
        records = list(csv.DictReader(handle))
    manifest = {}
    for row in records:
        sample = row["SampleName"].strip()
        if sample in {"22i", "SSi", ""}:
            continue
        if not re.fullmatch(r"G295-\d+", sample) or sample in manifest:
            raise ValueError(f"invalid or duplicate manifest sample: {sample}")
        manifest[sample] = row
    args.inventory_dir.mkdir(parents=True, exist_ok=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    if args.existing_samples:
        with args.existing_samples.open() as handle:
            existing = list(csv.DictReader(handle, delimiter="\t"))
        for parent, role in [("22i", "parent_R"), ("SSi", "parent_S")]:
            if [r["orig_id"] for r in existing if r["role"] == role] != [parent]:
                raise ValueError(f"expected {parent} as {role}")
        rows, excluded = add_local_batches(existing, manifest, args.local_batch)
        if args.require_complete and excluded:
            raise SystemExit(f"delivery manifest incomplete: {len(excluded)} missing samples")
        backup = args.inventory_dir / "samples.before-local.tsv"
        if not backup.exists():
            write_tsv(backup, existing, FIELDS)
        write_tsv(args.output, rows, FIELDS)
        write_tsv(args.output.with_name("samples.excluded.tsv"), excluded, ["orig_id", "reason"])
        local_files = {path: md5 for batch in args.local_batch for path, md5 in read_local_checksums(batch).items()}
        summary = {"expected_f3": len(manifest), "available_f3": len(rows) - 2,
                   "excluded": excluded, "local_batches": [str(p.resolve()) for p in args.local_batch],
                   "local_fastq_files": len(local_files), "local_bytes": sum(p.stat().st_size for p in local_files)}
        (args.inventory_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
        print(f"F3: {len(rows) - 2}/{len(manifest)}; parents: 22i=R, SSi=S; local files: {len(local_files)}; excluded: {len(excluded)}")
        return
    proc = subprocess.run([args.rc, "ls", args.remote, "--recursive", "--json"],
                          env=rc_env(), check=True, capture_output=True, text=True)
    snapshot = json.loads(proc.stdout)
    if snapshot.get("truncated", True):
        raise ValueError("RustFS listing is truncated")
    (args.inventory_dir / "objects.json").write_text(json.dumps(snapshot, indent=2) + "\n")
    checksums = {}
    for item in snapshot["items"]:
        key = item["key"]
        if not key.endswith("/md5.txt"):
            continue
        proc = subprocess.run([args.rc, "cat", f"{args.remote}/{key}"], env=rc_env(),
                              check=True, capture_output=True, text=True)
        (args.inventory_dir / (key.replace("/", "__"))).write_text(proc.stdout)
        for line in proc.stdout.splitlines():
            if not line.strip():
                continue
            md5, name = line.split(maxsplit=1)
            if not re.fullmatch(r"[0-9a-fA-F]{32}", md5):
                raise ValueError(f"invalid checksum in {key}")
            name = name.lstrip("*")
            while name.startswith("./"):
                name = name[2:]
            obj = str(Path(key).parent / name)
            if obj in checksums and checksums[obj] != md5.lower():
                raise ValueError(f"conflicting checksum: {obj}")
            checksums[obj] = md5.lower()
    rows, excluded = build_samples(snapshot, manifest, checksums, args.remote)
    if args.local_batch:
        rows, excluded = add_local_batches(rows, manifest, args.local_batch)
    write_tsv(args.output, rows, FIELDS)
    write_tsv(args.output.with_name("samples.excluded.tsv"), excluded, ["orig_id", "reason"])
    summary = {"expected_f3": len(manifest), "available_f3": len(rows) - 2,
               "excluded": excluded, "raw_bytes": sum(i["size_bytes"] for i in snapshot["items"])}
    (args.inventory_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"F3: {len(rows) - 2}/{len(manifest)}; parents: 22i=R, SSi=S (RawData); excluded: {len(excluded)}")
    if args.require_complete and excluded:
        raise SystemExit("delivery manifest is incomplete; see samples.excluded.tsv")


if __name__ == "__main__":
    main()
