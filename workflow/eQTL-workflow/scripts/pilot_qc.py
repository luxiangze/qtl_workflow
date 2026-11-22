import argparse
import csv
import json
from pathlib import Path

import yaml


def validate(config):
    work = Path(config["work_dir"])
    results = Path(config["results_dir"])
    warning_samples = config.get("pilot_qc", {}).get("low_unique_mapping_warnings", {})
    if set(warning_samples) - set(config["pilot_samples"]) or any(
        not isinstance(reason, str) or not reason.strip() for reason in warning_samples.values()
    ):
        raise ValueError("mapping warning exceptions need known pilot samples and a reason")
    report = {"cohort_f3": config["expected_f3"], "parents": {}, "rna": {}, "checks": [], "warnings": [],
              "eqtl_pending_review_samples": config.get("eqtl", {}).get("pending_review_samples", [])}
    report["strandedness"] = json.loads((work / "qc/strandedness.json").read_text())
    for parent in ["22i", "SSi"]:
        qc = json.loads((work / "qc/fastp" / f"{parent}.json").read_text())
        report["parents"][parent] = {"before": qc["summary"]["before_filtering"],
                                      "after": qc["summary"]["after_filtering"],
                                      "adapter_cutting": qc.get("adapter_cutting", {})}
    snps = work / "snp/variant_RS.allele.txt"
    with snps.open() as handle:
        if handle.readline().strip().split("\t") != ["CHROM", "POS", "22i", "SSi"]:
            raise ValueError("parental allele columns must be 22i(R), SSi(S)")
        report["parental_snps"] = sum(1 for _ in handle)
    if report["parental_snps"] < 1000:
        raise ValueError("fewer than 1000 informative parental SNPs; inspect parental calling")
    primary = set(config["gatk"]["scatter_primary"])
    for sample in config["pilot_samples"]:
        stats = {}
        for line in (work / "star" / sample / f"{sample}Log.final.out").read_text().splitlines():
            if "|" in line:
                key, val = line.split("|", 1)
                stats[key.strip()] = val.strip()
        mapped = float(stats["Uniquely mapped reads %"].rstrip("%"))
        if mapped < 50:
            if sample in warning_samples:
                report["warnings"].append({"sample": sample, "check": "unique_mapping_rate",
                                           "observed_percent": mapped, "threshold_percent": 50,
                                           "reason": warning_samples[sample]})
            else:
                report["checks"].append(f"low unique mapping: {sample}: {mapped}% (required >=50%)")
        with (work / "genotype/block" / f"{sample}_genotype_block.txt").open() as handle:
            blocks = list(csv.DictReader(handle, delimiter="\t"))
        if not primary.issubset({row["chromosome"] for row in blocks}):
            report["checks"].append(f"missing primary chromosome blocks: {sample}")
        report["rna"][sample] = {"star": stats, "blocks": len(blocks)}
    report["status"] = "failed" if report["checks"] else "passed_with_warnings" if report["warnings"] else "passed"
    results.mkdir(parents=True, exist_ok=True)
    path = results / "pilot_qc.json"
    path.write_text(json.dumps(report, indent=2) + "\n")
    if report["checks"]:
        raise ValueError("; ".join(report["checks"]) + f"; report: {path}")
    print(f"Pilot QC {report['status']}: {report['parental_snps']} SNPs; {len(report['rna'])} RNA samples; report: {path}")
    return report


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    args = parser.parse_args()
    with open(args.config) as handle:
        validate(yaml.safe_load(handle))


if __name__ == "__main__":
    main()
