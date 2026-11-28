#!/usr/bin/env python
"""Filter a two-sample parental SNP VCF (eQTL-10cc872).

Keep SNPs with MQ >= 40, SOR <= 3, QD >= 2, homozygous in both samples,
and different between the two samples.

Source: Meiyuan Ji, Clark lab, MIT license. HPC-hardcoded bcftools calls removed;
the Snakemake rule compresses and indexes the written VCF.
"""
from __future__ import annotations

import argparse
import re

import pysam


def args_parser() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Filter two-sample SNP VCF for fixed parental differences."
    )
    parser.add_argument("-vcf", "--vcf", required=True, help="unfiltered SNP VCF (bgzip+tabix)")
    parser.add_argument("-map_quality", "--mapping_quality", type=float, default=40.0)
    parser.add_argument("-qualdepth", "--qualdepth", default=2, type=float)
    parser.add_argument("-strandodds", "--strandodds", default=3, type=float)
    parser.add_argument("-O", "--output", required=True, help="output prefix; writes PREFIX.vcf")
    return parser.parse_args()


def _info_float(info: str, key: str) -> float | None:
    token = f"{key}="
    if token not in info:
        return None
    return float(info.split(token, 1)[1].split(";")[0])


def new_vcf(args: argparse.Namespace) -> None:
    mq_cut = args.mapping_quality
    sor_cut = args.strandodds
    qd_cut = args.qualdepth
    vcf_r = pysam.VariantFile(args.vcf, "r")
    missing_info = sorted({"MQ", "SOR", "QD"} - set(vcf_r.header.info))
    if missing_info:
        vcf_r.close()
        raise ValueError(
            f"VCF missing required INFO fields {', '.join(missing_info)}: {args.vcf}"
        )
    header = str(vcf_r.header)
    vcf_r.close()
    out_vcf = args.output + ".vcf"
    kept = 0
    with open(out_vcf, "w") as vcf_w:
        vcf_w.write(header)
        with pysam.TabixFile(args.vcf, parser=pysam.asVCF()) as vcf_handle:
            for v in vcf_handle.fetch():
                mq = _info_float(v.info, "MQ")
                sor = _info_float(v.info, "SOR")
                qd = _info_float(v.info, "QD")
                if mq is None or sor is None or qd is None:
                    continue
                if not (mq >= mq_cut and sor <= sor_cut and qd >= qd_cut):
                    continue
                sample1_gt = v[0].split(":")[0]
                sample2_gt = v[1].split(":")[0]
                alleles1 = re.split(r"[/|]", sample1_gt)
                alleles2 = re.split(r"[/|]", sample2_gt)
                if len(alleles1) != 2 or len(alleles2) != 2:
                    continue
                if "." in alleles1 or "." in alleles2:
                    continue
                if alleles1[0] != alleles1[1] or alleles2[0] != alleles2[1]:
                    continue
                if alleles1[0] == alleles2[0]:
                    continue
                v.filter = "PASS"
                vcf_w.write(str(v) + "\n")
                kept += 1
    if kept == 0:
        raise ValueError(f"no informative parental SNPs passed filters in {args.vcf}")


def main() -> None:
    new_vcf(args_parser())


if __name__ == "__main__":
    main()
