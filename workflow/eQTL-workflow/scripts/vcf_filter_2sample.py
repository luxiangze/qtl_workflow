#!/usr/bin/env python
"""Filter a two-sample parental SNP VCF (eQTL-10cc872).

Keep SNPs with MQ >= 40, SOR <= 3, QD >= 2, homozygous in both samples,
and different between the two samples.

Source: Meiyuan Ji, Clark lab, MIT license. HPC-hardcoded bcftools calls removed;
the Snakemake rule compresses and indexes the written VCF.
"""
from __future__ import annotations

import argparse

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
    header = str(vcf_r.header)
    out_vcf = args.output + ".vcf"
    with open(out_vcf, "w") as vcf_w:
        vcf_w.write(header)
        vcf_handle = pysam.TabixFile(args.vcf, parser=pysam.asVCF())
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
            if "." in sample1_gt or "." in sample2_gt:
                continue
            if sample1_gt[0] != sample1_gt[-1]:
                continue
            if sample2_gt[0] != sample2_gt[-1]:
                continue
            if sample1_gt[0] == sample2_gt[0]:
                continue
            v.filter = "PASS"
            vcf_w.write(str(v) + "\n")
    vcf_r.close()


def main() -> None:
    new_vcf(args_parser())


if __name__ == "__main__":
    main()
