#!/usr/bin/env python
"""Retrieve alleles from a filtered two-sample VCF (eQTL-10cc872).

Writes PREFIX.txt (VCF-like table) and PREFIX.allele.txt (CHROM POS sample alleles).
"""
from __future__ import annotations

import argparse
import re

import pandas as pd
import pysam


def args_parser() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("-vcf", "--vcf", required=True)
    parser.add_argument("-O", "--output", required=True)
    return parser.parse_args()


def vcf_sample(vcf: str) -> list[str]:
    vcf_r = pysam.VariantFile(vcf, "r")
    header = str(vcf_r.header).strip().split("\n")[-1]
    return header.split("FORMAT\t")[-1].split("\t")


def all_vcf(vcf: str, output: str) -> None:
    vcf_handle = pysam.TabixFile(vcf, parser=pysam.asVCF())
    vcf_r = pysam.VariantFile(vcf, "r")
    header = str(vcf_r.header).strip().split("\n")[-1].strip("#")
    with open(output + ".txt", "w") as handle:
        handle.write(f"{header}\n")
        for record in vcf_handle.fetch():
            handle.write(str(record) + "\n")


def parse_geno(output: str, samples_list: list[str]) -> pd.DataFrame:
    genotype_tab = pd.read_table(output + ".txt", sep="\t", header=0)
    if genotype_tab.empty:
        return genotype_tab
    for sample in samples_list:
        genotype_tab[sample] = genotype_tab[sample].astype(str).str.split(":", expand=True)[0]
    return genotype_tab


def parse_allele(parsed_genotype: pd.DataFrame, samples_list: list[str], output: str) -> None:
    col_list = list(parsed_genotype.columns.values)
    col_index = [col_list.index(s) + 1 for s in samples_list]
    with open(output + ".allele.txt", "w") as fw:
        fw.write("CHROM\tPOS\t" + "\t".join(samples_list) + "\n")
        for row in parsed_genotype.itertuples():
            ralt = row.ALT.split(",")
            fw.write(f"{row.CHROM}\t{row.POS}\t")
            sample_allele = []
            for i in col_index:
                alleles = re.split(r"[/|]", str(row[i]))
                if len(alleles) == 2 and alleles[0] == alleles[1] and alleles[0] != ".":
                    i_index = int(alleles[0])
                    i_allele = row.REF if i_index == 0 else ralt[i_index - 1]
                else:
                    i_allele = "N"
                sample_allele.append(i_allele)
            fw.write("\t".join(sample_allele) + "\n")


def main() -> None:
    args = args_parser()
    samples_list = vcf_sample(args.vcf)
    all_vcf(args.vcf, args.output)
    parsed = parse_geno(args.output, samples_list)
    parse_allele(parsed, samples_list, args.output)


if __name__ == "__main__":
    main()
