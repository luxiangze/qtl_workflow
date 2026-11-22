#!/usr/bin/env python
"""Keep the most significant marker per linkage group per gene (eQTL-10cc872).

Serial rewrite of the original mpi4py script. Markers with rf < 0.4 or LOD > 3
are treated as linked; only the lowest-FDR marker in a linked set is kept.

Two lookups replace the per-call table scans of the original serial code, the
result is bit for bit the same:

* the marker association table (one row per marker pair, ~4.2 million rows for
  2056 bins) is indexed once into ``marker1 -> {linked marker2}``,
* the eQTL hits are grouped by gene once instead of re-filtering the whole
  table for every single gene.

With ~19000 genes and millions of hits the scans dominated the runtime
(hours); the indexed version needs minutes.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

RF_LIMIT = 0.4
LOD_LIMIT = 3


def min_sig(trans_gene: pd.DataFrame) -> list:
    return sorted(list(trans_gene[trans_gene["FDR"] == min(trans_gene["FDR"])]["SNP"]))


def linkage_index(asso: pd.DataFrame) -> dict[str, set[str]]:
    """``marker1`` -> set of ``marker2`` that are linked to it."""
    linked = asso[(asso["rf"] < RF_LIMIT) | (asso["LOD"] > LOD_LIMIT)]
    index: dict[str, set[str]] = {}
    for marker1, marker2 in zip(linked["marker1"].to_numpy(), linked["marker2"].to_numpy()):
        index.setdefault(marker1, set()).add(marker2)
    return index


def remove_link(s, linked: dict[str, set[str]], trans_gene: pd.DataFrame) -> pd.DataFrame:
    snplink = list(linked.get(s, ()))
    snplink.append(s)
    return trans_gene[~trans_gene["SNP"].isin(snplink)]


def check_trans(snp_sig, linked: dict[str, set[str]], trans_gene):
    if len(snp_sig) > 1:
        for s1 in snp_sig:
            for s2 in snp_sig:
                if s1 < s2:
                    trans_gene = remove_link(s1, linked, trans_gene)
                    trans_gene = remove_link(s2, linked, trans_gene)
    else:
        trans_gene = remove_link(snp_sig[0], linked, trans_gene)
    return trans_gene


def iter_check(trans_gene, linked: dict[str, set[str]]):
    trans_snp = []
    while len(trans_gene) > 0:
        snp_sig = min_sig(trans_gene)
        trans_snp.append(trans_gene[trans_gene["SNP"].isin(snp_sig)])
        trans_gene = check_trans(snp_sig, linked, trans_gene)
    return trans_snp


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("-eQTL", "--eQTL", required=True)
    parser.add_argument("-assoc", "--association", required=True)
    parser.add_argument("-FDR", "--FDR", default=0.01, type=float)
    parser.add_argument("-O", "--output", required=True)
    args = parser.parse_args()

    eqtl = pd.read_table(args.eQTL, sep="\t", header=0)
    asso = pd.read_table(args.association, sep="\t", header=0)
    linked = linkage_index(asso)
    eqtl_filt = eqtl[(eqtl["FDR"] < args.FDR) & (eqtl["SNP"].astype(str).str.contains("chr"))]
    frames = []
    for _gene, gene_df in eqtl_filt.groupby("gene", sort=True):
        kept = iter_check(gene_df, linked)
        if kept:
            frames.append(pd.concat(kept, axis=0))
    out = Path(args.output + ".txt")
    out.parent.mkdir(parents=True, exist_ok=True)
    if frames:
        result = pd.concat(frames, axis=0).sort_values(by=["gene", "SNP"])
    else:
        result = eqtl_filt.iloc[0:0].copy()
    result.to_csv(out, sep="\t", index=False)


if __name__ == "__main__":
    main()
