#!/usr/bin/env python
"""Prepare tidy tables for reproducing the figures of Ji et al. 2023 (Nat Commun 14:4990).

The paper (doi:10.1038/s41467-023-40778-w) mapped eQTLs between the resistant (R)
and susceptible (S) strains of *Tetranychus urticae* in 458 isogenic F3 families.
This script rebuilds the same quantities from *our* run of the same experimental
design (500 F3 families) so that the paper's figure panels can be redrawn with
our numbers.

Every output table uses the same column names as the paper's Source Data
workbook, so a single set of plotting scripts draws both.

Outputs (in --outdir):
    bins.tsv                       genotype bins (chromosome, bin_start, bin_end, position, marker)
    eqtl_table.tsv                 eQTL table with bin/gene coordinates, cis/trans label, detox label
    recombination_histogram.tsv    Fig 1b  (events per family per chromosome)
    recombination_density.tsv      Fig 1c1 (events in 200 kb windows, 100 kb step)
    genotype_ratio.tsv             Fig 1c2 (SS/RS family counts per 50 kb, with chi-square)
    trans_window_counts.tsv        Fig 2c  (trans eQTLs per 200 kb window, up/down)
    hotspot_windows.tsv            trans-eQTL hotspots (>= --hotspot-min-trans, adjacent merged)
    hs1_log2fc.tsv                 Fig 3c  (HS genes, mean expression SS vs RS, log2FC)
    fig4a_circle.tsv              Fig 4a  (HS trans genes that also carry a cis eQTL)
    fig4b_epistasis_boxplot.tsv    Fig 4b  (expression of a gene conditioned on cis x trans genotype)
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

CIGAP = 800_000
CHROM_ORDER = ["pseudochromosome_1", "pseudochromosome_2", "pseudochromosome_3"]


# --------------------------------------------------------------------------- helpers
def chrom_of_marker(marker: str) -> str:
    """'pseudochromosome_1_492' -> 'pseudochromosome_1'."""
    parts = str(marker).split("_")
    if parts and parts[-1].isdigit():
        return "_".join(parts[:-1])
    return str(marker)


def load_gene_pos(gtf: str) -> pd.DataFrame:
    rows = []
    with open(gtf) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            attrs = fields[8]
            gene_id = None
            for part in attrs.split(";"):
                part = part.strip()
                if part.startswith("gene_id"):
                    gene_id = part.split(" ", 1)[1].strip().strip("\"'")
                    break
                if part.startswith("ID="):
                    gene_id = part.split("=", 1)[1]
            if gene_id:
                rows.append(
                    {
                        "gene": gene_id,
                        "gene_chromosome": fields[0],
                        "gene_start": int(fields[3]),
                        "gene_end": int(fields[4]),
                    }
                )
    return pd.DataFrame(rows).drop_duplicates("gene")


def load_bins(bin_file: str, info_file: str) -> pd.DataFrame:
    """Bin coordinates (block2bin.R output) joined with the renamed markers."""
    bins = pd.read_table(bin_file, sep="\t", header=0)
    info = pd.read_table(info_file, sep="\t", header=0)
    if len(bins) != len(info):
        raise ValueError(f"bin table ({len(bins)}) and marker table ({len(info)}) differ in length")
    bins = bins.reset_index(drop=True)
    bins["marker"] = info["marker"].to_numpy()
    bins["position"] = info["position"].to_numpy()
    midpoint = (bins["bin_start"] + bins["bin_end"]) // 2
    if not (midpoint.to_numpy() == bins["position"].to_numpy()).all():
        raise ValueError("bin midpoints do not match the marker position table")
    return bins[["marker", "chromosome", "bin_start", "bin_end", "position"]]


def load_blocks(block_dir: Path, samples: list[str]) -> pd.DataFrame:
    """Per family, per chromosome genotype blocks (genotype 0 = SS, 1 = RS)."""
    frames = []
    for sample in samples:
        path = block_dir / f"{sample}_genotype_block.txt"
        if not path.exists():
            continue
        df = pd.read_table(path, sep="\t", header=0)
        df["sample"] = sample
        frames.append(df)
    if not frames:
        raise ValueError(f"no genotype block files found in {block_dir}")
    blocks = pd.concat(frames, ignore_index=True)
    blocks = blocks[blocks["chromosome"].isin(CHROM_ORDER)]
    return blocks[["sample", "chromosome", "genotype", "start", "end", "left", "right"]]


def breakpoints_of(block_rows: pd.DataFrame) -> pd.DataFrame:
    """Breakpoints are the end of every block except the last one of a chromosome."""
    out = []
    for (sample, chrom), grp in block_rows.groupby(["sample", "chromosome"], sort=False):
        grp = grp.sort_values("start")
        ends = grp["end"].to_numpy()
        starts = grp["start"].to_numpy()
        geno = grp["genotype"].to_numpy()
        for i in range(len(grp) - 1):
            out.append(
                {
                    "sample": sample,
                    "chromosome": chrom,
                    "breakpoint": int(ends[i]),
                    "left_genotype": int(geno[i]),
                    "right_genotype": int(geno[i + 1]),
                    "next_block_start": int(starts[i + 1]),
                }
            )
    return pd.DataFrame(
        out,
        columns=[
            "sample",
            "chromosome",
            "breakpoint",
            "left_genotype",
            "right_genotype",
            "next_block_start",
        ],
    )


def genotype_at(blocks: pd.DataFrame, chrom: str, positions: np.ndarray) -> np.ndarray:
    """Genotype (0 = SS, 1 = RS) of every family at the given positions of a chromosome."""
    sub = blocks[blocks["chromosome"] == chrom]
    samples = sorted(sub["sample"].unique())
    out = np.full((len(samples), len(positions)), np.nan)
    for i, sample in enumerate(samples):
        grp = sub[sub["sample"] == sample].sort_values("start")
        starts = grp["start"].to_numpy()
        ends = grp["end"].to_numpy()
        geno = grp["genotype"].to_numpy()
        idx = np.searchsorted(starts, positions, side="right") - 1
        valid = (idx >= 0) & (positions <= ends[np.clip(idx, 0, len(ends) - 1)])
        row = np.full(len(positions), np.nan)
        row[valid] = geno[idx[valid]]
        out[i] = row
    return out


def prepare_recombination_tables(
    blocks_dir: Path,
    chrlen_path: Path,
    outdir: Path,
    samples_arg: str,
    recomb_window: int,
    recomb_step: int,
    genotype_step: int,
) -> dict:
    """Compute Fig. 1b and 1c tables from per-family genotype block files."""
    samples = [s for s in samples_arg.split(",") if s] or None
    if samples is None:
        samples = sorted(
            p.name[: -len("_genotype_block.txt")] for p in blocks_dir.glob("*_genotype_block.txt")
        )
    blocks = load_blocks(blocks_dir, samples)
    bps = breakpoints_of(blocks)

    per_family = (
        blocks.groupby(["sample", "chromosome"]).size().reset_index(name="n_blocks")
    )
    per_family["recombination_events"] = per_family["n_blocks"] - 1
    hist_rows = []
    for chrom in CHROM_ORDER:
        sub = per_family[per_family["chromosome"] == chrom]
        for n, cnt in sub["recombination_events"].value_counts().sort_index().items():
            hist_rows.append(
                {
                    "Chromosome": chrom,
                    "Recombination_events": int(n),
                    "Number_of_F3_families": int(cnt),
                }
            )
    pd.DataFrame(
        hist_rows,
        columns=["Chromosome", "Recombination_events", "Number_of_F3_families"],
    ).to_csv(outdir / "recombination_histogram.tsv", sep="\t", index=False)

    chrlen = pd.read_table(chrlen_path, sep="\t", header=0)
    lengths = dict(zip(chrlen["chromosome"], chrlen["length"]))

    dens_rows = []
    ratio_rows = []
    for chrom in CHROM_ORDER:
        length = int(lengths.get(chrom, 0))
        sub_bps = bps[bps["chromosome"] == chrom]
        # Fig 1c1: sliding windows of 200 kb with 100 kb step
        for start in range(0, length, recomb_step):
            end = min(start + recomb_window, length)
            n = int(((sub_bps["breakpoint"] > start) & (sub_bps["breakpoint"] <= end)).sum())
            dens_rows.append(
                {"Chromosome": chrom, "Win_start": start, "Win_end": end, "Recombination_events": n}
            )
        # Fig 1c2: SS / RS family counts every 50 kb
        positions = np.arange(1, length + 1, genotype_step)
        geno = genotype_at(blocks, chrom, positions)
        n_rs = np.nansum(geno == 1, axis=0)
        n_ss = np.nansum(geno == 0, axis=0)
        n_called = n_rs + n_ss
        with np.errstate(invalid="ignore", divide="ignore"):
            expected = n_called / 2.0
            chi2 = np.where(
                expected > 0,
                (n_ss - expected) ** 2 / expected + (n_rs - expected) ** 2 / expected,
                np.nan,
            )
        for pos, ss, rs, c2 in zip(positions, n_ss, n_rs, chi2):
            ratio_rows.append(
                {
                    "chromosome": chrom,
                    "position": int(pos),
                    "homozygous_SS_": int(ss),
                    "heterozygous_RS_": int(rs),
                    "Chi-sqaured": float(c2),
                }
            )
    dens = pd.DataFrame(
        dens_rows,
        columns=["Chromosome", "Win_start", "Win_end", "Recombination_events"],
    )
    dens.to_csv(outdir / "recombination_density.tsv", sep="\t", index=False)
    ratio = pd.DataFrame(
        ratio_rows,
        columns=["chromosome", "position", "homozygous_SS_", "heterozygous_RS_", "Chi-sqaured"],
    )
    # goodness-of-fit test against an SS:RS = 1:1 expectation (chi-square, 1 df)
    ratio["p_value"] = ratio["Chi-sqaured"].apply(chi2_sf_1df)
    # Benjamini-Hochberg and Bonferroni adjustment, done within each chromosome
    ratio["padj_BH"] = np.nan
    ratio["padj_bonferroni"] = np.nan
    for chrom, grp in ratio.groupby("chromosome"):
        p = grp["p_value"].to_numpy(dtype=float)
        valid = ~np.isnan(p)
        m = int(valid.sum())
        if m == 0:
            continue
        pv = p[valid]
        order = np.argsort(pv)
        ranked = pv[order] * m / (np.arange(m) + 1)
        ranked = np.minimum.accumulate(ranked[::-1])[::-1]
        adj = np.empty(m)
        adj[order] = np.minimum(ranked, 1.0)
        valid_idx = grp.index[valid]
        ratio.loc[valid_idx, "padj_BH"] = adj
        ratio.loc[valid_idx, "padj_bonferroni"] = np.minimum(pv * m, 1.0)
    ratio.to_csv(outdir / "genotype_ratio.tsv", sep="\t", index=False)

    medians = (
        per_family.groupby("chromosome")["recombination_events"].median().to_dict()
        if not per_family.empty
        else {}
    )
    return {
        "samples": samples,
        "families": len(samples),
        "total_recombination_events": int(len(bps)),
        "median_recombination_per_chrom": {k: float(v) for k, v in medians.items()},
        "lengths": lengths,
    }


# --------------------------------------------------------------------------- main
def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--recomb-only", action="store_true", help="only compute Fig. 1b/1c tables from blocks and chrlen")
    ap.add_argument("--parsed", default=None, help="all.parsed.txt (MatrixEQTL + linkage peak resolution)")
    ap.add_argument("--bins", default=None, help="genotype_bin.txt (block2bin.R output)")
    ap.add_argument("--bin-info", default=None, help="bin_genotype.info (marker, position)")
    ap.add_argument("--bin-genotype", default=None, help="bin_genotype.new.txt (marker x sample)")
    ap.add_argument("--blocks-dir", required=True, help="directory with <sample>_genotype_block.txt")
    ap.add_argument("--expression", default=None, help="all_normalizedbyDESeq.txt (genes x samples)")
    ap.add_argument("--gtf", default=None)
    ap.add_argument("--chrlen", required=True)
    ap.add_argument("--detox", default=None, help="detox_genes.tsv (paper Supplementary Data 5)")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--cis-distance", type=int, default=CIGAP)
    ap.add_argument("--hotspot-min-trans", type=int, default=100)
    ap.add_argument("--hotspot-window", type=int, default=200_000)
    ap.add_argument("--genotype-step", type=int, default=50_000)
    ap.add_argument("--recomb-window", type=int, default=200_000)
    ap.add_argument("--recomb-step", type=int, default=100_000)
    ap.add_argument(
        "--focus",
        choices=["auto", "manual"],
        default="auto",
        help="'auto' uses the strongest trans eQTL hotspot of this run, "
        "'manual' uses the coordinates given by --focus-chrom/--focus-start/--focus-end",
    )
    ap.add_argument("--focus-chrom", default="pseudochromosome_1")
    ap.add_argument("--focus-start", type=int, default=12_400_000, help="hotspot window start (Fig 3c/4a/4b)")
    ap.add_argument("--focus-end", type=int, default=12_600_000)
    ap.add_argument("--focus-gene", default="CYP392A12", help="gene used for the Fig 4b boxplot")
    ap.add_argument("--samples", default="", help="optional comma separated subset of families")
    args = ap.parse_args()

    if not args.recomb_only:
        missing = [
            flag
            for flag, val in [
                ("--parsed", args.parsed),
                ("--bins", args.bins),
                ("--bin-info", args.bin_info),
                ("--bin-genotype", args.bin_genotype),
                ("--expression", args.expression),
                ("--gtf", args.gtf),
                ("--detox", args.detox),
            ]
            if not val
        ]
        if missing:
            ap.error(f"missing required arguments for full figure tables: {', '.join(missing)}")

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    recomb_summary = prepare_recombination_tables(
        blocks_dir=Path(args.blocks_dir),
        chrlen_path=Path(args.chrlen),
        outdir=outdir,
        samples_arg=args.samples,
        recomb_window=args.recomb_window,
        recomb_step=args.recomb_step,
        genotype_step=args.genotype_step,
    )
    if args.recomb_only:
        fig1_summary = {
            "mode": "recomb_only",
            "families": recomb_summary["families"],
            "total_recombination_events": recomb_summary["total_recombination_events"],
            "median_recombination_per_chrom": recomb_summary["median_recombination_per_chrom"],
        }
        (outdir / "figure1_summary.json").write_text(json.dumps(fig1_summary, indent=2))
        print(json.dumps(fig1_summary, indent=2))
        return

    samples = recomb_summary["samples"]

    bins = load_bins(args.bins, args.bin_info)
    bins.to_csv(outdir / "bins.tsv", sep="\t", index=False)

    genes = load_gene_pos(args.gtf)
    genes["gene_key"] = genes["gene"].str.replace(r"^gene:", "", regex=True)
    genes = genes.drop(columns=["gene"])

    detox = pd.read_table(args.detox, sep="\t", header=0)
    detox["gene_key"] = detox["gene"].astype(str).str.replace(r"^gene:", "", regex=True)
    detox_names = detox["name"].fillna(detox.get("family", detox["gene_key"])).fillna(detox["gene_key"])
    detox_map = dict(zip(detox["gene_key"], detox_names))
    detox_genes = set(detox["gene_key"])

    # ------------------------------------------------------------------ eQTL table
    parsed = pd.read_table(args.parsed, sep="\t", header=0)
    parsed["gene_key"] = parsed["gene"].astype(str).str.replace(r"^gene:", "", regex=True)
    eqtl = parsed.merge(bins, left_on="SNP", right_on="marker", how="left")
    eqtl = eqtl.merge(genes, on="gene_key", how="left")
    # keep the same scope as the published cis/trans table: eQTLs and genes on the
    # three chromosomes only (scaffold annotations are dropped)
    eqtl = eqtl[
        eqtl["chromosome"].isin(CHROM_ORDER) & eqtl["gene_chromosome"].isin(CHROM_ORDER)
    ].copy()
    eqtl["eQTL_chromosome"] = eqtl["chromosome"]
    eqtl["eQTL_start"] = eqtl["bin_start"]
    eqtl["eQTL_end"] = eqtl["bin_end"]
    eqtl["eQTL_position"] = eqtl["position"]
    same_chrom = eqtl["eQTL_chromosome"] == eqtl["gene_chromosome"]
    d_start = (eqtl["eQTL_position"] - eqtl["gene_start"]).abs()
    d_end = (eqtl["eQTL_position"] - eqtl["gene_end"]).abs()
    eqtl["eQTL_label"] = np.where(
        same_chrom & ((d_start < args.cis_distance) | (d_end < args.cis_distance)), "cis", "trans"
    )
    eqtl["gene_label"] = np.where(eqtl["gene_key"].isin(detox_genes), "detox", "non-detox")
    eqtl["detox_family"] = eqtl["gene_key"].map(detox_map).fillna("")
    eqtl["gene"] = eqtl["gene_key"]
    eqtl = eqtl.rename(columns={"FDR": "adj-p"})
    keep = [
        "gene",
        "gene_key",
        "SNP",
        "eQTL_chromosome",
        "eQTL_start",
        "eQTL_end",
        "eQTL_position",
        "gene_chromosome",
        "gene_start",
        "gene_end",
        "beta",
        "t-stat",
        "p-value",
        "adj-p",
        "eQTL_label",
        "gene_label",
        "detox_family",
    ]
    eqtl_out = eqtl[keep].sort_values(["gene_key", "SNP"])
    eqtl_out.to_csv(outdir / "eqtl_table.tsv", sep="\t", index=False)

    lengths = recomb_summary["lengths"]

    # ------------------------------------------------------------------ Fig 2c hotspots
    trans = eqtl[eqtl["eQTL_label"] == "trans"].copy()
    trans["Window_start"] = (trans["eQTL_position"] // args.hotspot_window) * args.hotspot_window
    win_rows = []
    for chrom in CHROM_ORDER:
        length = int(lengths.get(chrom, 0))
        sub = trans[trans["eQTL_chromosome"] == chrom]
        for start in range(0, length, args.hotspot_window):
            end = min(start + args.hotspot_window, length)
            sel = sub[sub["Window_start"] == start]
            up = int((sel["beta"] > 0).sum())
            down = int((sel["beta"] < 0).sum())
            win_rows.append(
                {
                    "Chromosome": chrom,
                    "Window_start": start,
                    "Window_end": end,
                    "up-regulated_genes": up,
                    "down-regulated_genes": down,
                    "total_genes": up + down,
                }
            )
    windows = pd.DataFrame(win_rows)
    windows.to_csv(outdir / "trans_window_counts.tsv", sep="\t", index=False)

    hot = windows[windows["total_genes"] >= args.hotspot_min_trans].copy()
    hot = hot.sort_values(["Chromosome", "Window_start"])
    merged = []
    for chrom, grp in hot.groupby("Chromosome"):
        current = None
        for _, row in grp.iterrows():
            if current is None:
                current = dict(row)
            elif row["Window_start"] == current["Window_end"]:
                current["Window_end"] = row["Window_end"]
                current["total_genes"] += row["total_genes"]
                current["up-regulated_genes"] += row["up-regulated_genes"]
                current["down-regulated_genes"] += row["down-regulated_genes"]
            else:
                merged.append(current)
                current = dict(row)
        if current is not None:
            merged.append(current)
    hotspots = pd.DataFrame(merged)
    if not hotspots.empty:
        hotspots = hotspots.sort_values("total_genes", ascending=False).reset_index(drop=True)
        hotspots.insert(0, "hotspot", [f"HS{i + 1}" for i in range(len(hotspots))])
    hotspots.to_csv(outdir / "hotspot_windows.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------ focus window
    # Auto focus is an exploratory analogue; it is not the paper's HS1 locus.
    if args.focus == "auto":
        if hotspots.empty:
            raise ValueError("no hotspot window found; use --focus manual")
        top = hotspots.iloc[0]
        focus_chrom = top["Chromosome"]
        focus_start = int(top["Window_start"])
        focus_end = int(top["Window_end"])
    else:
        focus_chrom = args.focus_chrom
        focus_start = args.focus_start
        focus_end = args.focus_end

    # ------------------------------------------------------------------ expression / genotype matrices
    expr = pd.read_table(args.expression, sep="\t", header=0, index_col=0)
    expr.index = [str(i).replace("gene:", "") for i in expr.index]
    expr = expr.select_dtypes(include=[np.number])

    bin_geno = pd.read_table(args.bin_genotype, sep="\t", header=0, index_col=0)
    bin_geno = bin_geno.select_dtypes(include=[np.number])

    common = sorted(set(expr.columns) & set(bin_geno.columns))
    expr = expr[common]
    bin_geno = bin_geno[common]

    def mean_by_genotype(gene: str, marker: str) -> tuple[float, float, float]:
        if gene not in expr.index or marker not in bin_geno.index:
            return (np.nan, np.nan, np.nan)
        values = expr.loc[gene].to_numpy(dtype=float)
        geno = bin_geno.loc[marker].to_numpy(dtype=float)
        ss = values[geno == 0]
        rs = values[geno == 1]
        if len(ss) == 0 or len(rs) == 0:
            return (np.nan, np.nan, np.nan)
        mean_ss = float(np.mean(ss))
        mean_rs = float(np.mean(rs))
        with np.errstate(invalid="ignore", divide="ignore"):
            lfc = float(np.log2(mean_rs / mean_ss)) if mean_ss > 0 else np.nan
        return (mean_ss, mean_rs, lfc)

    # ------------------------------------------------------------------ Fig 3c (focus window)
    focus_trans = trans[
        (trans["eQTL_chromosome"] == focus_chrom)
        & (trans["eQTL_position"] >= focus_start)
        & (trans["eQTL_position"] < focus_end)
    ].copy()
    rows = []
    for rec in focus_trans.itertuples(index=False):
        mean_ss, mean_rs, lfc = mean_by_genotype(rec.gene_key, rec.SNP)
        rows.append(
            {
                "gene": rec.gene_key,
                "eQTL_genotype_bin_": f"{rec.eQTL_chromosome}:{rec.eQTL_start}-{rec.eQTL_end}",
                "marker": rec.SNP,
                "bin_midpoint": rec.eQTL_position,
                "Mean_exp_SS_": mean_ss,
                "Mean_exp_RS_": mean_rs,
                "log2FC_RS_vs._SS_": lfc,
                "detox_family_name_": rec.detox_family,
                "gene_label": rec.gene_label,
            }
        )
    hs_rows = pd.DataFrame(rows)
    if not hs_rows.empty:
        hs_rows = hs_rows.sort_values(["eQTL_genotype_bin_", "gene"])
    hs_rows.to_csv(outdir / "hs1_log2fc.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------ Fig 4a (focus window, cis + trans)
    focus_genes = set(focus_trans["gene_key"])
    cis_in_focus = eqtl[
        (eqtl["eQTL_label"] == "cis") & (eqtl["gene_key"].isin(focus_genes))
    ]
    rows = []
    for rec in cis_in_focus.itertuples(index=False):
        trans_hit = focus_trans[focus_trans["gene_key"] == rec.gene_key]
        if trans_hit.empty:
            continue
        t = trans_hit.sort_values("adj-p").iloc[0]
        mean_ss, mean_rs, lfc = mean_by_genotype(rec.gene_key, t["SNP"])
        rows.append(
            {
                "gene": rec.gene_key,
                "eQTL": f"{t['eQTL_chromosome']}:{int(t['eQTL_start'])}-{int(t['eQTL_end'])}",
                "trans_bin_start": int(t["eQTL_start"]),
                "trans_bin_end": int(t["eQTL_end"]),
                "trans_bin_mid": int(t["eQTL_position"]),
                "gene_chromosome": rec.gene_chromosome,
                "gene_start": rec.gene_start,
                "gene_end": rec.gene_end,
                "cis_bin_start": rec.eQTL_start,
                "cis_bin_end": rec.eQTL_end,
                "cis_bin_mid": rec.eQTL_position,
                "detox_family_name_": rec.detox_family,
                "gene_label": rec.gene_label,
                "Cis_effect": "cis+" if rec.beta > 0 else "cis-",
                "Trans_effect": "trans+" if t["beta"] > 0 else "trans-",
                "Mean_exp_SS_": mean_ss,
                "Mean_exp_RS_": mean_rs,
                "log2FC_RS_vs._SS_": lfc,
                "cis_marker": rec.SNP,
                "trans_marker": t["SNP"],
            }
        )
    circle = pd.DataFrame(rows)
    circle.to_csv(outdir / "fig4a_circle.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------ Fig 4b (epistasis)
    focus_gene_rows = detox[detox["name"].astype(str) == args.focus_gene]
    if focus_gene_rows.empty:
        focus_gene_rows = detox[detox["name"].astype(str).str.contains(args.focus_gene, na=False)]
    focus_gene_key = (
        focus_gene_rows.iloc[0]["gene_key"] if not focus_gene_rows.empty else args.focus_gene
    )
    cis_hit = eqtl[
        (eqtl["eQTL_label"] == "cis") & (eqtl["gene_key"] == focus_gene_key)
    ].sort_values("adj-p")
    cis_marker = cis_hit.iloc[0]["SNP"] if not cis_hit.empty else ""
    local_marker = cis_marker
    local_basis = "significant cis eQTL"
    if not local_marker:
        gene_pos = genes[genes["gene_key"] == focus_gene_key]
        if not gene_pos.empty:
            gene_row = gene_pos.iloc[0]
            midpoint = (gene_row["gene_start"] + gene_row["gene_end"]) / 2
            local_bins = bins[bins["chromosome"] == gene_row["gene_chromosome"]]
            containing = local_bins[(local_bins["bin_start"] <= midpoint) &
                                    (local_bins["bin_end"] >= midpoint)]
            if not containing.empty:
                local_marker = containing.iloc[0]["marker"]
                local_basis = "gene-overlapping genotype bin; no significant cis eQTL"
    if not focus_trans.empty:
        counts = focus_trans.groupby("SNP").size().sort_values(ascending=False)
        trans_marker = counts.index[0]
    else:
        trans_marker = ""
    rows = []
    if local_marker and trans_marker and focus_gene_key in expr.index:
        col_index = {sample: i for i, sample in enumerate(common)}
        cis_geno = bin_geno.loc[local_marker].to_numpy(dtype=float)
        trans_geno = bin_geno.loc[trans_marker].to_numpy(dtype=float)
        values = expr.loc[focus_gene_key].to_numpy(dtype=float)
        for sample in common:
            i = col_index[sample]
            if np.isnan(cis_geno[i]) or np.isnan(trans_geno[i]):
                continue
            rows.append(
                {
                    "library": sample,
                    f"{args.focus_gene}_{'cis' if cis_marker else 'local'}_": "RS" if cis_geno[i] == 1 else "SS",
                    "Focus_trans_": "RS" if trans_geno[i] == 1 else "SS",
                    "normalized_expression": float(values[i]),
                }
            )
    fig4b = pd.DataFrame(rows)
    fig4b.to_csv(outdir / "fig4b_epistasis_boxplot.tsv", sep="\t", index=False)

    summary = {
        "families": len(samples),
        "samples_with_expression": len(common),
        "total_recombination_events": recomb_summary["total_recombination_events"],
        "median_recombination_per_chrom": recomb_summary["median_recombination_per_chrom"],
        "bins": int(len(bins)),
        "eQTLs": int(len(eqtl_out)),
        "cis": int((eqtl_out["eQTL_label"] == "cis").sum()),
        "trans": int((eqtl_out["eQTL_label"] == "trans").sum()),
        "detox_eQTLs": int((eqtl_out["gene_label"] == "detox").sum()),
        "hotspots": int(len(hotspots)),
        "focus_gene": focus_gene_key,
        "focus_gene_name": args.focus_gene,
        "cis_marker": cis_marker,
        "local_marker": local_marker,
        "local_marker_basis": local_basis,
        "trans_marker": trans_marker,
        "focus_window": f"{focus_chrom}:{focus_start}-{focus_end}",
        "focus_mode": args.focus,
        "focus_associations": len(focus_trans),
        "focus_unique_genes": int(focus_trans["gene_key"].nunique()),
        "circle_genes": int(circle["gene"].nunique()) if not circle.empty else 0,
        "boxplot_interpretation": "Descriptive genotype groups; no interaction test performed",
    }
    (outdir / "figure_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


def chisq_stat(row: np.ndarray) -> float:
    """Chi-square goodness of fit of an SS:RS = 1:1 expectation."""
    total = float(row.sum())
    if total == 0:
        return np.nan
    expected = total / 2.0
    return float(((row - expected) ** 2 / expected).sum())


def chi2_sf_1df(stat: float) -> float:
    """Survival function of the chi-square distribution with one degree of freedom."""
    if stat is None or (isinstance(stat, float) and math.isnan(stat)):
        return float("nan")
    if stat <= 0:
        return 1.0
    return math.erfc(math.sqrt(stat / 2.0))


if __name__ == "__main__":
    main()
