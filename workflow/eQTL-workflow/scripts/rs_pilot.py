#!/usr/bin/env python
"""Isolated SNP cleaning, recounting and alignment for a fixed 32-family pilot."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time

import numpy as np
import pandas as pd
import pysam
from rs_pilot_model import CHROMS, SEED
import yaml

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = next(p for p in SCRIPT_DIR.parents if (p / "pixi.toml").exists())
DEFAULT_INSTANCE = ROOT / "workflow/eQTL-workflow_20261106"
CONFIG = Path(os.environ.get("RS_PILOT_CONFIG", DEFAULT_INSTANCE / "config/experiments/rs-pilot.yaml"))
WORK = DEFAULT_INSTANCE / "work/tu-eqtl"
OUT = WORK / "rs_optimization_pilot"
RESULTS = DEFAULT_INSTANCE / "results/tu-eqtl/rs_optimization_pilot"
SAMPLES_TABLE = DEFAULT_INSTANCE / "config/samples.tu-eqtl.tsv"
METHODS = ["strict_current", "controlled", "current_wasp", "controlled_wasp"]


def _resolve_path(value, default: Path) -> Path:
    if not value:
        return default
    path = Path(value)
    return path if path.is_absolute() else ROOT / path


def configure(config_path=None):
    """Load instance paths (work_dir, results_dir, samples_table) from rs-pilot YAML."""
    global CONFIG, WORK, OUT, RESULTS, SAMPLES_TABLE
    if config_path is not None:
        CONFIG = Path(config_path)
    if CONFIG.is_file():
        cfg = yaml.safe_load(CONFIG.read_text()) or {}
        WORK = _resolve_path(cfg.get("work_dir"), DEFAULT_INSTANCE / "work/tu-eqtl")
        OUT = WORK / "rs_optimization_pilot"
        RESULTS = _resolve_path(cfg.get("results_dir"), DEFAULT_INSTANCE / "results/tu-eqtl/rs_optimization_pilot")
        SAMPLES_TABLE = _resolve_path(cfg.get("samples_table"), DEFAULT_INSTANCE / "config/samples.tu-eqtl.tsv")


def _tool(name: str) -> str:
    found = shutil.which(name)
    if not found:
        raise FileNotFoundError(
            f"{name} not found on PATH; run via rs_pilot.smk --use-conda (envs/align.yaml)"
        )
    return found


configure()


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n")


def load_config():
    cfg = yaml.safe_load(CONFIG.read_text())
    ids = cfg["samples"]
    if (len(ids) != 32 or len(set(ids)) != 32 or cfg.get("allow_full_cohort") is not False
            or len(cfg["training"]) != 24 or len(cfg["validation"]) != 8
            or set(cfg["training"]) & set(cfg["validation"])
            or set(cfg["training"] + cfg["validation"]) != set(ids)):
        raise ValueError("configuration must lock exactly 32 pilot families (24/8)")
    return cfg


def require_sample(sample):
    if sample not in load_config()["samples"]:
        raise ValueError(f"sample outside locked pilot: {sample}")


def select():
    if CONFIG.exists():
        load_config()
        print("Existing locked configuration retained", flush=True)
        return
    audit = pd.read_table(WORK / "diagnostics/rs_bias_20261028/sample_audit.tsv")
    meta = pd.read_table(SAMPLES_TABLE)
    df = meta[meta.role.eq("f3")][["sample", "batch"]].merge(audit, on="sample", validate="one_to_one")
    df["band"] = pd.cut(df.unique_pct, [-1, 50, 80, 101], right=False, labels=["low", "mid", "high"]).astype(str)
    df["number"] = df["sample"].str.rsplit("_", n=1).str[-1].astype(int)
    df = df.sort_values("number").set_index("sample", drop=False)
    rng = np.random.default_rng(SEED)
    required = ["G295_1", "G295_2", "G295_3", "G295_15", "G295_34",
                "G295_107", "G295_210", "G295_483", "G295_484"]
    chosen = required.copy()
    groups = list(df.groupby(["batch", "band"], observed=True, sort=True))
    for _, group in groups:
        if not set(chosen) & set(group.index):
            chosen.append(str(rng.choice(group.index)))
    features = df[["unique_pct", "median_depth"]].rank(pct=True).to_numpy()
    while len(chosen) < 32:
        loc = df.index.get_indexer(chosen)
        distance = ((features[:, None] - features[loc]) ** 2).sum(axis=2).min(axis=1)
        distance[loc] = -1
        chosen.append(str(df.index[np.argmax(distance)]))
    chosen = sorted(chosen, key=lambda s: int(s.split("_")[-1]))
    # Reserve one validation family from every delivery batch, then one extra.
    validation = []
    for _, group in df.loc[chosen].groupby("batch", sort=True):
        validation.append(str(rng.choice(group.index)))
    remaining = [s for s in chosen if s not in validation]
    validation.append(str(rng.choice(remaining)))
    cfg = dict(seed=SEED, allow_full_cohort=False, samples=chosen,
               training=[s for s in chosen if s not in validation], validation=validation,
               mapping_methods=METHODS, partition="gpu-cpu", threads=8, memory_mb=16000)
    CONFIG.write_text(yaml.safe_dump(cfg, sort_keys=False))
    OUT.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    selected = df.loc[chosen].drop(columns=["number"]).copy()
    selected["split"] = np.where(selected["sample"].isin(validation), "validation", "training")
    selected.to_csv(OUT / "samples.tsv", sep="\t", index=False)
    shutil.copy2(OUT / "samples.tsv", RESULTS / "samples.tsv")
    print(selected[["sample", "batch", "unique_pct", "median_depth", "split"]].to_string(index=False))


def gene_groups():
    genes = defaultdict(list)
    with (WORK / "ref/Turticae.gtf").open() as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) == 9 and fields[0] in CHROMS and fields[2] == "gene":
                m = re.search(r'gene_id "([^"]+)"', fields[8])
                if m:
                    genes[fields[0]].append((int(fields[3]), int(fields[4]), m[1]))
    groups = {}
    for chrom, entries in genes.items():
        merged = []
        for start, end, gene in sorted(entries):
            if merged and start <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], end)
                merged[-1][2].append(gene)
            else:
                merged.append([start, end, [gene]])
        groups[chrom] = [(a, b, ";".join(sorted(names))) for a, b, names in merged]
    return genes, groups


def annotate_groups(frame, groups):
    result = np.full(len(frame), "", dtype=object)
    for chrom, sub in frame.groupby("CHROM", sort=False):
        entries = groups[chrom]
        starts = np.array([x[0] for x in entries])
        ends = np.array([x[1] for x in entries])
        positions = sub.POS.to_numpy()
        index = np.searchsorted(starts, positions, side="right") - 1
        valid = (index >= 0) & (positions <= ends[np.maximum(index, 0)])
        result[sub.index[valid]] = [entries[i][2] for i in index[valid]]
    return result


def prepare():
    cfg = load_config()
    OUT.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    genes, groups = gene_groups()
    rows = []
    with pysam.VariantFile(str(WORK / "snp/filtered.snp.vcf.gz")) as vcf:
        for chrom in CHROMS:
            for rec in vcf.fetch(chrom):
                row = dict(CHROM=chrom, POS=rec.pos, REF=rec.ref)
                valid = True
                for sample, label in [("22i", "R"), ("SSi", "S")]:
                    s = rec.samples[sample]
                    gt, ad = s["GT"], s.get("AD")
                    homo = len(gt) == 2 and gt[0] is not None and gt[0] == gt[1]
                    allele = rec.alleles[gt[0]] if homo else ""
                    dp, gq = s.get("DP") or 0, s.get("GQ") or 0
                    purity = ad[gt[0]] / sum(ad) if homo and ad and sum(ad) else 0
                    row.update({label: allele, label+"_DP": dp, label+"_GQ": gq, label+"_purity": purity})
                    valid &= homo and allele in "ACGT" and len(allele) == 1 and dp >= 10 and gq >= 30 and purity >= .98
                row["selected"] = bool(valid and row["R"] != row["S"] and rec.ref in "ACGT" and len(rec.ref) == 1)
                rows.append(row)
    panel = pd.DataFrame(rows)
    panel["group"] = annotate_groups(panel, groups)
    # Historical contradiction examples are annotations, not frequency filters.
    contrasts = pd.read_table(WORK / "diagnostics/rs_deep_20261029/nearby_marker_contrasts.tsv")
    flagged = set(zip(contrasts.CHROM, contrasts.low_POS)) | set(zip(contrasts.CHROM, contrasts.high_POS))
    panel["prior_contrast_flag"] = [(c, p) in flagged for c, p in zip(panel.CHROM, panel.POS)]
    complex_pos = defaultdict(list)
    with pysam.VariantFile(str(WORK / "snp/SNP.raw.vcf.gz")) as vcf:
        for rec in vcf:
            if rec.chrom in CHROMS and any(len(a) != 1 or a not in "ACGT" for a in rec.alleles):
                complex_pos[rec.chrom].extend([rec.pos, rec.pos + len(rec.ref) - 1])
    panel["near_complex_5bp"] = False
    for chrom, sub in panel.groupby("CHROM"):
        positions = np.array(sorted(complex_pos[chrom]))
        if len(positions):
            p = sub.POS.to_numpy()
            near = (np.searchsorted(positions, p+5, "right") - np.searchsorted(positions, p-5, "left")) > 0
            panel.loc[sub.index, "near_complex_5bp"] = near
    panel.to_csv(OUT / "marker_audit.tsv.gz", sep="\t", index=False)
    clean = panel[panel.selected].copy().reset_index(drop=True)
    clean.to_csv(OUT / "markers.tsv.gz", sep="\t", index=False)
    with (OUT / "wasp.vcf").open("w") as f:
        f.write("##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Synthetic R/S genotype for allele swapping\">\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tR_S_swap\n")
        for rec in clean.itertuples():
            alleles = [rec.REF] + sorted({rec.R, rec.S} - {rec.REF})
            gt = f"{alleles.index(rec.R)}/{alleles.index(rec.S)}"
            f.write(f"{rec.CHROM}\t{rec.POS}\t.\t{rec.REF}\t{','.join(alleles[1:])}\t.\tPASS\t.\tGT\t{gt}\n")
    # Frozen training-only novel junction catalogue plus the existing GTF index.
    supports = Counter()
    junction_rows = []
    original_genes = {c: sorted(v) for c, v in genes.items()}
    def common_gene(chrom, start, end):
        return [g for a, b, g in original_genes.get(chrom, [])
                if a <= start-1 <= b and a <= end+1 <= b]
    for sample in cfg["training"]:
        sj = pd.read_table(WORK / f"star/{sample}/{sample}SJ.out.tab", header=None)
        sj = sj[(sj[4].between(1, 6)) & (sj[6] >= 5) & (sj[8] >= 12) & ((sj[2]-sj[1]+1) <= 30000)]
        for c, a, b, strand, motif, annotated, unique, multi, overhang in sj.itertuples(index=False, name=None):
            supports[(c, a, b, strand)] += 1
    for (c, a, b, strand), n in sorted(supports.items()):
        names = common_gene(c, a, b)
        junction_rows.append(dict(CHROM=c, start=a, end=b, strand=strand, training_families=n,
                                  common_genes=";".join(names), retained=n >= 3 and bool(names)))
    j = pd.DataFrame(junction_rows)
    j.to_csv(OUT / "junction_audit.tsv.gz", sep="\t", index=False)
    j[j.retained][["CHROM", "start", "end", "strand"]].to_csv(OUT / "controlled_sj.tsv", sep="\t", index=False, header=False)
    for name in ["samples.tsv", "marker_audit.tsv.gz", "junction_audit.tsv.gz"]:
        shutil.copy2(OUT / name, RESULTS / name)
    write_json(OUT / "prepared.json", dict(samples=32, training=24, validation=8,
               all_markers=len(panel), strict_markers=len(clean),
               controlled_junctions=int(j.retained.sum()), config=cfg,
               reference_sha256=hashlib.sha256((WORK / "ref/Turticae.fa").read_bytes()).hexdigest()))
    print("prepared", len(clean), "markers", int(j.retained.sum()), "junctions", flush=True)


def count_site(bam, chrom, pos, r, s, wasp=False, stats=None):
    """Count one vote per fragment; overlapping-mate disagreement is discarded."""
    for col in bam.pileup(chrom, pos-1, pos, truncate=True, stepper="nofilter",
                          min_base_quality=0, ignore_overlaps=False, max_depth=1000000):
        if col.reference_pos == pos-1:
            return count_column(col, r, s, wasp, stats)
    return 0, 0, 0, 0


def count_column(col, r, s, wasp=False, stats=None):
    hits = {}
    for pile in col.pileups:
        if pile.query_position is None:
            if stats is not None:
                stats["overlapping_alignment_observations"] += 1
                stats["drop_deletion_skip"] += 1
            continue
        read = pile.alignment
        reason = None
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_qcfail:
            reason = "flags"
        elif read.is_duplicate:
            reason = "marked_duplicate"
        elif not read.is_proper_pair or read.mapping_quality < 20:
            reason = "pair_mapq"
        elif not read.has_tag("NH") or read.get_tag("NH") != 1:
            reason = "NH"
        elif read.query_qualities[pile.query_position] < 30:
            reason = "BQ"
        elif wasp and (not read.has_tag("vW") or read.get_tag("vW") != 1):
            reason = f"WASP_{read.get_tag('vW') if read.has_tag('vW') else 'missing'}"
        if stats is not None:
            stats["overlapping_alignment_observations"] += 1
        if reason:
            if stats is not None:
                stats["drop_"+reason] += 1
            continue
        base = read.query_sequence[pile.query_position]
        name = read.query_name
        hits[name] = base if name not in hits or hits[name] == base else "CONFLICT"
    bases = Counter(hits.values())
    c1, c2, conflict = bases[r], bases[s], bases["CONFLICT"]
    other = sum(bases.values()) - c1 - c2 - conflict
    if stats is not None:
        stats.update(accepted_fragment_site_observations=sum(bases.values())-conflict,
                     discordant_fragment_site_observations=conflict)
    return c1, c2, other, conflict


def count_chromosome(task):
    path, chrom, sub, wasp = task
    started = time.monotonic()
    lookup = {int(row.POS)-1: (j, row.R, row.S) for j, row in enumerate(sub.itertuples())}
    counts = np.zeros((len(sub), 4), dtype=int)
    stats = Counter()
    with pysam.AlignmentFile(str(path), "rb") as bam:
        for col in bam.pileup(chrom, int(sub.POS.min())-1, int(sub.POS.max()),
                              truncate=True, stepper="nofilter", min_base_quality=0,
                              ignore_overlaps=False, max_depth=1000000):
            hit = lookup.get(col.reference_pos)
            if hit is not None:
                i, r, s = hit
                counts[i] = count_column(col, r, s, wasp, stats)
    return chrom, sub.index.to_numpy(), counts, stats, time.monotonic()-started


def recount(sample, method, path):
    require_sample(sample)
    folder = OUT / "counts" / method
    folder.mkdir(parents=True, exist_ok=True)
    target = folder / f"{sample}.tsv.gz"
    if target.exists() and target.with_suffix(".json").exists():
        return
    panel = pd.read_table(OUT / "markers.tsv.gz", keep_default_na=False)
    counts = np.zeros((len(panel), 4), dtype=int)
    stats = Counter()
    started = time.monotonic()
    tasks = [(path, chrom, sub, method.endswith("wasp")) for chrom, sub in panel.groupby("CHROM", sort=False)]
    with ProcessPoolExecutor(max_workers=3) as pool:
        for chrom, indices, values, subtotal, seconds in pool.map(count_chromosome, tasks):
            counts[indices] = values
            stats.update(subtotal)
            print(sample, method, chrom, round(seconds), "s", flush=True)
    panel[["count1", "count2", "other", "conflict"]] = counts
    panel.to_csv(target, sep="\t", index=False)
    write_json(target.with_suffix(".json"), dict(sample=sample, method=method,
               seconds=time.monotonic()-started, observation_counts=dict(stats),
               allele_counts=counts.sum(axis=0).tolist()))


def strict(sample):
    require_sample(sample)
    recount(sample, "strict_current", WORK / f"star/{sample}/{sample}.sort.bam")
    from allele2genotype import assign_genotype
    counts = pd.read_table(OUT / f"counts/strict_current/{sample}.tsv.gz")
    geno = assign_genotype(counts, "count1")
    geno.to_csv(OUT / f"counts/strict_current/{sample}.geno.tsv", sep="\t", index=False)
    folder = OUT / "strict_blocks"
    folder.mkdir(exist_ok=True)
    with (folder / f"{sample}.log").open("w") as f:
        subprocess.run([sys.executable, str(SCRIPT_DIR / "genotype_block.py"),
                        "-count", str(OUT / f"counts/strict_current/{sample}.geno.tsv"),
                        "-chrLen", str(WORK / "ref/chrlen.txt"), "-dilute", "-dilute_step", "100",
                        "-extension_SNP", "10", "-extension_range", "250000",
                        "--seed", "20261007", "-O", str(folder / sample)],
                       stdout=f, stderr=subprocess.STDOUT, check=True)
    write_json(OUT / f"strict_{sample}.done.json", dict(sample=sample, completed=True))


def fetch(sample):
    require_sample(sample)
    from fetch_rustfs import fetch_read
    source = pd.read_table(SAMPLES_TABLE, keep_default_na=False).set_index("sample").loc[sample]
    folder = OUT / "fastq"
    folder.mkdir(exist_ok=True)
    receipt_path = folder / f"{sample}.json"
    if receipt_path.exists() and all((folder / f"{sample}_R{i}.fq.gz").exists() for i in (1, 2)):
        return
    receipt = {"sample": sample}
    for i in (1, 2):
        receipt[f"R{i}"] = fetch_read(source[f"fq{i}"].split(";"), source[f"md5_{i}"].split(";"),
                                     folder / f"{sample}_R{i}.fq.gz", str(Path.home() / ".local/bin/rc"))
    write_json(receipt_path, receipt)


def remap(sample, method):
    require_sample(sample)
    if method not in METHODS[1:]:
        raise ValueError("unknown remapping method")
    target = OUT / f"counts/{method}/{sample}.tsv.gz"
    if target.exists() and target.with_suffix(".json").exists():
        return
    logdir = OUT / f"align_logs/{method}/{sample}"
    logdir.mkdir(parents=True, exist_ok=True)
    (OUT / "tmp").mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=f"{method}_{sample}_", dir=OUT / "tmp") as tmp:
        d = Path(tmp)
        prefix = str(d / "STAR_")
        cmd = [_tool("STAR"), "--genomeDir", str(WORK / "ref/star_index"),
               "--readFilesIn", *[str(OUT / f"fastq/{sample}_R{i}.fq.gz") for i in (1, 2)],
               "--readFilesCommand", "zcat", "--alignIntronMax", "30000", "--runThreadN", "8",
               "--outSAMtype", "BAM", "Unsorted", "--outSAMattributes", "NH", "HI", "AS", "nM", "jI", "jM",
               "--outFileNamePrefix", prefix, "--outTmpDir", str(d / "tmp"),
               "--outSAMattrRGline", f"ID:{sample}", f"SM:{sample}", "PL:ILLUMINA"]
        if method.startswith("controlled"):
            cmd += ["--sjdbFileChrStartEnd", str(OUT / "controlled_sj.tsv"), "--sjdbOverhang", "149"]
        else:
            cmd += ["--twopassMode", "Basic"]
        if method.endswith("wasp"):
            cmd += ["--varVCFfile", str(OUT / "wasp.vcf"), "--waspOutputMode", "SAMtag"]
            # Add vW to the existing attribute list, before the next option.
            idx = cmd.index("--outFileNamePrefix")
            cmd.insert(idx, "vW")
        write_json(logdir / "command.json", dict(command=cmd, sample=sample, method=method))
        with (logdir / "stdout.log").open("w") as log:
            subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
            subprocess.run([_tool("samtools"), "sort", "-@", "7", "-m", "512M",
                            "-T", str(d / "sort"), "-o", str(d / "sorted.bam"),
                            prefix+"Aligned.out.bam"], stdout=log, stderr=subprocess.STDOUT, check=True)
            subprocess.run([_tool("samtools"), "index", str(d / "sorted.bam")],
                           stdout=log, stderr=subprocess.STDOUT, check=True)
        for suffix in ["Log.out", "Log.final.out", "SJ.out.tab"]:
            p = Path(prefix+suffix)
            if p.exists():
                shutil.copy2(p, logdir / suffix)
        recount(sample, method, d / "sorted.bam")


def sample_job(sample):
    require_sample(sample)
    if not (OUT / f"strict_{sample}.done.json").exists():
        strict(sample)
    fetch(sample)
    for method in METHODS[1:]:
        remap(sample, method)
    write_json(OUT / f"sample_{sample}.done.json", dict(sample=sample, completed=True))


def preflight(sample):
    require_sample(sample)
    folder = OUT / "wasp_preflight"
    folder.mkdir(exist_ok=True)
    cmd = [_tool("STAR"), "--genomeDir", str(WORK / "ref/star_index"),
           "--readFilesIn", *[str(OUT / f"fastq/{sample}_R{i}.fq.gz") for i in (1, 2)],
           "--readFilesCommand", "zcat", "--readMapNumber", "10000",
           "--alignIntronMax", "30000", "--runThreadN", "8", "--outSAMtype", "BAM", "Unsorted",
           "--outSAMattributes", "NH", "HI", "AS", "nM", "vW",
           "--outFileNamePrefix", str(folder / "STAR_"), "--outTmpDir", str(folder / "tmp"),
           "--sjdbFileChrStartEnd", str(OUT / "controlled_sj.tsv"), "--sjdbOverhang", "149",
           "--varVCFfile", str(OUT / "wasp.vcf"), "--waspOutputMode", "SAMtag"]
    with (folder / "stdout.log").open("w") as f:
        subprocess.run(cmd, check=True, stdout=f, stderr=subprocess.STDOUT)
    tags = Counter()
    with pysam.AlignmentFile(str(folder / "STAR_Aligned.out.bam"), "rb") as bam:
        for read in bam:
            tags[str(read.get_tag("vW")) if read.has_tag("vW") else "no_overlap"] += 1
    if tags["1"] == 0:
        raise ValueError("WASP preflight produced no passing alignments")
    write_json(folder / "passed.json", dict(sample=sample, input_pairs=10000, tag_counts=dict(tags)))
    print(tags, flush=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", help="Path to rs-pilot.yaml configuration")
    p.add_argument("stage", choices=["select", "prepare", "strict", "fetch", "remap", "sample", "preflight"])
    p.add_argument("--sample")
    p.add_argument("--method")
    args = p.parse_args()
    if args.config:
        configure(args.config)
    if args.stage == "select":
        select()
    elif args.stage == "prepare":
        prepare()
    elif args.stage == "remap":
        remap(args.sample, args.method)
    else:
        {"strict": strict, "fetch": fetch, "sample": sample_job, "preflight": preflight}[args.stage](args.sample)


if __name__ == "__main__":
    main()
