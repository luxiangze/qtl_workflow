#!/usr/bin/env python
"""Calibrate the pilot model without using the observed population RS fraction."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import shutil
import time

import numpy as np
import pandas as pd
import rs_pilot
from rs_pilot import METHODS, OUT, RESULTS, WORK, load_config, write_json
from rs_pilot_model import (
    CHROMS,
    SEED,
    block_at,
    call_states,
    emission,
    forward_backward,
    infer,
    parameter_grid,
    select_evidence,
    simulated_blocks,
    summarize_calls,
)

HMM_NAMES = {"strict_current": "hmm_current", "controlled": "hmm_controlled",
             "current_wasp": "hmm_current_wasp", "controlled_wasp": "hmm_controlled_wasp"}


def prepare_evidence():
    data = {}
    for method in METHODS:
        for sample in load_config()["samples"]:
            counts = pd.read_table(OUT / f"counts/{method}/{sample}.tsv.gz", keep_default_na=False)
            for depth in (10, 20):
                data[(method, sample, depth)] = select_evidence(counts, depth)
    return data


def simulations(data):
    rng = np.random.default_rng(SEED)
    depths = np.concatenate([df.depth.to_numpy() for (method, sample, depth), df in data.items()
                             if method == "strict_current" and depth == 10
                             and sample in load_config()["training"]])
    depths = np.minimum(depths, 50)
    scenarios = []
    # Known truth includes skewed segregation as well as the 1:1 reference.
    for pi in (.2, .5, .8):
        for mu in (.1, .25, .5, .005):
            for replicate in range(8):
                pos = np.arange(1, 30000001, 20000)
                truth = simulated_blocks(len(pos), pi, rng)
                n = rng.choice(depths, size=len(pos)).astype(int)
                af = np.where(truth == 1,
                              rng.beta(mu*20, (1-mu)*20, len(pos)),
                              rng.beta(1, 199, len(pos)))
                r = rng.binomial(n, af)
                missing = (rng.random(len(pos)) < .2) | ((pos > 12000000) & (pos < 13000000))
                n[missing], r[missing] = 0, 0
                scenarios.append(dict(pi=pi, mu=mu, replicate=replicate,
                                      pos=pos, n=n, r=r, truth=truth))
    rows = []
    for k, params in enumerate(parameter_grid()):
        for s in scenarios:
            use = s["n"] >= params["min_depth"]
            logs = np.zeros((len(use), 2))
            logs[use, 0] = emission(s["r"][use], s["n"][use], .005, 200)
            logs[use, 1] = emission(s["r"][use], s["n"][use], params["rs_mean"], params["concentration"])
            p, _ = forward_backward(s["pos"], logs, params["rate"])
            observed = s["pos"][use]
            support = np.searchsorted(observed, s["pos"]+250000, "right") - np.searchsorted(
                observed, s["pos"]-250000, "left")
            calls = call_states(p, support)
            for state in (0, 1):
                is_class = s["truth"] == state
                called = is_class & np.isfinite(calls)
                rows.append(dict(parameter=k, true_RS_fraction=s["pi"], RNA_R_mean=s["mu"],
                                 replicate=s["replicate"], true_state=state,
                                 total=int(is_class.sum()), called=int(called.sum()),
                                 errors=int((called & (calls != s["truth"])).sum())))
    table = pd.DataFrame(rows)
    table.to_csv(RESULTS / "simulation_results.tsv", sep="\t", index=False)
    aggregate = table[table.RNA_R_mean.ge(.1)].groupby(
        ["parameter", "true_RS_fraction", "RNA_R_mean", "true_state"]).agg(
        total=("total", "sum"), called=("called", "sum"), errors=("errors", "sum")).reset_index()
    aggregate["error_rate_called"] = aggregate.errors / aggregate.called.replace(0, np.nan)
    aggregate["call_rate"] = aggregate.called / aggregate.total
    aggregate.to_csv(RESULTS / "simulation_calibration.tsv", sep="\t", index=False)
    print("Simulation calibration complete", flush=True)
    return aggregate


def predictive_score(df, params):
    targets = df[df.heldout & df.depth.ge(20)]
    if not len(targets):
        return 0., 0, 0, 0
    post, support = infer(df, targets.POS.to_numpy(), params, holdout=True)
    l0 = emission(targets.r, targets.n, .005, 200)
    l1 = emission(targets.r, targets.n, params["rs_mean"], params["concentration"])
    pred = np.logaddexp(np.log1p(-np.minimum(post, 1-1e-15))+l0,
                        np.log(np.maximum(post, 1e-15))+l1)
    calls = call_states(post, support)
    fraction = targets.count1.to_numpy() / targets.depth.to_numpy()
    direct = np.full(len(targets), np.nan)
    direct[(targets.count1.to_numpy() == 0)] = 0
    direct[(targets.count1.to_numpy() >= 3) & (targets.count2.to_numpy() >= 3)
           & (fraction >= .1) & (fraction <= .9)] = 1
    adequate = np.isfinite(direct) & np.isfinite(calls)
    return -float(pred.sum()), len(targets), int(adequate.sum()), int((calls[adequate] != direct[adequate]).sum())


def calibrate(data, sim):
    cfg = load_config()
    rows = []
    parameters = list(parameter_grid())
    for i, params in enumerate(parameters):
        nll, n, compared, errors = 0., 0, 0, 0
        for sample in cfg["training"]:
            df = data[("strict_current", sample, params["min_depth"])]
            for _, sub in df.groupby("CHROM", sort=False):
                score = predictive_score(sub, params)
                nll += score[0]
                n += score[1]
                compared += score[2]
                errors += score[3]
        s = sim[sim.parameter.eq(i)]
        eligible = bool(len(s) == 18 and s.error_rate_called.le(.01).all() and s.called.gt(0).all())
        rows.append(dict(parameter=i, **params, heldout_gene_nll=nll/n if n else np.inf,
                         heldout_genes=n, compared_high_support=compared,
                         discordant_high_support=errors, simulation_pass=eligible,
                         maximum_simulation_error=float(s.error_rate_called.max())))
        print("parameter", i, rows[-1], flush=True)
    table = pd.DataFrame(rows)
    # Class-specific simulation calibration precedes held-out predictive fit.
    ranked = table.sort_values(["simulation_pass", "maximum_simulation_error", "heldout_gene_nll", "parameter"],
                               ascending=[False, True, True, True])
    eligible = table[table.simulation_pass]
    if len(eligible):
        ranked = eligible.sort_values(["heldout_gene_nll", "parameter"])
    chosen = ranked.iloc[0]
    params = parameters[int(chosen.parameter)]
    table["selected"] = table.parameter.eq(chosen.parameter)
    table.to_csv(RESULTS / "parameter_comparison.tsv", sep="\t", index=False)
    write_json(RESULTS / "selected_parameters.json",
               dict(parameters=params, parameter_index=int(chosen.parameter),
                    simulation_pass=bool(chosen.simulation_pass), selection_basis=[
                        "class-specific simulated conditional error <=1%",
                        "training-family held-out gene predictive negative log likelihood"],
                    population_RS_fraction_used_for_selection=False,
                    tie_break="parameter enumeration order", train=cfg["training"], validation=cfg["validation"]))
    simulated = pd.read_table(RESULTS / "simulation_results.tsv")
    rows = []
    for (prior, mean), group in simulated[simulated.parameter.eq(chosen.parameter)].groupby(
            ["true_RS_fraction", "RNA_R_mean"], sort=False):
        rs = group[group.true_state.eq(1)]
        ss = group[group.true_state.eq(0)]
        called = group.called.sum()
        called_rs = rs.called.sum()-rs.errors.sum()+ss.errors.sum()
        rows.append(dict(true_RS_fraction=prior, RNA_R_mean=mean,
                         realized_true_RS_fraction=rs.total.sum()/group.total.sum(),
                         inferred_RS_fraction=called_rs/called if called else np.nan,
                         call_rate=called/group.total.sum(),
                         SS_error=ss.errors.sum()/ss.called.sum() if ss.called.sum() else np.nan,
                         RS_error=rs.errors.sum()/rs.called.sum() if rs.called.sum() else np.nan,
                         nominal_calibration=mean >= .1))
    pd.DataFrame(rows).to_csv(RESULTS / "simulation_selected_summary.tsv", sep="\t", index=False)
    return params


def validation(data, params):
    rows = []
    cfg = load_config()
    for method in METHODS:
        for sample in cfg["samples"]:
            df = data[(method, sample, params["min_depth"])]
            for chrom, sub in df.groupby("CHROM", sort=False):
                nll, n, compared, errors = predictive_score(sub, params)
                rows.append(dict(method=HMM_NAMES[method], sample=sample, chromosome=chrom,
                                 split="training" if sample in cfg["training"] else "validation",
                                 nll=nll, genes=n, compared=compared, discordant=errors))
    table = pd.DataFrame(rows)
    table["mean_nll"] = table.nll / table.genes.replace(0, np.nan)
    table["agreement_high_support"] = 1 - table.discordant / table.compared.replace(0, np.nan)
    table.to_csv(RESULTS / "heldout_gene_validation.tsv", sep="\t", index=False)


def block_stability(data, params):
    """Measure changes after withholding the same complete gene groups."""
    cfg = load_config()
    lengths = pd.read_table(WORK / "ref/chrlen.txt").set_index("chromosome").length.to_dict()
    rows = []
    for source in METHODS:
        for sample in cfg["samples"]:
            evidence = data[(source, sample, params["min_depth"])]
            for chrom in CHROMS:
                sub = evidence[evidence.CHROM.eq(chrom)]
                grid = np.arange(1, lengths[chrom]+1, 50000)
                p, support = infer(sub, grid, params)
                full = call_states(p, support)
                p, support = infer(sub, grid, params, holdout=True)
                reduced = call_states(p, support)
                common = np.isfinite(full) & np.isfinite(reduced)
                boundaries = []
                for states in (full, reduced):
                    known = np.flatnonzero(np.isfinite(states))
                    left, right = known[:-1], known[1:]
                    changed = ((states[left] != states[right])
                               & (grid[right]-grid[left] <= 500000))
                    boundaries.append(((grid[left[changed]]+grid[right[changed]])//2,
                                       states[left[changed]]))
                distances = []
                for boundary, direction in zip(*boundaries[0]):
                    matching = boundaries[1][0][boundaries[1][1] == direction]
                    if len(matching):
                        distances.append(int(np.min(np.abs(matching-boundary))))
                rows.append(dict(method=HMM_NAMES[source], sample=sample, chromosome=chrom,
                                 split="training" if sample in cfg["training"] else "validation",
                                 evidence_groups=len(sub), heldout_groups=int(sub.heldout.sum()),
                                 grid_points=len(grid), full_called=int(np.isfinite(full).sum()),
                                 heldout_called=int(np.isfinite(reduced).sum()),
                                 jointly_called=int(common.sum()),
                                 discordant=int((full[common] != reduced[common]).sum()),
                                 full_boundaries=len(boundaries[0][0]), heldout_boundaries=len(boundaries[1][0]),
                                 full_boundaries_with_neighbor_100kb=sum(d <= 100000 for d in distances),
                                 full_boundaries_with_neighbor_250kb=sum(d <= 250000 for d in distances)))
    table = pd.DataFrame(rows)
    table["full_call_rate"] = table.full_called / table.grid_points
    table["heldout_call_rate"] = table.heldout_called / table.grid_points
    table["agreement_on_common"] = 1-table.discordant/table.jointly_called.replace(0, np.nan)
    table.to_csv(RESULTS / "block_stability.tsv", sep="\t", index=False)


def blocks_and_calls(data, params):
    samples = load_config()["samples"]
    lengths = pd.read_table(WORK / "ref/chrlen.txt").set_index("chromosome").length.to_dict()
    grid_records, gene_records, transitions = [], [], []
    for sample in samples:
        baseline = pd.read_table(WORK / f"genotype/block/{sample}_genotype_block.txt")
        strict = pd.read_table(OUT / f"strict_blocks/{sample}.txt")
        for method, blocks in [("baseline", baseline), ("strict_blocks", strict)]:
            for chrom in CHROMS:
                positions = np.arange(1, lengths[chrom]+1, 50000)
                genotype = block_at(blocks, chrom, positions)
                grid_records.append(pd.DataFrame(dict(sample=sample, method=method, chromosome=chrom,
                                                      position=positions, genotype=genotype,
                                                      posterior_RS=np.nan, support_genes=np.nan)))
                sub = blocks[blocks.chromosome.eq(chrom)].sort_values("start")
                sub["genotype"] = pd.to_numeric(sub.genotype, errors="coerce")
                for left, right in zip(sub.itertuples(), list(sub.itertuples())[1:]):
                    if (left.genotype in (0, 1) and right.genotype in (0, 1)
                            and left.genotype != right.genotype and right.start == left.end+1):
                        transitions.append(dict(sample=sample, method=method, chromosome=chrom,
                                                breakpoint=int(left.end), left_marker=left.left,
                                                right_marker=left.right))
        for source in METHODS:
            method = HMM_NAMES[source]
            df = data[(source, sample, params["min_depth"])]
            for chrom in CHROMS:
                positions = np.arange(1, lengths[chrom]+1, 50000)
                sub = df[df.CHROM.eq(chrom)]
                p, support = infer(sub, positions, params)
                genotype = call_states(p, support)
                grid_records.append(pd.DataFrame(dict(sample=sample, method=method, chromosome=chrom,
                                                      position=positions, genotype=genotype,
                                                      posterior_RS=p, support_genes=support)))
                if len(sub):
                    p_gene, s_gene = infer(sub, sub.POS.to_numpy(), params)
                    g_gene = call_states(p_gene, s_gene)
                    genes = sub.copy()
                    genes["sample"], genes["method"] = sample, method
                    genes["posterior_RS"], genes["genotype"], genes["support_genes"] = p_gene, g_gene, s_gene
                    gene_records.append(genes)
                    known = np.flatnonzero(np.isfinite(g_gene))
                    for i, j in zip(known, known[1:]):
                        if (g_gene[i] != g_gene[j]
                                and sub.POS.iloc[j]-sub.POS.iloc[i] <= 500000):
                            left, right = int(sub.POS.iloc[i]), int(sub.POS.iloc[j])
                            transitions.append(dict(sample=sample, method=method, chromosome=chrom,
                                                    breakpoint=(left+right)//2, left_marker=left,
                                                    right_marker=right))
    calls = pd.concat(grid_records, ignore_index=True)
    calls.to_csv(RESULTS / "genotypes_50kb.tsv.gz", sep="\t", index=False)
    pd.concat(gene_records, ignore_index=True).to_csv(RESULTS / "gene_evidence_calls.tsv.gz", sep="\t", index=False)
    ratio = summarize_calls(calls, samples)
    ratio["cell_length"] = [min(50000, lengths[c]-p+1) for c, p in zip(ratio.chromosome, ratio.position)]
    ratio.to_csv(RESULTS / "genotype_ratio.tsv", sep="\t", index=False)
    pd.DataFrame(transitions).to_csv(RESULTS / "state_transitions.tsv", sep="\t", index=False)
    density_rows = []
    for method in calls.method.unique():
        for chrom in CHROMS:
            events = [r["breakpoint"] for r in transitions if r["method"] == method and r["chromosome"] == chrom]
            events = np.array(events)
            for start in range(0, lengths[chrom], 100000):
                end = min(start+200000, lengths[chrom])
                density_rows.append(dict(method=method, chromosome=chrom, start=start, end=end,
                                         events=int(((events > start) & (events <= end)).sum())))
    pd.DataFrame(density_rows).to_csv(RESULTS / "recombination_density.tsv", sep="\t", index=False)
    summary = []
    for (method, chrom), group in ratio.groupby(["method", "chromosome"], sort=False):
        w = group.cell_length.to_numpy()
        ss = float(np.sum(w * group.SS))
        rs = float(np.sum(w * group.RS))
        allbp = float(w.sum() * len(samples))
        valid = group.call_rate.ge(.8)
        close = group.RS_fraction.between(.4, .6) & valid
        summary.append(dict(method=method, chromosome=chrom, RS_fraction_length_weighted=rs/(ss+rs) if ss+rs else np.nan,
                            distance_to_50pct=abs(rs/(ss+rs)-.5) if ss+rs else np.nan,
                            call_rate_length_weighted=(ss+rs)/allbp, RS_lower=rs/allbp, RS_upper=(allbp-ss)/allbp,
                            length_callrate_ge80=int(w[valid].sum()),
                            length_RS40to60_and_callrate_ge80=int(w[close].sum()),
                            chromosome_length=int(w.sum())))
    pd.DataFrame(summary).to_csv(RESULTS / "chromosome_summary.tsv", sep="\t", index=False)
    family = calls.assign(is_called=calls.genotype.notna(), is_RS=calls.genotype.eq(1)).groupby(
        ["method", "sample", "chromosome"]).agg(
        grid_points=("genotype", "size"), called=("is_called", "sum"), RS=("is_RS", "sum")).reset_index()
    family["split"] = np.where(family["sample"].isin(load_config()["training"]), "training", "validation")
    family["call_rate"] = family.called/family.grid_points
    family["RS_fraction"] = family.RS/family.called.replace(0, np.nan)
    family.to_csv(RESULTS / "callability_by_family.tsv", sep="\t", index=False)
    # Matched callability separates changed genotype assignments from changed denominators.
    base = calls[calls.method.eq("baseline")].set_index(["sample", "chromosome", "position"])
    comparisons = []
    for method in HMM_NAMES.values():
        alt = calls[calls.method.eq(method)].set_index(["sample", "chromosome", "position"])
        joined = base[["genotype"]].join(alt[["genotype"]], lsuffix="_old", rsuffix="_new")
        for chrom, grp in joined.groupby(level="chromosome"):
            common = grp[np.isfinite(grp.genotype_old) & np.isfinite(grp.genotype_new)]
            weights = np.minimum(50000, lengths[chrom]-common.index.get_level_values("position")+1)
            comparisons.append(dict(method=method, chromosome=chrom, jointly_called=len(common),
                                    old_RS_on_common=float(np.average(common.genotype_old, weights=weights))
                                    if len(common) else np.nan,
                                    new_RS_on_common=float(np.average(common.genotype_new, weights=weights))
                                    if len(common) else np.nan,
                                    SS_to_RS=int(((common.genotype_old == 0) & (common.genotype_new == 1)).sum()),
                                    RS_to_SS=int(((common.genotype_old == 1) & (common.genotype_new == 0)).sum()),
                                    new_uncertain=int(grp.genotype_new.isna().sum())))
    pd.DataFrame(comparisons).to_csv(RESULTS / "matched_callability_comparison.tsv", sep="\t", index=False)
    return calls, ratio


def provenance():
    observations = []
    alignments = []
    for method in METHODS:
        for sample in load_config()["samples"]:
            path = OUT / f"counts/{method}/{sample}.tsv.json"
            info = json.loads(path.read_text())
            observations.append(dict(method=method, sample=sample, **info["observation_counts"],
                                     R_count=info["allele_counts"][0], S_count=info["allele_counts"][1],
                                     other_count=info["allele_counts"][2], conflict_count=info["allele_counts"][3]))
            log = (WORK / f"star/{sample}/{sample}Log.final.out" if method == "strict_current"
                   else OUT / f"align_logs/{method}/{sample}/Log.final.out")
            parsed = {}
            if log.exists():
                for line in log.read_text().splitlines():
                    if "|" in line:
                        k, v = line.split("|", 1)
                        parsed[k.strip()] = v.strip()
            alignments.append(dict(sample=sample, method=method, **parsed))
    pd.DataFrame(observations).fillna(0).to_csv(RESULTS / "count_filter_audit.tsv", sep="\t", index=False)
    pd.DataFrame(alignments).to_csv(RESULTS / "alignment_qc.tsv", sep="\t", index=False)
    markers = pd.read_table(OUT / "marker_audit.tsv.gz", keep_default_na=False)
    junctions = pd.read_table(OUT / "junction_audit.tsv.gz", keep_default_na=False)
    markers["near_splice_without_common_gene_150bp"] = False
    for chrom, sub in markers.groupby("CHROM", sort=False):
        suspect = junctions[junctions.CHROM.eq(chrom) & junctions.common_genes.eq("")]
        anchors = np.sort(np.r_[suspect.start.to_numpy()-1, suspect.end.to_numpy()+1])
        positions = sub.POS.to_numpy()
        markers.loc[sub.index, "near_splice_without_common_gene_150bp"] = (
            np.searchsorted(anchors, positions+150, "right")
            - np.searchsorted(anchors, positions-150, "left")) > 0
    markers[["CHROM", "POS", "R", "S", "selected", "near_complex_5bp", "prior_contrast_flag",
             "near_splice_without_common_gene_150bp"]].to_csv(
                 RESULTS / "marker_risk_annotations.tsv.gz", sep="\t", index=False)
    shutil.copy2(OUT / "prepared.json", RESULTS / "methods.json")
    source = RESULTS / "code"
    source.mkdir(exist_ok=True)
    script_dir = Path(__file__).resolve().parent
    for name in ["rs_pilot.py", "rs_pilot_model.py", "rs_pilot_analysis.py", "rs_pilot_report.py"]:
        shutil.copy2(script_dir / name, source / name)
    shutil.copy2(rs_pilot.CONFIG, source / "config.yaml")


def main():
    global WORK, OUT, RESULTS, METHODS, HMM_NAMES
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", help="Path to rs-pilot.yaml configuration")
    parser.add_argument("--strict-only", action="store_true")
    args = parser.parse_args()
    if args.config:
        rs_pilot.configure(args.config)
        WORK, OUT, RESULTS = rs_pilot.WORK, rs_pilot.OUT, rs_pilot.RESULTS
    if args.strict_only:
        RESULTS = RESULTS / "strict_only"
        RESULTS.mkdir(parents=True, exist_ok=True)
        METHODS = ["strict_current"]
        HMM_NAMES = {"strict_current": "hmm_current"}
    started = time.monotonic()
    cfg = load_config()
    prefix = "strict" if args.strict_only else "sample"
    if not all((OUT / f"{prefix}_{s}.done.json").exists() for s in cfg["samples"]):
        raise ValueError("all 32 locked samples must complete before analysis")
    for name in ["samples.tsv", "marker_audit.tsv.gz", "junction_audit.tsv.gz"]:
        source = OUT / name
        if source.resolve() != (RESULTS / name).resolve():
            shutil.copy2(source, RESULTS / name)
    data = prepare_evidence()
    sim = simulations(data)
    params = calibrate(data, sim)
    validation(data, params)
    block_stability(data, params)
    blocks_and_calls(data, params)
    provenance()
    done = "strict_model.done.json" if args.strict_only else "model.done.json"
    write_json(OUT / done, dict(completed=True, seconds=time.monotonic()-started))


if __name__ == "__main__":
    main()
