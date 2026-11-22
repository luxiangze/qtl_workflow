#!/usr/bin/env python
"""Probability and coordinate utilities for the isolated 32-family pilot."""
from __future__ import annotations

from functools import lru_cache
import hashlib
import itertools
import math

import numpy as np
import pandas as pd

CHROMS = [f"pseudochromosome_{i}" for i in (1, 2, 3)]
SEED = 20261030


def simulated_blocks(size, rs_fraction, rng):
    """Create linked blocks with a fixed, known RS fraction for calibration."""
    blocks = int(rng.integers(2, 5))
    rs_total = round(size*rs_fraction)
    rs_lengths = rng.multinomial(rs_total-blocks, rng.dirichlet(np.ones(blocks)))+1
    ss_lengths = rng.multinomial(size-rs_total-blocks, rng.dirichlet(np.ones(blocks)))+1
    truth = np.concatenate([np.r_[np.zeros(ns, dtype=int), np.ones(nr, dtype=int)]
                            for ns, nr in zip(ss_lengths, rs_lengths)])
    return np.roll(truth, int(rng.integers(size)))


def gene_holdout(group: str) -> bool:
    return int(hashlib.sha256(group.encode()).hexdigest()[:8], 16) % 5 == 0


def parameter_grid():
    for depth, mean, concentration, rate in itertools.product(
        (10, 20), (.25, .50), (5, 20), (.05, .15, .50)
    ):
        yield dict(min_depth=depth, rs_mean=mean, concentration=concentration, rate=rate)


@lru_cache(maxsize=64)
def _emission_table(mean, concentration, max_n):
    a, b = mean * concentration, (1 - mean) * concentration
    lg = math.lgamma
    table = np.full((max_n + 1, max_n + 1), -np.inf)
    for n in range(max_n + 1):
        for r in range(n + 1):
            table[n, r] = (lg(n+1)-lg(r+1)-lg(n-r+1) + lg(r+a)+lg(n-r+b)
                           -lg(n+a+b)-lg(a)-lg(b)+lg(a+b))
    return table


def emission(r, n, mean, concentration):
    r, n = np.asarray(r, dtype=int), np.asarray(n, dtype=int)
    if np.any(r < 0) or np.any(r > n):
        raise ValueError("invalid allele counts")
    return _emission_table(mean, concentration, max(50, int(np.max(n, initial=0))))[n, r]


def forward_backward(positions, log_emissions, rate):
    """Symmetric continuous-distance two-state HMM; return P(RS), log likelihood."""
    positions = np.asarray(positions)
    logs = np.asarray(log_emissions, dtype=float)
    if len(positions) == 0:
        return np.array([]), 0.
    if np.any(np.diff(positions) < 0) or not np.isfinite(logs).all():
        raise ValueError("HMM requires sorted positions and finite log emissions")
    switches = -.5 * np.expm1(-2 * rate * np.diff(positions) / 1e6)
    shift = logs.max(axis=1)
    e = np.exp(logs - shift[:, None])
    f = np.empty_like(e)
    scales = np.empty(len(e))
    a, b = .5, .5
    for i in range(len(e)):
        if i:
            q = switches[i - 1]
            a, b = a * (1 - q) + b * q, b * (1 - q) + a * q
        a, b = a * e[i, 0], b * e[i, 1]
        scale = a + b
        a, b = a / scale, b / scale
        f[i] = a, b
        scales[i] = scale
    posterior = np.empty(len(e))
    a, b = 1., 1.
    for i in range(len(e) - 1, -1, -1):
        x, y = f[i, 0] * a, f[i, 1] * b
        posterior[i] = y / (x + y)
        if i:
            q = switches[i - 1]
            x, y = e[i, 0] * a, e[i, 1] * b
            a, b = (x * (1 - q) + y * q) / scales[i], (y * (1 - q) + x * q) / scales[i]
    return posterior, float(np.sum(np.log(scales) + shift))


def select_evidence(counts, min_depth):
    work = counts.copy()
    work["depth"] = work.count1 + work.count2
    work = work[(work.depth >= min_depth)
                & (work.other / (work.depth + work.other).clip(lower=1) <= .01)]
    work = work[work["group"].fillna("").ne("")]
    # Depth ranking uses total evidence, independently of the observed allele.
    work = work.sort_values(["depth", "POS"], ascending=[False, True])
    work = work.drop_duplicates(["CHROM", "group"]).sort_values(["CHROM", "POS"])
    work["n"] = np.minimum(work.depth, 50).astype(int)
    work["r"] = np.rint(work.count1 / work.depth * work.n).astype(int)
    work["heldout"] = work["group"].map(gene_holdout)
    return work


def infer(evidence, query_positions, params, holdout=False):
    """Evaluate posteriors at queries; hold out complete gene groups if requested."""
    query_positions = np.asarray(query_positions, dtype=int)
    if not len(evidence):
        return np.full(len(query_positions), .5), np.zeros(len(query_positions), int)
    pos = evidence.POS.to_numpy(dtype=int)
    allpos = np.unique(np.concatenate([pos, query_positions]))
    logs = np.zeros((len(allpos), 2))
    loc = np.searchsorted(allpos, pos)
    l0 = emission(evidence.r, evidence.n, .005, 200)
    l1 = emission(evidence.r, evidence.n, params["rs_mean"], params["concentration"])
    use = ~evidence.heldout.to_numpy() if holdout else np.ones(len(pos), bool)
    np.add.at(logs[:, 0], loc[use], l0[use])
    np.add.at(logs[:, 1], loc[use], l1[use])
    post, _ = forward_backward(allpos, logs, params["rate"])
    support = np.searchsorted(pos[use], query_positions + 250000, side="right") - np.searchsorted(
        pos[use], query_positions - 250000, side="left")
    return post[np.searchsorted(allpos, query_positions)], support


def call_states(p, support):
    out = np.full(len(p), np.nan)
    out[(p <= .01) & (support >= 3)] = 0
    out[(p >= .99) & (support >= 3)] = 1
    return out


def block_at(blocks, chrom, positions):
    out = np.full(len(positions), np.nan)
    sub = blocks[blocks.chromosome.eq(chrom)]
    for row in sub.itertuples():
        try:
            value = float(row.genotype)
        except (TypeError, ValueError):
            continue
        if value in (0, 1):
            out[(positions >= row.start) & (positions <= row.end)] = value
    return out


def summarize_calls(calls, expected_samples):
    keys = ["method", "chromosome", "position"]
    if calls.duplicated(keys + ["sample"]).any():
        raise ValueError("duplicate sample-position")
    rows = []
    for key, grp in calls.groupby(keys, sort=False):
        if set(grp["sample"]) != set(expected_samples):
            raise ValueError("incomplete or unexpected cohort")
        ss, rs = int(grp.genotype.eq(0).sum()), int(grp.genotype.eq(1).sum())
        n = len(expected_samples)
        rows.append(dict(zip(keys, key), SS=ss, RS=rs, uncertain=n-ss-rs,
                         called=ss+rs, RS_fraction=rs/(ss+rs) if ss+rs else np.nan,
                         call_rate=(ss+rs)/n, RS_lower=rs/n, RS_upper=(n-ss)/n))
    return pd.DataFrame(rows)
