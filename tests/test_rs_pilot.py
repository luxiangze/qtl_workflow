import itertools
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/eQTL-workflow/scripts"))
import rs_pilot_model as model  # noqa: E402


def test_forward_backward_matches_exhaustive_paths():
    pos = np.array([1, 200001, 900001])
    likelihoods = np.array([[.99, .02], [.4, .8], [.01, .95]])
    actual, ll = model.forward_backward(pos, np.log(likelihoods), .15)
    paths, weights = [], []
    for path in itertools.product((0, 1), repeat=3):
        prob = .5 * likelihoods[0, path[0]]
        for i in (1, 2):
            q = (1 - np.exp(-2 * .15 * (pos[i]-pos[i-1]) / 1e6)) / 2
            prob *= (1-q if path[i] == path[i-1] else q) * likelihoods[i, path[i]]
        paths.append(path)
        weights.append(prob)
    weights = np.array(weights)
    expected = (np.array(paths) * weights[:, None]).sum(axis=0) / weights.sum()
    np.testing.assert_allclose(actual, expected)
    np.testing.assert_allclose(ll, np.log(weights.sum()))


def test_missing_evidence_and_confidence():
    p, support = model.infer(pd.DataFrame(), np.array([1, 10000000]), {"rate": .15})
    assert np.isnan(model.call_states(p, support)).all()
    np.testing.assert_equal(model.call_states(np.array([.001, .999, .5, .999]), np.array([3, 3, 9, 2])),
                            np.array([0, 1, np.nan, np.nan]))


def test_emission_distribution_is_normalized():
    for mean, phi in [(.005, 200), (.25, 5), (.5, 20)]:
        for n in [0, 10, 50]:
            values = np.exp(model.emission(np.arange(n+1), np.full(n+1, n), mean, phi))
            assert values.sum() == pytest.approx(1.)


def test_one_marker_per_overlap_group_depth_choice_and_cap():
    counts = pd.DataFrame(dict(CHROM=["c"]*4, POS=[10, 20, 30, 40],
                               group=["a", "a", "b", ""],
                               count1=[0, 25, 20, 0], count2=[20, 75, 20, 50], other=[0]*4))
    out = model.select_evidence(counts, 20)
    assert out.POS.tolist() == [20, 30]
    assert out.n.tolist() == [50, 40]
    assert out.r.tolist() == [12, 20]


def test_unknown_blocks_remain_missing():
    blocks = pd.DataFrame(dict(chromosome=["c", "c"], start=[1, 101], end=[50, 150],
                               genotype=[0, 1]))
    np.testing.assert_equal(model.block_at(blocks, "c", np.array([1, 75, 125, 200])),
                            np.array([0, np.nan, 1, np.nan]))


def test_ratio_denominators_and_cohort_guard():
    calls = pd.DataFrame(dict(method=["m"]*3, chromosome=["c"]*3, position=[1]*3,
                              sample=["a", "b", "c"], genotype=[0, 1, np.nan]))
    row = model.summarize_calls(calls, ["a", "b", "c"]).iloc[0]
    assert row.RS_fraction == .5 and row.call_rate == pytest.approx(2/3)
    assert row.RS_lower == pytest.approx(1/3) and row.RS_upper == pytest.approx(2/3)
    with pytest.raises(ValueError, match="cohort"):
        model.summarize_calls(calls.iloc[:2], ["a", "b", "c"])
    with pytest.raises(ValueError, match="duplicate"):
        model.summarize_calls(pd.concat([calls, calls.iloc[:1]]), ["a", "b", "c"])


def test_fragment_overlap_conflict_and_flags(tmp_path):
    pysam = pytest.importorskip("pysam")
    import rs_pilot

    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "c", "LN": 1000}]}
    path = tmp_path / "x.bam"
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for name, base, flag, wasp in [("pair", "A", 99, 1), ("pair", "T", 147, 1),
                                       ("rs", "A", 99, 1), ("ss", "T", 99, 1),
                                       ("bias", "A", 99, 6), ("secondary", "A", 355, 1)]:
            read = pysam.AlignedSegment()
            read.query_name, read.query_sequence = name, base*50
            read.flag, read.reference_id, read.reference_start = flag, 0, 10
            read.mapping_quality, read.cigarstring = 255, "50M"
            read.next_reference_id, read.next_reference_start = 0, 10
            read.query_qualities = pysam.qualitystring_to_array("I"*50)
            read.set_tag("NH", 1)
            read.set_tag("vW", wasp)
            out.write(read)
    pysam.index(str(path))
    with pysam.AlignmentFile(path, "rb") as bam:
        assert rs_pilot.count_site(bam, "c", 20, "A", "T") == (2, 1, 0, 1)
        assert rs_pilot.count_site(bam, "c", 20, "A", "T", wasp=True) == (1, 1, 0, 1)
    panel = pd.DataFrame(dict(POS=[20, 30], R=["A", "A"], S=["T", "T"]))
    _, indices, counts, _, _ = rs_pilot.count_chromosome((path, "c", panel, True))
    assert indices.tolist() == [0, 1]
    assert counts.tolist() == [[1, 1, 0, 1], [1, 1, 0, 1]]


def test_strong_evidence_retains_skewed_segregation():
    pos = np.arange(1, 5000001, 50000)
    for rs_fraction in (.2, .8):
        n_rs = int(len(pos)*rs_fraction)
        r = np.concatenate([np.full(n_rs, 20), np.zeros(len(pos)-n_rs)]).astype(int)
        logs = np.column_stack([model.emission(r, np.full(len(pos), 50), .005, 200),
                                model.emission(r, np.full(len(pos), 50), .25, 5)])
        p, _ = model.forward_backward(pos, logs, .15)
        calls = model.call_states(p, np.full(len(pos), 10))
        assert np.nanmean(calls) == pytest.approx(rs_fraction, abs=.03)


def test_simulated_truth_has_exact_requested_rs_fraction():
    for fraction in (.2, .5, .8):
        rng = np.random.default_rng(20261030)
        for _ in range(8):
            truth = model.simulated_blocks(1500, fraction, rng)
            assert len(truth) == 1500
            assert truth.mean() == fraction
            assert set(truth) == {0, 1}
            assert np.count_nonzero(np.diff(truth)) <= 8


def test_locked_cohort_and_outsider_rejection(tmp_path, monkeypatch):
    import rs_pilot
    import yaml
    ids = [f"s{i}" for i in range(32)]
    cfg = dict(samples=ids, training=ids[:24], validation=ids[24:], allow_full_cohort=False)
    path = tmp_path / "config.yaml"
    path.write_text(yaml.safe_dump(cfg))
    monkeypatch.setattr(rs_pilot, "CONFIG", path)
    assert len(rs_pilot.load_config()["samples"]) == 32
    with pytest.raises(ValueError, match="outside"):
        rs_pilot.require_sample("s99")
    cfg["allow_full_cohort"] = True
    path.write_text(yaml.safe_dump(cfg))
    with pytest.raises(ValueError, match="exactly 32"):
        rs_pilot.load_config()


def test_gene_holdout_stability_keeps_supported_blocks(tmp_path, monkeypatch):
    import rs_pilot_analysis as analysis

    cfg = {"samples": ["training", "validation"], "training": ["training"]}
    monkeypatch.setattr(analysis, "load_config", lambda: cfg)
    monkeypatch.setattr(analysis, "METHODS", ["strict_current"])
    monkeypatch.setattr(analysis, "WORK", tmp_path)
    monkeypatch.setattr(analysis, "RESULTS", tmp_path)
    (tmp_path / "ref").mkdir()
    pd.DataFrame({"chromosome": model.CHROMS, "length": [2000000]*3}).to_csv(
        tmp_path / "ref/chrlen.txt", sep="\t", index=False)
    pos = np.arange(10001, 2000000, 20000)
    evidence = pd.concat([pd.DataFrame({
        "CHROM": chrom, "POS": pos, "r": np.where(pos < 1000000, 0, 20),
        "n": 50, "heldout": np.arange(len(pos)) % 5 == 0,
    }) for chrom in model.CHROMS], ignore_index=True)
    data = {("strict_current", s, 10): evidence for s in cfg["samples"]}
    params = {"min_depth": 10, "rs_mean": .25, "concentration": 5, "rate": .15}
    analysis.block_stability(data, params)
    result = pd.read_table(tmp_path / "block_stability.tsv")
    assert set(result.split) == {"training", "validation"}
    assert result.agreement_on_common.gt(.95).all()
    assert result.full_boundaries.eq(1).all()
    assert result.full_boundaries_with_neighbor_250kb.eq(1).all()
