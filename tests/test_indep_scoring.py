# ----------------------------------------------------------------------
# File     : tests/test_indep_scoring.py
# Version  : 1.0.0
# Date     : 2026-12-09
# Authors  : Katharina E. Hayer (katharinaehayer@gmail.com) and Claude
#            (Anthropic, Fable 5.2), co-created
# ----------------------------------------------------------------------
"""Independent-track scoring (bigwig_to_qcat --score-method indep), the
cohort-match normalisation and bearing_swap_pvalue, against the functions of
dev/rna_dominance_diagnostic.py that were used for the 2026-12-09 analyses.
ASCII only."""
import importlib.util
import os
import sys

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
import bigwig_to_qcat as b2q            # noqa: E402
import bearing_swap_pvalue as bsp      # noqa: E402
import build_cohort_quantile_reference as bcr  # noqa: E402


def _diag():
    spec = importlib.util.spec_from_file_location(
        "rdd", os.path.join(REPO, "dev", "rna_dominance_diagnostic.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _samples(seed=1, n=60000, n_tracks=6, n_samples=4):
    r = np.random.default_rng(seed)
    base = r.gamma(0.4, 1.0, size=(n, n_tracks))
    out = []
    for s in range(n_samples):
        x = base * r.lognormal(0, 0.4, size=(n, n_tracks)) * (1.0 + 0.5 * s)
        x[r.random((n, n_tracks)) < 0.25 + 0.1 * s] = 0.0     # different sparsity
        out.append(x.astype(np.float32))
    return out


def _match_ref(samples):
    """The reference build_match_reference would write, from matrices."""
    probs = bcr.match_probs(4096)
    n_s, n_t = len(samples), samples[0].shape[1]
    sv = [[np.sort(x[x[:, t] > 0, t]) for t in range(n_t)] for x in samples]
    k = [min(sv[s][t].size for s in range(n_s)) for t in range(n_t)]
    thr = np.zeros((n_s, n_t))
    grids = np.zeros((n_s, n_t, probs.size))
    for t in range(n_t):
        for s in range(n_s):
            v = sv[s][t]
            thr[s, t] = v[v.size - k[t]]
            kept = v[v >= thr[s, t]].astype(np.float64)
            grids[s, t] = np.interp(probs * (kept.size - 1), np.arange(kept.size), kept)
    ref = grids.mean(axis=0)
    cof = np.array([np.interp(0.5, probs, ref[t]) for t in range(n_t)])
    return [dict(ref_probs=probs, ref=ref, grid=grids[s], thr=thr[s], cofactor=cof,
                 indep=True, sample="s%d" % s) for s in range(n_s)]


def test_indep_matches_diagnostic():
    rdd = _diag()
    samples = _samples()
    refs = _match_ref(samples)
    data = {"s%d" % i: ("c", {"chr1": (None, x)}) for i, x in enumerate(samples)}
    xs = rdd.cross_sample_nzq(data, match_sparsity=True)
    cof = rdd.cofactors_from_mats(xs)
    assert np.allclose(cof, refs[0]["cofactor"], rtol=0.02)
    for i, x in enumerate(samples):
        norm = b2q.normalize_signal_matrix(x, method="cohort-match", cohort_ref=refs[i])
        P = b2q.prob_matrix(norm, refs[i])
        s_new, _ = b2q.kl_scores_per_bin(P, P.mean(axis=0), raw_signal_matrix=x,
                                         min_signal=0.1, score_method="indep",
                                         prior_strength=1.0, prior_source=norm)
        s_old, _ = rdd.indep_scores(xs["s%d" % i]["chr1"], cof)
        assert ((s_new > 0) == (s_old > 0)).mean() > 0.999
        for t in range(x.shape[1]):
            assert np.corrcoef(s_new[:, t], s_old[:, t])[0, 1] > 0.9999
        assert np.abs(s_new - s_old).max() < 0.05


def test_indep_column_independence():
    samples = _samples(seed=2, n=20000)
    ref = _match_ref(samples)[0]
    x = samples[0]
    def score(m):
        n = b2q.normalize_signal_matrix(m, method="cohort-match", cohort_ref=ref)
        P = b2q.prob_matrix(n, ref)
        return b2q.kl_scores_per_bin(P, P.mean(axis=0), score_method="indep")[0]
    a = score(x)
    y = x.copy()
    y[:, 1] = samples[1][:, 1]            # change one track
    b = score(y)
    keep = [0, 2, 3, 4, 5]
    assert np.array_equal(a[:, keep], b[:, keep])
    assert not np.array_equal(a[:, 1], b[:, 1])


def test_composition_default_untouched():
    r = np.random.default_rng(3)
    x = r.gamma(0.5, 1.0, size=(5000, 6))
    P = b2q.prob_matrix(x, None)
    assert np.array_equal(P, b2q.signals_to_prob(x))
    assert np.allclose(P.sum(axis=1), 1.0)
    P2 = b2q.prob_matrix(x, np.ones((6, 16)))       # plain cohort-quantile array
    assert np.array_equal(P2, P)


def test_swap_pvalue_matches_diagnostic():
    rdd = _diag()
    r = np.random.default_rng(4)
    mats = [r.gamma(0.5, 1.0, size=(30000, 6)).astype(np.float32) for _ in range(4)]
    mats[0][:300] += 4.0
    mats[1][:300] += 4.0
    a = bsp.swap_null_test(*mats, 10)
    b = rdd.swap_null_test(*mats, list(range(6)), 10)
    assert np.array_equal(a["tested"], b["tested"])
    assert np.allclose(a["p"], b["p"]) and np.allclose(a["q"], b["q"])
    assert (a["q"][:300] <= 0.05).mean() > 0.5
