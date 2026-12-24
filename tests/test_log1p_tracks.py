# ----------------------------------------------------------------------
# File     : tests/test_log1p_tracks.py
# Version  : 1.0.0
# Date     : 2026-12-23
# Authors  : Katharina E. Hayer (katharinaehayer@gmail.com) and Claude
#            (Anthropic), co-created
# Purpose  : pin the log-RNA option (bigwig_to_qcat.py --normalize-method
#            log1p-tracks + build_log_cofactors.py; Snakemake config
#            score_transform: log1p_rna): the transform, the cofactor table,
#            that the low-signal mask still uses the untransformed signal,
#            the provenance stamp, and that the default scoring is untouched.
# ----------------------------------------------------------------------
import gzip
import os
import subprocess
import sys

import numpy as np
import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

import bigwig_to_qcat as b2q  # noqa: E402
import build_log_cofactors as blc  # noqa: E402
from assert_score_provenance import parse_norm_flags  # noqa: E402

CHROM, LENGTH = "chrSim", 60200
NAMES = ["ATAC", "RNAseq +", "RNAseq -", "CTCF"]


def _ref(cof=(np.nan, 2.0, 0.5, np.nan)):
    cof = np.array(cof, dtype=float)
    return {"log1p": True, "cofactor": cof, "transform": ~np.isnan(cof),
            "names": NAMES, "path": "mem"}


def _cof_tsv(path, cofs=("NA", "2", "0.5", "NA"), tr=(0, 1, 1, 0)):
    with open(path, "w") as fh:
        fh.write("# test\ntrack_index\ttrack\tcofactor\ttransform\tn_nonzero\tn_samples\n")
        for i, (c, t) in enumerate(zip(cofs, tr)):
            fh.write("%d\t%s\t%s\t%d\t10\t2\n" % (i + 1, NAMES[i], c, t))
    return str(path)


# ---- transform ------------------------------------------------------------

def test_transform_only_marked_columns():
    rng = np.random.default_rng(1)
    x = rng.gamma(0.5, 3.0, size=(50, 4)).astype(np.float32)
    y = b2q.normalize_signal_matrix(x, method="log1p-tracks", cohort_ref=_ref())
    assert y.dtype == np.float32 and y.shape == x.shape
    np.testing.assert_array_equal(y[:, 0], x[:, 0])
    np.testing.assert_array_equal(y[:, 3], x[:, 3])
    np.testing.assert_allclose(y[:, 1], np.log1p(x[:, 1] / 2.0), rtol=1e-6)
    np.testing.assert_allclose(y[:, 2], np.log1p(x[:, 2] / 0.5), rtol=1e-6)
    assert (y[x[:, 1] == 0, 1] == 0).all()          # 0 stays 0


def test_transform_needs_table_and_matching_tracks():
    x = np.ones((3, 4))
    with pytest.raises(ValueError):
        b2q.normalize_signal_matrix(x, method="log1p-tracks", cohort_ref=None)
    with pytest.raises(ValueError):
        b2q.normalize_signal_matrix(np.ones((3, 5)), method="log1p-tracks",
                                    cohort_ref=_ref())


def test_load_cofactor_table(tmp_path):
    ref = b2q.load_log1p_cofactors(_cof_tsv(tmp_path / "c.tsv"))
    assert ref["log1p"] and list(ref["transform"]) == [False, True, True, False]
    np.testing.assert_allclose(ref["cofactor"][1:3], [2.0, 0.5])
    assert not ref.get("indep")                      # composition P, not indep
    with pytest.raises(SystemExit):
        b2q.load_log1p_cofactors(_cof_tsv(tmp_path / "bad.tsv",
                                          cofs=("NA", "0", "0.5", "NA")))
    with pytest.raises(SystemExit):
        b2q.load_log1p_cofactors(_cof_tsv(tmp_path / "none.tsv", tr=(0, 0, 0, 0)))


def test_mask_uses_untransformed_signal():
    """Bins below min_signal in RAW total are masked the same way with and
    without the transform (the scorer passes the pre-normalisation signal)."""
    rng = np.random.default_rng(2)
    raw = rng.gamma(0.3, 0.4, size=(400, 4))
    raw[:40] = 0.01                                   # weak bins
    q = np.full(4, 0.25)
    s0, m0 = b2q.kl_scores_per_bin(b2q.signals_to_prob(raw), q,
                                   raw_signal_matrix=raw, min_signal=0.1)
    xt = b2q.normalize_signal_matrix(raw, method="log1p-tracks", cohort_ref=_ref())
    s1, m1 = b2q.kl_scores_per_bin(b2q.signals_to_prob(xt), q,
                                   raw_signal_matrix=raw, min_signal=0.1)
    assert m0 == m1 and m0 >= 40
    masked = raw.sum(axis=1) < 0.1
    assert (s1[masked] == 0).all() and (s0[masked] == 0).all()


def test_default_scoring_untouched():
    x = np.random.default_rng(3).gamma(0.5, 1.0, size=(20, 4))
    a = b2q.normalize_signal_matrix(x, method="nonzero-quantile")
    b = b2q.nonzero_quantile_normalize_columns(x)
    np.testing.assert_array_equal(a, b)


def test_provenance_flags_parsed():
    ntr, meth, cref = parse_norm_flags(
        "--normalize-tracks --normalize-method log1p-tracks "
        "--cohort-reference /x/log_cofactors.tsv")
    assert ntr and meth == "log1p-tracks" and cref.endswith("log_cofactors.tsv")


# ---- BigWig fixtures ------------------------------------------------------

def _write_sample(tmp_path, tag, seed, rna_scale=1.0):
    pyBigWig = pytest.importorskip("pyBigWig")
    rng = np.random.default_rng(seed)
    step = 100
    starts = np.arange(0, LENGTH - step, step, dtype=np.int64)
    paths = []
    for t in range(4):
        vals = rng.gamma(0.6, 1.0, size=starts.size)
        vals[rng.random(starts.size) < 0.4] = 0.0
        if t in (1, 2):
            vals = vals * 40.0 * rna_scale             # heavy RNA tail
            vals[(starts > 30000) & (starts < 34000)] += 500.0
        if t == 2:
            vals = -vals                               # negative strand
        p = str(tmp_path / ("%s_t%d.bw" % (tag, t)))
        bw = pyBigWig.open(p, "w")
        bw.addHeader([(CHROM, LENGTH)])
        bw.addEntries([CHROM] * starts.size, [int(x) for x in starts],
                      ends=[int(x) + step for x in starts],
                      values=[float(v) for v in vals])
        bw.close()
        paths.append(p)
    return paths


def _fixture(tmp_path):
    a = _write_sample(tmp_path, "A", 5)
    b = _write_sample(tmp_path, "B", 6, rna_scale=2.0)
    cs = str(tmp_path / "sim.chrom.sizes")
    with open(cs, "w") as fh:
        fh.write("%s\t%d\n" % (CHROM, LENGTH))
    cats = str(tmp_path / "cats.yaml")
    with open(cats, "w") as fh:
        fh.write("name: test\ncategories:\n"
                 "  - name: ATAC\n    color: '#be92e0'\n"
                 "  - name: \"RNAseq +\"\n    color: '#ff4500'\n"
                 "  - name: \"RNAseq -\"\n    color: '#ff8c00'\n    negative_strand: true\n"
                 "  - name: CTCF\n    color: '#ff2200'\n")
    sheet = str(tmp_path / "sheet.tsv")
    with open(sheet, "w") as fh:
        fh.write("sample\tbw\nA\t%s\nB\t%s\n" % (",".join(a), ",".join(b)))
    return a, b, cs, cats, sheet


def _bin_values(paths, t, neg=False):
    import pyBigWig
    bins = b2q.bins_for_chrom(LENGTH, 200)
    out = []
    for p in paths:
        with pyBigWig.open(p[t]) as bw:
            v = np.asarray(b2q.mean_signal_in_bins(bw, CHROM, bins), dtype=float)
        out.append(np.abs(v) if neg else v)
    return np.concatenate(out)


def test_build_log_cofactors(tmp_path):
    a, b, cs, cats, sheet = _fixture(tmp_path)
    out = str(tmp_path / "cof.tsv")
    assert blc.main(["--sheet", sheet, "--chrom-sizes", cs, "--categories", cats,
                     "--out", out]) == 0
    ref = b2q.load_log1p_cofactors(out)
    assert list(ref["transform"]) == [False, True, True, False]
    for t, neg in ((1, False), (2, True)):
        v = _bin_values([a, b], t, neg)
        expect = float(np.median(v[v > 0].astype(np.float32).astype(np.float64)))
        assert ref["cofactor"][t] == pytest.approx(expect, rel=1e-6)
    assert ref["cofactor"][2] > 0                     # abs() of the minus strand


def test_build_log_cofactors_fails_on_unreadable(tmp_path):
    a, b, cs, cats, _ = _fixture(tmp_path)
    bad = list(a)
    bad[1] = str(tmp_path / "missing.bw")
    sheet = str(tmp_path / "bad_sheet.tsv")
    with open(sheet, "w") as fh:
        fh.write("sample\tbw\nA\t%s\nB\t%s\n" % (",".join(bad), ",".join(b)))
    r = subprocess.run([sys.executable, os.path.join(REPO, "build_log_cofactors.py"),
                        "--sheet", sheet, "--chrom-sizes", cs, "--categories", cats,
                        "--out", str(tmp_path / "x.tsv")],
                       capture_output=True, text=True)
    assert r.returncode != 0 and "cannot open" in r.stderr
    assert not os.path.exists(str(tmp_path / "x.tsv"))


def _rows(path):
    with gzip.open(path, "rt") as fh:
        return [ln.rstrip("\n").split("\t") for ln in fh
                if ln.strip() and not ln.startswith("#")]


def test_end_to_end_scorer(tmp_path):
    pytest.importorskip("pysam")
    a, b, cs, cats, sheet = _fixture(tmp_path)
    cof = str(tmp_path / "log_cofactors.tsv")
    assert blc.main(["--sheet", sheet, "--chrom-sizes", cs, "--categories", cats,
                     "--out", cof]) == 0

    def score(name, extra):
        out = str(tmp_path / (name + ".qcat.bgz"))
        cmd = [sys.executable, os.path.join(REPO, "bigwig_to_qcat.py"), "--bw"] + a + [
            "--out", out, "--chrom-sizes", cs, "--categories", cats,
            "--min-signal", "0.1", "--prior-strength", "1", "--no-extras"] + extra
        r = subprocess.run(cmd, capture_output=True, text=True, cwd=str(tmp_path))
        assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
        return out

    q0 = score("default", [])
    q1 = score("log1p", ["--normalize-tracks", "--normalize-method", "log1p-tracks",
                         "--cohort-reference", cof])
    q2 = score("log1p_w", ["--normalize-tracks", "--normalize-method", "log1p-tracks",
                           "--cohort-reference", cof, "--jobs", "2"])
    r0, r1, r2 = _rows(q0), _rows(q1), _rows(q2)
    assert len(r0) == len(r1) == int(np.ceil(LENGTH / 200.0))
    assert r1 != r0                                   # the transform changes scores
    assert r1 == r2                                   # spawned workers get the table
    sig = open(q1 + ".sig").read()
    assert "norm_method=log1p-tracks" in sig and "cohort_ref=log_cofactors.tsv" in sig
    assert "log1p" not in open(q0 + ".sig").read()

    # without the table, or without --normalize-tracks, the scorer refuses
    out = str(tmp_path / "no.qcat.bgz")
    base = [sys.executable, os.path.join(REPO, "bigwig_to_qcat.py"), "--bw"] + a + [
        "--out", out, "--chrom-sizes", cs, "--categories", cats, "--no-extras"]
    r = subprocess.run(base + ["--normalize-tracks", "--normalize-method", "log1p-tracks"],
                       capture_output=True, text=True, cwd=str(tmp_path))
    assert r.returncode != 0 and "requires" in (r.stdout + r.stderr)
    r = subprocess.run(base + ["--normalize-method", "log1p-tracks",
                               "--cohort-reference", cof],
                       capture_output=True, text=True, cwd=str(tmp_path))
    assert r.returncode != 0 and "needs --normalize-tracks" in (r.stdout + r.stderr)
