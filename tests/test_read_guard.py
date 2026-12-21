# ----------------------------------------------------------------------
# File     : tests/test_read_guard.py
# Version  : 1.0.0
# Date     : 2026-12-20
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# ----------------------------------------------------------------------
# Two protections against a track that is silently missing from a score file:
#   1. bigwig_to_qcat.mean_signal_in_bins raises BigWigReadError when a BigWig
#      that lists a chromosome cannot be read for it (it used to return zeros);
#   2. assert_qcat_nonempty.py --reference fails a file in which a chromosome /
#      track pair of the reference is missing.
# ASCII only.
import gzip
import os
import subprocess
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import assert_qcat_nonempty as guard  # noqa: E402
import bigwig_to_qcat as b2q  # noqa: E402

BINS = [(0, 200), (200, 400), (400, 600)]


class FakeBW:
    """Stands in for a pyBigWig handle."""

    def __init__(self, chroms, values_fail=0, stats_fail=False, chroms_fail=False):
        self._chroms = chroms
        self.values_fail = values_fail      # number of values() calls that raise
        self.stats_fail = stats_fail
        self.chroms_fail = chroms_fail
        self.values_calls = 0

    def chroms(self, chrom):
        if self.chroms_fail:
            raise RuntimeError("header unreadable")
        return self._chroms.get(chrom)

    def values(self, chrom, start, end, numpy=True):
        self.values_calls += 1
        if self.values_calls <= self.values_fail:
            raise RuntimeError("read error")
        out = np.full(end - start, 2.0, dtype=np.float32)
        out[:100] = np.nan                  # no coverage -> counts as 0
        return out

    def stats(self, chrom, start, end, type="mean"):
        if self.stats_fail:
            raise RuntimeError("read error")
        return [3.0]


@pytest.fixture(autouse=True)
def no_sleep(monkeypatch):
    monkeypatch.setattr(b2q.time, "sleep", lambda s: None)


def test_healthy_read():
    vals = b2q.mean_signal_in_bins(FakeBW({"chr1": 600}), "chr1", BINS)
    assert vals[0] == pytest.approx(1.0)    # half the bin is NaN -> 0
    assert vals[1] == pytest.approx(2.0)


def test_chromosome_not_in_bigwig_gives_zeros():
    vals = b2q.mean_signal_in_bins(FakeBW({"chr1": 600}), "chrM", BINS)
    assert not vals.any()


def test_transient_failure_is_retried():
    bw = FakeBW({"chr1": 600}, values_fail=3)
    vals = b2q.mean_signal_in_bins(bw, "chr1", BINS)
    assert bw.values_calls == 4
    assert vals[1] == pytest.approx(2.0)


def test_bulk_failure_falls_back_to_stats():
    bw = FakeBW({"chr1": 600}, values_fail=99)
    vals = b2q.mean_signal_in_bins(bw, "chr1", BINS)
    assert list(vals) == [3.0, 3.0, 3.0]


def test_unreadable_chromosome_raises_instead_of_zeros():
    bw = FakeBW({"chr1": 600}, values_fail=99, stats_fail=True)
    with pytest.raises(b2q.BigWigReadError):
        b2q.mean_signal_in_bins(bw, "chr1", BINS)


def test_unreadable_header_raises():
    with pytest.raises(b2q.BigWigReadError):
        b2q.mean_signal_in_bins(FakeBW({}, chroms_fail=True), "chr1", BINS)


def test_bins_past_the_chromosome_end_are_zero():
    bins = [(0, 200), (200, 400), (400, 600), (600, 800)]
    vals = b2q.mean_signal_in_bins(FakeBW({"chr1": 600}), "chr1", bins)
    assert vals[3] == 0.0 and vals[2] == pytest.approx(2.0)


# ---------------------------------------------------------------------------
def write_qcat(path, tracks_by_chrom, n=400, score=1.0):
    """n bins per chromosome; every listed track scores `score` in every bin."""
    with gzip.open(path, "wt") as fh:
        for chrom, tracks in tracks_by_chrom.items():
            for i in range(n):
                pairs = ",".join("[%g,%d]" % (score if t in tracks else 0.0, t)
                                 for t in (1, 2, 3))
                fh.write("%s\t%d\t%d\tid:%d,qcat:[%s]\n"
                         % (chrom, i * 200, (i + 1) * 200, i, pairs))


def run_guard(qcat, *extra):
    cmd = [sys.executable, os.path.join(ROOT, "assert_qcat_nonempty.py"), str(qcat),
           "--min-signal", "0.5", "--min-bins", "100"] + [str(x) for x in extra]
    return subprocess.run(cmd, capture_output=True, text=True)


def test_guard_passes_a_complete_file(tmp_path):
    ref, perm = tmp_path / "obs.qcat.bgz", tmp_path / "perm.qcat.bgz"
    full = {"chr1": {1, 2, 3}, "chr2": {1, 2, 3}}
    write_qcat(ref, full)
    write_qcat(perm, full)
    r = run_guard(perm, "--reference", ref)
    assert r.returncode == 0, r.stderr
    assert "no track missing" in r.stdout


def test_guard_fails_when_a_track_is_missing_on_one_chromosome(tmp_path):
    ref, perm = tmp_path / "obs.qcat.bgz", tmp_path / "perm.qcat.bgz"
    write_qcat(ref, {"chr1": {1, 2, 3}, "chr2": {1, 2, 3}})
    write_qcat(perm, {"chr1": {1, 2, 3}, "chr2": {1, 3}})   # track 2 lost on chr2
    r = run_guard(perm, "--reference", ref, "--ref-min-entries", 200)
    assert r.returncode != 0
    assert "chr2 track 2: 0 bins (reference 400)" in r.stderr
    # with the default (2000 bins) a pair this small is not judged
    assert run_guard(perm, "--reference", ref).returncode == 0
    # without the reference the old check alone lets it through
    assert run_guard(perm).returncode == 0


def test_guard_floor_catches_low_scores(tmp_path):
    perm = tmp_path / "perm.qcat.bgz"
    write_qcat(perm, {"chr1": {1}}, score=0.3)   # above 0.1, below 0.5
    assert run_guard(perm).returncode != 0


def test_guard_skips_a_missing_reference(tmp_path):
    perm = tmp_path / "perm.qcat.bgz"
    write_qcat(perm, {"chr1": {1, 2, 3}})
    r = run_guard(perm, "--reference", tmp_path / "absent.qcat.bgz")
    assert r.returncode == 0
    assert "skipped" in r.stderr


def test_sparse_reference_pairs_are_not_judged():
    ref = {("chr1", 1): 500, ("chrY", 1): 50}
    got = {("chr1", 1): 450}
    assert guard.missing_tracks(got, ref, 0.2, 200) == []
    assert guard.missing_tracks({("chr1", 1): 50}, ref, 0.2, 200) == [("chr1", 1, 50, 500)]


# --- cases from the combined run of 2026-12-20 (version 2 of the check) -----
def test_defaults_pass_the_healthy_files_that_version_1_failed():
    """chrY and an unplaced contig lost most of their few scored bins under the
    shift (0 to 49 of 280; 45 of 241) and failed about 680 healthy files."""
    ref = {("chr1", 1): 90000, ("chrY", 1): 280, ("chrY", 5): 9000,
           ("chrUn_JH584304", 5): 241, ("chr1_GL456210_random", 2): 5000, ("chrM", 3): 3000}
    got = {("chr1", 1): 80000, ("chrY", 1): 0, ("chrY", 5): 3, ("chrUn_JH584304", 5): 45}
    assert guard.missing_tracks(got, ref, 0.05, 2000) == []


def test_defaults_still_catch_the_two_real_cases_of_that_run():
    ref = {("chr16", 1): 84517, ("chr16", 3): 46512, ("chr16", 2): 30000}
    got = {("chr16", 1): 7, ("chr16", 2): 29000}
    assert guard.missing_tracks(got, ref, 0.05, 2000) == [
        ("chr16", 1, 7, 84517), ("chr16", 3, 0, 46512)]


def test_a_track_thinned_by_the_shift_is_not_missing():
    ref = {("chr5", 4): 40000}
    assert guard.missing_tracks({("chr5", 4): 4000}, ref, 0.05, 2000) == []     # 10%
    assert guard.missing_tracks({("chr5", 4): 1999}, ref, 0.05, 2000) != []     # under 5%


def test_ignore_list_is_an_option(tmp_path):
    ref, perm = tmp_path / "obs.qcat.bgz", tmp_path / "perm.qcat.bgz"
    write_qcat(ref, {"chr1": {1, 2, 3}, "chrY": {1, 2, 3}}, n=2500)
    write_qcat(perm, {"chr1": {1, 2, 3}, "chrY": {1}}, n=2500)
    r = run_guard(perm, "--reference", ref)
    assert r.returncode == 0 and "3 chromosome / track pairs judged" in r.stdout
    r = run_guard(perm, "--reference", ref, "--ignore-chroms", "chrM")
    assert r.returncode != 0 and "chrY track 2: 0 bins (reference 2500)" in r.stderr
