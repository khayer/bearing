# ----------------------------------------------------------------------
# File     : tests/test_bin_size.py
# Version  : 1.0.0
# Date     : 2026-11-13
# Authors  : Katharina E. Hayer (katharinaehayer@gmail.com) and Claude
#            (Anthropic), co-created
# Purpose  : pin --bin-size (fixed-grid width) and the lowered track minimum:
#            default = identical bins and provenance digest; 1000 bp gives the
#            coarser grid in the serial AND the spawned-worker path; two tracks
#            score, one track is refused.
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
from score_provenance import score_provenance_signature  # noqa: E402

CHROM, LENGTH = "chrSim", 100500          # not a multiple of 1000 on purpose


def test_bins_default_and_custom():
    assert b2q.BIN_SIZE == 200
    d = b2q.bins_for_chrom(1000)
    assert d == [(0, 200), (200, 400), (400, 600), (600, 800), (800, 1000)]
    assert b2q.bins_for_chrom(2500, bin_size=1000) == [(0, 1000), (1000, 2000), (2000, 2500)]
    assert b2q.bins_for_regions([(0, 400)]) == [(0, 200), (200, 400)]
    assert b2q.bins_for_regions([(2000, 4000)], bin_size=1000) == [(2000, 3000), (3000, 4000)]


def test_provenance_digest_unchanged_at_default():
    base = score_provenance_signature(False, None, "kl", 0.1, "cats.yaml", None)
    same = score_provenance_signature(False, None, "kl", 0.1, "cats.yaml", None, bin_size=200)
    other = score_provenance_signature(False, None, "kl", 0.1, "cats.yaml", None, bin_size=1000)
    assert base == same
    assert other[0] != base[0] and "bin_size=1000" in other[1]
    assert "bin_size" not in base[1]


def _write_bigwigs(tmp_path, n_tracks, seed=3):
    pyBigWig = pytest.importorskip("pyBigWig")
    rng = np.random.default_rng(seed)
    paths = []
    step = 100
    starts = np.arange(0, LENGTH - step, step, dtype=np.int64)
    for t in range(n_tracks):
        vals = rng.gamma(0.6, 1.0, size=starts.size)
        vals[(starts > 20000 * (t + 1)) & (starts < 20000 * (t + 1) + 6000)] += 8.0   # one block per track
        p = str(tmp_path / ("t%d.bw" % t))
        bw = pyBigWig.open(p, "w")
        bw.addHeader([(CHROM, LENGTH)])
        bw.addEntries([CHROM] * starts.size, [int(x) for x in starts],
                      ends=[int(x) + step for x in starts], values=[float(v) for v in vals])
        bw.close()
        paths.append(p)
    cs = str(tmp_path / "sim.chrom.sizes")
    with open(cs, "w") as fh:
        fh.write("%s\t%d\n" % (CHROM, LENGTH))
    return paths, cs


def _score(tmp_path, paths, cs, name, extra):
    pytest.importorskip("pysam")
    out = str(tmp_path / (name + ".qcat.bgz"))
    cmd = [sys.executable, os.path.join(REPO, "bigwig_to_qcat.py"), "--bw"] + paths + [
        "--out", out, "--chrom-sizes", cs, "--min-signal", "0", "--no-extras"] + extra
    r = subprocess.run(cmd, capture_output=True, text=True, cwd=str(tmp_path))
    return r, out


def _rows(path):
    with gzip.open(path, "rt") as fh:
        return [ln.rstrip("\n").split("\t") for ln in fh if ln.strip() and not ln.startswith("#")]


def test_bin_size_end_to_end_serial_and_workers(tmp_path):
    paths, cs = _write_bigwigs(tmp_path, 6)
    r200, q200 = _score(tmp_path, paths, cs, "b200", [])
    assert r200.returncode == 0, r200.stdout[-2000:] + r200.stderr[-2000:]
    r1k, q1k = _score(tmp_path, paths, cs, "b1000", ["--bin-size", "1000"])
    assert r1k.returncode == 0, r1k.stdout[-2000:] + r1k.stderr[-2000:]
    r1kw, q1kw = _score(tmp_path, paths, cs, "b1000w", ["--bin-size", "1000", "--jobs", "2"])
    assert r1kw.returncode == 0, r1kw.stdout[-2000:] + r1kw.stderr[-2000:]

    a, b, c = _rows(q200), _rows(q1k), _rows(q1kw)
    assert len(a) == int(np.ceil(LENGTH / 200.0))
    assert len(b) == int(np.ceil(LENGTH / 1000.0))
    widths = set(int(x[2]) - int(x[1]) for x in b[:-1])
    assert widths == {1000}
    assert all(int(x[1]) % 1000 == 0 for x in b)
    assert int(b[-1][2]) == LENGTH                      # last partial bin kept
    assert b == c                                        # spawned workers use the same grid
    # provenance stamp records the non-default grid, and only then
    assert "bin_size=1000" in open(q1k + ".sig").read()
    assert "bin_size" not in open(q200 + ".sig").read()


def test_two_tracks_score_and_one_is_refused(tmp_path):
    paths, cs = _write_bigwigs(tmp_path, 2)
    r2, q2 = _score(tmp_path, paths, cs, "two", [])
    assert r2.returncode == 0, r2.stdout[-2000:] + r2.stderr[-2000:]
    assert len(_rows(q2)) == int(np.ceil(LENGTH / 200.0))
    r1, _ = _score(tmp_path, paths[:1], cs, "one", [])
    assert r1.returncode != 0
    assert "at least 2" in (r1.stdout + r1.stderr)


def test_bin_size_and_bins_bed_are_exclusive(tmp_path):
    paths, cs = _write_bigwigs(tmp_path, 3)
    bed = str(tmp_path / "bins.bed")
    with open(bed, "w") as fh:
        fh.write("%s\t0\t5000\n%s\t5000\t9000\n" % (CHROM, CHROM))
    r, _ = _score(tmp_path, paths, cs, "x", ["--bin-size", "1000", "--bins-bed", bed])
    assert r.returncode != 0
    assert "mutually exclusive" in (r.stdout + r.stderr)
