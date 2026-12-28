#!/usr/bin/env python3
# ----------------------------------------------------------------------
# File     : contact_scale_check.py
# Version  : 1.0.0
# Date     : 2026-12-28
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# ----------------------------------------------------------------------
# Does the Trbv1 result of the DN-versus-V1P run depend on the SCALE of
# the contact (virtual 4C) track?
#
# Why: in the Trbv1 window the contact track has values of 7 to 12 where
# the other six tracks are mostly below 1, and it has signal on a small
# part of the genome only, so its background share is tiny. Both make it
# dominate the score of every bin there, in DN and in V1P. The reported
# "98.4 percent of the differential is contact" may therefore say more
# about the scale of the track than about the deletion.
#
#   run   writes copies of the contact BigWig of every sample multiplied
#         by each factor of --scales (1 = unchanged), then scores every
#         sample genome-wide once per factor with the pipeline's scorer
#         and the settings of the run (--min-signal 0.1, kl, prior 1, the
#         panel YAML, the run's merged blacklist). No permutations.
#         Output <out>/s_<factor>/<sample>.qcat.bgz
#   read  per factor: differential = mean of the replicates of --contrast
#         A minus mean of B, per track; statistic = sum of the absolute
#         per-track differences (l1); tested = l1 >= --floor (0.5).
#         For --region (Trbv1, chr6:40,880,000-40,905,000):
#           bins tested, bins with A higher
#           share of every track in the summed absolute differential
#           best rank among all tested autosomal bins, bins in the top 1%
#           share of the contact track in the mean score of A and of B
#         Cis-reach comparison inside --reach (chr6:35-48 Mb): windows of
#         the width of the region on a grid through the region; number of
#         windows whose summed contact differential (A higher) is at least
#         that of the region, and the same for the summed l1.
#
# LIMITS: scores only, no permutation null and no p-value. The cis-reach
# count here does NOT exclude the other Tcrb test regions (the manuscript
# excludes them: 496 windows), so the counts are not the manuscript's.
# The blacklist is the one given (of the run that was scored before), not
# one detected again for this set of tracks.
# Reads BigWigs and score files; writes only under --out. ASCII only.
#
# Usage:
#   python3 contact_scale_check.py run  --repo R --sheet S --base-dir D \
#       --categories Y --chrom-sizes C --blacklist B --out O \
#       [--scales 1,0.25,0.1] [--track 7] [--jobs 8]
#   python3 contact_scale_check.py read --repo R --sheet S --chrom-sizes C \
#       --out O [--scales 1,0.25,0.1] [--contrast DN:V1P]
import argparse
import os
import re
import subprocess
import sys

VERSION = "1.0.0"
AUTO = re.compile(r"^chr[0-9]+$")


def read_sheet(path):
    rows = {}
    with open(path) as fh:
        lines = [l.rstrip("\n") for l in fh if l.strip() and not l.startswith("#")]
    hd = lines[0].split("\t")
    for l in lines[1:]:
        r = dict(zip(hd, l.split("\t")))
        if (r.get("bw") or "").strip():
            rows[r["sample"]] = (r["condition"], [x.strip() for x in r["bw"].split(",")])
    return rows


def scale_bigwig(src, dst, factor):
    import pyBigWig
    a = pyBigWig.open(src)
    chroms = a.chroms()
    b = pyBigWig.open(dst, "w")
    b.addHeader(sorted(chroms.items()))
    n = 0
    for c in sorted(chroms):
        iv = a.intervals(c)
        if not iv:
            continue
        b.addEntries([c] * len(iv), [i[0] for i in iv], ends=[i[1] for i in iv],
                     values=[float(i[2]) * factor for i in iv])
        n += len(iv)
    a.close()
    b.close()
    return n


def cmd_run(a):
    sheet = read_sheet(a.sheet)
    scorer = os.path.join(a.repo, "bigwig_to_qcat.py")
    for p in (scorer, a.categories, a.chrom_sizes, a.blacklist):
        if not os.path.exists(p):
            sys.exit("ERROR: not found: %s" % p)
    k = a.track - 1
    for sc in a.scales.split(","):
        d = os.path.join(a.out, "s_%s" % sc)
        os.makedirs(d, exist_ok=True)
        done = {}
        for s, (cond, bws) in sheet.items():
            bws = [b if os.path.isabs(b) else os.path.normpath(os.path.join(a.base_dir, b)) for b in bws]
            for b in bws:
                if not os.path.exists(b):
                    sys.exit("ERROR: missing BigWig %s" % b)
            if k >= len(bws):
                sys.exit("ERROR: sample %s has %d tracks, --track is %d" % (s, len(bws), a.track))
            src = bws[k]
            if float(sc) != 1.0:
                if src not in done:
                    dst = os.path.join(d, os.path.basename(src)[:-3] + "_x%s.bw" % sc)
                    n = scale_bigwig(src, dst, float(sc))
                    print("scaled %s by %s: %d intervals -> %s" % (os.path.basename(src), sc, n, dst), flush=True)
                    done[src] = dst
                bws[k] = done[src]
            out = os.path.join(d, "%s.qcat.bgz" % s)
            if os.path.exists(out) and os.path.getsize(out) > 0 and not a.force:
                print("exists, skipped: %s" % out, flush=True)
                continue
            cmd = [sys.executable, scorer, "--bw"] + bws + [
                "--sample-name", s, "--out", out, "--categories", a.categories,
                "--chrom-sizes", a.chrom_sizes, "--blacklist", a.blacklist,
                "--min-signal", "0.1", "--score-method", "kl", "--prior-strength", "1",
                "--jobs", str(a.jobs)]
            print("scoring scale=%s %s" % (sc, s), flush=True)
            with open(os.path.join(d, "%s.log" % s), "w") as lf:
                rc = subprocess.call(cmd, stdout=lf, stderr=subprocess.STDOUT)
            if rc != 0 or not os.path.exists(out):
                sys.exit("ERROR: scoring failed for scale=%s %s; see %s" % (sc, s, os.path.join(d, "%s.log" % s)))
    print("run done: %s" % a.out)


def load(path, bp, nb, order, ntr):
    import numpy as np
    out = {c: np.zeros((nb[c], ntr), dtype=np.float32) for c in order}
    for chrom, start, end, tot, per in bp.parse_qcat(path, min_signal=float("-inf")):
        m = out.get(chrom)
        if m is None:
            continue
        i = start // 200
        if i < len(m):
            for t, v in per.items():
                if 1 <= t <= ntr:
                    m[i, t - 1] = v
    return np.concatenate([out[c] for c in order])


def cmd_read(a):
    import numpy as np
    sys.path.insert(0, a.repo)
    import bearing_pvalue as bp
    sheet = read_sheet(a.sheet)
    ntr = len(next(iter(sheet.values()))[1])
    names = a.names.split(",") if a.names else ["track%d" % (i + 1) for i in range(ntr)]
    if len(names) != ntr:
        sys.exit("ERROR: --names has %d entries, the sheet has %d tracks" % (len(names), ntr))
    sizes = {}
    with open(a.chrom_sizes) as fh:
        for l in fh:
            f = l.split()
            if len(f) >= 2 and AUTO.match(f[0]):
                sizes[f[0]] = int(f[1])
    order = sorted(sizes)
    nb = {c: sizes[c] // 200 + 1 for c in order}
    off, o = {}, 0
    for c in order:
        off[c] = o
        o += nb[c]

    def span(reg):
        m = re.match(r"(\w+):(\d+)-(\d+)$", reg.replace(",", ""))
        if not m or m.group(1) not in off:
            sys.exit("ERROR: bad region %r" % reg)
        return m.group(1), int(m.group(2)), int(m.group(3))
    rc, rs, re_ = span(a.region)
    hc, hs, he = span(a.reach)
    if hc != rc:
        sys.exit("ERROR: --region and --reach are on different chromosomes")
    r0, r1 = off[rc] + rs // 200, off[rc] + re_ // 200
    w = r1 - r0
    A, B = a.contrast.split(":")
    k = a.track - 1
    lines = ["contact_scale_check.py %s   contrast %s minus %s; region %s (%d bins); contact = track %d (%s); floor %g; "
             "autosomes; scores only" % (VERSION, A, B, a.region, w, a.track, names[k], a.floor),
             "LIMIT: no permutation null; cis-reach windows are not the manuscript's (no Tcrb regions excluded).", ""]
    head = (["scale", "tested_genome", "region_tested", "region_%s_higher" % A, "best_rank", "in_top1pct"] +
            ["share_%s" % n for n in names] + ["contact_share_score_%s" % A, "contact_share_score_%s" % B,
            "reach_windows", "windows_contact_ge_region", "windows_l1_ge_region"])
    lines.append("\t".join(head))
    for sc in a.scales.split(","):
        d = os.path.join(a.out, "s_%s" % sc)
        mean = {}
        for cond in (A, B):
            reps = [s for s, (c, _) in sheet.items() if c == cond]
            if not reps:
                sys.exit("ERROR: no sample of condition %s in the sheet" % cond)
            acc = None
            for s in reps:
                p = os.path.join(d, "%s.qcat.bgz" % s)
                if not os.path.exists(p):
                    sys.exit("ERROR: missing %s (run first)" % p)
                m = load(p, bp, nb, order, ntr)
                acc = m if acc is None else acc + m
            mean[cond] = acc / len(reps)
        diff = mean[A] - mean[B]
        l1 = np.abs(diff).sum(1)
        tested = l1 >= a.floor
        nt = int(tested.sum())
        reg = np.arange(r0, r1)
        rt = reg[tested[reg]]
        absum = np.abs(diff[rt]).sum()
        shares = [100.0 * np.abs(diff[rt, i]).sum() / absum if absum > 0 else float("nan") for i in range(ntr)]
        best = float(l1[reg].max())
        rank = int((l1[tested] > best).sum()) + 1 if nt else 0
        thr = np.sort(l1[tested])[::-1][max(int(0.01 * nt) - 1, 0)] if nt else float("inf")
        top1 = int((l1[rt] >= thr).sum())
        csh = []
        for cond in (A, B):
            tot = mean[cond][reg].sum()
            csh.append(100.0 * mean[cond][reg, k].sum() / tot if tot > 0 else float("nan"))
        # cis-reach windows on a grid through the region
        first = r0 - ((r0 - (off[rc] + hs // 200)) // w) * w
        starts = np.arange(first, off[rc] + he // 200 - w + 1, w)
        cs = np.array([diff[s:s + w, k].sum() for s in starts])
        ls = np.array([l1[s:s + w].sum() for s in starts])
        me = int(np.where(starts == r0)[0][0])
        row = [sc, nt, len(rt), int((diff[rt].sum(1) > 0).sum()), rank, top1] + ["%.1f" % v for v in shares] + \
              ["%.1f" % csh[0], "%.1f" % csh[1], len(starts), int((cs >= cs[me]).sum()), int((ls >= ls[me]).sum())]
        lines.append("\t".join(str(v) for v in row))
        print(lines[-1], flush=True)
    out = os.path.join(a.out, "contact_scale_check.summary.txt")
    with open(out, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines[:4]))
    print("wrote %s" % out)


def main():
    ap = argparse.ArgumentParser(description="Does the Trbv1 result depend on the scale of the contact track?")
    sub = ap.add_subparsers(dest="cmd", required=True)
    for nm in ("run", "read"):
        p = sub.add_parser(nm)
        p.add_argument("--repo", required=True, help="folder with bigwig_to_qcat.py and bearing_pvalue.py")
        p.add_argument("--sheet", required=True)
        p.add_argument("--chrom-sizes", required=True)
        p.add_argument("--out", required=True)
        p.add_argument("--scales", default="1,0.25,0.1")
        p.add_argument("--track", type=int, default=7, help="1-based index of the contact track (default 7)")
        if nm == "run":
            p.add_argument("--base-dir", required=True, help="folder the bw paths of the sheet are relative to")
            p.add_argument("--categories", required=True)
            p.add_argument("--blacklist", required=True)
            p.add_argument("--jobs", type=int, default=8)
            p.add_argument("--force", action="store_true")
        else:
            p.add_argument("--contrast", default="DN:V1P")
            p.add_argument("--region", default="chr6:40880000-40905000")
            p.add_argument("--reach", default="chr6:35000000-48000000")
            p.add_argument("--floor", type=float, default=0.5)
            p.add_argument("--names", default="RNA+,RNA-,CTCF,Cohesin,NIPBL,H3K27ac,4C_RC")
    a = ap.parse_args()
    (cmd_run if a.cmd == "run" else cmd_read)(a)


if __name__ == "__main__":
    main()
