#!/usr/bin/env python3
# ----------------------------------------------------------------------
# File     : pipeline_resources.py
# Version  : 1.0.0
# Date     : 2026-12-27
# Authors  : Katharina E. Hayer (Nina) and Claude (Anthropic, Fable 5.2),
#            co-created
# ----------------------------------------------------------------------
# Run time and resource use of one or more BEARING pipeline runs, from the
# Snakemake run logs and SLURM accounting.
#
# How: every job Snakemake hands to SLURM leaves a line in the run log
#   "Job 574 has been submitted with SLURM jobid 29383602 (log: .../
#    slurm_logs/rule_perm_sample_one/47_DN_rep1/29383602.log)".
# The script collects these job ids per run (rule and wildcards come from
# the log path), asks sacct for them, and writes
#   <out>.jobs.tsv      one row per SLURM job (all attempts, failed ones too)
#   <out>.by_rule.tsv   per run and rule: jobs, failed, elapsed, core-hours,
#                       peak memory against requested memory, CPU use
#   <out>.summary.txt   per run: first submit, last end, wall-clock time,
#                       jobs, failed attempts, core-hours, peak memory
#   <out>.pdf / .png    four panels: jobs running over time; core-hours,
#                       job duration and peak memory by rule
# A run can have several logs (a run that was stopped and relaunched):
#   --run S35=dn_r67_ctcf0821_run_20261220_1521.log,dn_r67_ctcf0821_run_20261221_*.log
# Wall-clock time of such a run includes the pause between the launches;
# the summary lists each launch as well.
#
# Not counted: rules Snakemake runs on the submit host (localrule), and
# the time the Snakemake process itself spends. Core-hours = elapsed time x
# allocated cores, i.e. what was reserved, not what was used; "CPU use" is
# the used share (TotalCPU / reserved). Peak memory is MaxRSS of the job's
# steps as SLURM sampled it (short spikes can be missed).
#
# sacct is called once per 400 job ids. --sacct-dump FILE saves its raw
# output; --sacct-file FILE reads such a dump instead of calling sacct, so
# the figure can be redrawn later, after the accounting records expire.
# Reads only; writes only the --out files. Needs matplotlib and numpy.
# ASCII-only source.
#
# Usage (from workflow/):
#   python3 pipeline_resources.py \
#     --run "S35=dn_r67_ctcf0821_run_2026122*.log" \
#     --run "logRNA=dn_r67_ctcf0821_log1prna_run_*.log" \
#     --out /mnt/isilon/bassing_lab/integration_paper/pipeline_resources_2026-12-27/runs
import argparse
import datetime as dt
import glob
import os
import re
import subprocess
import sys
from collections import defaultdict

import numpy as np

SUBMIT = re.compile(r"submitted with SLURM jobid (\d+) \(log: (\S+?)\)")
STAMP = re.compile(r"^\[(\w{3} \w{3} +\d+ \d\d:\d\d:\d\d \d{4})\]")
FIELDS = ["JobID", "State", "ElapsedRaw", "TotalCPU", "AllocCPUS", "ReqMem", "MaxRSS",
          "Submit", "Start", "End", "NodeList"]
OK = "COMPLETED"


def parse_run_logs(paths):
    """[(slurm id, rule, wildcards, launch index, log line time)] in log order."""
    jobs, seen = [], set()
    for k, path in enumerate(paths):
        stamp = None
        with open(path, errors="replace") as fh:
            for line in fh:
                m = STAMP.match(line)
                if m:
                    try:
                        stamp = dt.datetime.strptime(" ".join(m.group(1).split()), "%a %b %d %H:%M:%S %Y")
                    except ValueError:
                        pass
                    continue
                m = SUBMIT.search(line)
                if not m or m.group(1) in seen:
                    continue
                seen.add(m.group(1))
                parts = m.group(2).split("/")
                rule, wild = "unknown", ""
                for i, p in enumerate(parts):
                    if p.startswith("rule_"):
                        rule = p[5:]
                        wild = "/".join(parts[i + 1:-1])
                        break
                jobs.append((m.group(1), rule, wild, k, stamp))
    return jobs


def seconds(text):
    """[DD-]HH:MM:SS[.mmm] or MM:SS[.mmm] -> seconds."""
    if not text:
        return 0.0
    days = 0
    if "-" in text:
        d, text = text.split("-", 1)
        days = int(d)
    p = [float(x) for x in text.split(":")]
    while len(p) < 3:
        p.insert(0, 0.0)
    return days * 86400 + p[0] * 3600 + p[1] * 60 + p[2]


def megabytes(text, cpus=1):
    """sacct memory field (1234M, 200G, 4000Mc, 512Kn, plain bytes) -> MB."""
    if not text:
        return float("nan")
    t = text.strip()
    per_cpu = t.endswith("c")
    if t[-1] in "nc":
        t = t[:-1]
    mult = {"K": 1.0 / 1024, "M": 1.0, "G": 1024.0, "T": 1024.0 * 1024}
    try:
        if t[-1] in mult:
            v = float(t[:-1]) * mult[t[-1]]
        else:
            v = float(t) / (1024.0 * 1024)
    except ValueError:
        return float("nan")
    return v * (cpus if per_cpu else 1)


def when(text):
    try:
        return dt.datetime.strptime(text, "%Y-%m-%dT%H:%M:%S")
    except (ValueError, TypeError):
        return None


def call_sacct(ids, since, dump):
    out = []
    for i in range(0, len(ids), 400):
        cmd = ["sacct", "-j", ",".join(ids[i:i + 400]), "-S", since, "-n", "-P",
               "--format=" + ",".join(FIELDS)]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            sys.exit("sacct failed: %s" % r.stderr.strip()[:300])
        out.append(r.stdout)
        print("  sacct %d / %d" % (min(i + 400, len(ids)), len(ids)), flush=True)
    text = "".join(out)
    if dump:
        with open(dump, "w") as fh:
            fh.write(text)
    return text


def read_sacct(text):
    """{job id: dict}; the job line gives state and times, the steps give MaxRSS and TotalCPU."""
    rec = {}
    for line in text.splitlines():
        f = line.split("|")
        if len(f) < len(FIELDS):
            continue
        d = dict(zip(FIELDS, f))
        jid = d["JobID"].split(".")[0]
        r = rec.setdefault(jid, {"rss": float("nan"), "cpu_steps": 0.0})
        rss = megabytes(d["MaxRSS"])
        if rss == rss and not (r["rss"] >= rss):
            r["rss"] = rss
        if "." in d["JobID"]:
            r["cpu_steps"] = max(r["cpu_steps"], seconds(d["TotalCPU"]))
            continue
        cpus = int(d["AllocCPUS"] or 0)
        r.update(state=d["State"].split()[0] if d["State"] else "UNKNOWN",
                 elapsed=float(d["ElapsedRaw"] or 0), cpus=cpus, cpu=seconds(d["TotalCPU"]),
                 req=megabytes(d["ReqMem"], cpus), submit=when(d["Submit"]), start=when(d["Start"]),
                 end=when(d["End"]), node=d["NodeList"])
    for r in rec.values():
        if "state" in r and not r["cpu"]:
            r["cpu"] = r["cpu_steps"]
    return {k: v for k, v in rec.items() if "state" in v}


def main():
    ap = argparse.ArgumentParser(description="Run time and resource use of BEARING pipeline runs (Snakemake + SLURM)")
    ap.add_argument("--run", action="append", required=True, metavar="LABEL=LOG[,LOG...]",
                    help="a run and its Snakemake log(s); shell patterns allowed; repeat for each run")
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--top", type=int, default=14, help="rules shown by name in the figure (default 14)")
    ap.add_argument("--since", default=None, help="sacct start date YYYY-MM-DD (default: 3 days before the first log line)")
    ap.add_argument("--sacct-file", default=None, help="read a saved sacct dump instead of calling sacct")
    ap.add_argument("--sacct-dump", default=None, help="save the raw sacct output here (default <out>.sacct.txt)")
    a = ap.parse_args()

    runs, order = {}, []
    for spec in a.run:
        if "=" not in spec:
            sys.exit("--run needs LABEL=LOG[,LOG...]: %s" % spec)
        label, pats = spec.split("=", 1)
        paths = []
        for p in pats.split(","):
            hit = sorted(glob.glob(p.strip()), key=os.path.getmtime)
            if not hit:
                sys.exit("no log matches %s" % p)
            paths += hit
        jobs = parse_run_logs(paths)
        if not jobs:
            sys.exit("%s: no 'submitted with SLURM jobid' lines in %s" % (label, ", ".join(paths)))
        runs[label] = dict(paths=paths, jobs=jobs)
        order.append(label)
        print("%s: %d log(s), %d SLURM jobs" % (label, len(paths), len(jobs)))

    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    ids = [j[0] for lab in order for j in runs[lab]["jobs"]]
    if a.sacct_file:
        text = open(a.sacct_file).read()
    else:
        stamps = [j[4] for lab in order for j in runs[lab]["jobs"] if j[4]]
        since = a.since or ((min(stamps) - dt.timedelta(days=3)).strftime("%Y-%m-%d") if stamps else "now-60days")
        text = call_sacct(ids, since, a.sacct_dump or a.out + ".sacct.txt")
    acct = read_sacct(text)

    rows = []
    for lab in order:
        missing = 0
        for jid, rule, wild, launch, _ in runs[lab]["jobs"]:
            r = acct.get(jid)
            if r is None:
                missing += 1
                continue
            rows.append(dict(run=lab, launch=launch + 1, id=jid, rule=rule, wild=wild, **r))
        runs[lab]["missing"] = missing
        if missing:
            print("%s: %d job ids not found by sacct (expired records?)" % (lab, missing))
    if not rows:
        sys.exit("sacct returned none of the jobs")

    with open(a.out + ".jobs.tsv", "w") as fh:
        fh.write("run\tlaunch\tslurm_id\trule\twildcards\tstate\telapsed_s\tcpus\tcore_hours\tcpu_used_s\t"
                 "req_mem_mb\tmax_rss_mb\tsubmit\tstart\tend\tnode\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in (
                r["run"], r["launch"], r["id"], r["rule"], r["wild"], r["state"], int(r["elapsed"]), r["cpus"],
                "%.3f" % (r["elapsed"] * r["cpus"] / 3600.0), int(r["cpu"]), "%.0f" % r["req"], "%.0f" % r["rss"],
                r["submit"], r["start"], r["end"], r["node"])) + "\n")

    def core_h(rs):
        return sum(r["elapsed"] * r["cpus"] for r in rs) / 3600.0

    by = defaultdict(list)
    for r in rows:
        by[(r["run"], r["rule"])].append(r)
    total = defaultdict(float)
    for (lab, rule), rs in by.items():
        total[rule] += core_h(rs)
    rules = sorted(total, key=lambda k: -total[k])

    with open(a.out + ".by_rule.tsv", "w") as fh:
        fh.write("run\trule\tjobs\tnot_completed\tcore_hours\tcore_hours_not_completed\telapsed_median_min\t"
                 "elapsed_max_min\tcpus\treq_mem_gb\tmax_rss_gb_median\tmax_rss_gb_max\tpeak_over_requested\tcpu_use\n")
        for rule in rules:
            for lab in order:
                rs = by.get((lab, rule))
                if not rs:
                    continue
                done = [r for r in rs if r["state"] == OK] or rs
                el = np.array([r["elapsed"] for r in done]) / 60.0
                rss = np.array([r["rss"] for r in rs if r["rss"] == r["rss"]]) / 1024.0
                req = np.nanmax([r["req"] for r in rs]) / 1024.0
                reserved = sum(r["elapsed"] * r["cpus"] for r in rs)
                fh.write("\t".join(str(x) for x in (
                    lab, rule, len(rs), sum(r["state"] != OK for r in rs), "%.1f" % core_h(rs),
                    "%.1f" % core_h([r for r in rs if r["state"] != OK]), "%.1f" % np.median(el), "%.1f" % el.max(),
                    max(r["cpus"] for r in rs), "%.1f" % req,
                    "%.2f" % np.median(rss) if len(rss) else "NA", "%.2f" % rss.max() if len(rss) else "NA",
                    "%.2f" % (rss.max() / req) if len(rss) and req > 0 else "NA",
                    "%.2f" % (sum(r["cpu"] for r in rs) / reserved) if reserved else "NA")) + "\n")

    def hours(td):
        return td.total_seconds() / 3600.0

    with open(a.out + ".summary.txt", "w") as fh:
        w = lambda s="": fh.write(s + "\n")
        w("pipeline_resources.py 1.0.0   written %s" % dt.datetime.now().strftime("%Y-%m-%d %H:%M"))
        w("Core-hours = elapsed x allocated cores (reserved). Jobs run on the submit host are not included.")
        for lab in order:
            rs = [r for r in rows if r["run"] == lab]
            sub = [r["submit"] for r in rs if r["submit"]]
            end = [r["end"] for r in rs if r["end"]]
            w()
            w("RUN %s" % lab)
            for p in runs[lab]["paths"]:
                w("  log: %s" % p)
            if sub and end:
                w("  first job submitted %s; last job ended %s; wall clock %.1f h (%.2f days)" % (
                    min(sub), max(end), hours(max(end) - min(sub)), hours(max(end) - min(sub)) / 24.0))
            for k in sorted(set(r["launch"] for r in rs)):
                ls = [r for r in rs if r["launch"] == k]
                s2 = [r["submit"] for r in ls if r["submit"]]
                e2 = [r["end"] for r in ls if r["end"]]
                if s2 and e2 and len(runs[lab]["paths"]) > 1:
                    w("  launch %d: %s to %s = %.1f h; %d jobs, %d not completed" % (
                        k, min(s2), max(e2), hours(max(e2) - min(s2)), len(ls), sum(r["state"] != OK for r in ls)))
            bad = [r for r in rs if r["state"] != OK]
            states = defaultdict(int)
            for r in bad:
                states[r["state"]] += 1
            w("  SLURM jobs %d; not completed %d%s%s" % (
                len(rs), len(bad), " (" + ", ".join("%s %d" % kv for kv in sorted(states.items())) + ")" if bad else "",
                "; not found by sacct %d" % runs[lab]["missing"] if runs[lab]["missing"] else ""))
            w("  core-hours %.0f, of which %.0f in jobs that did not complete" % (core_h(rs), core_h(bad)))
            reserved = sum(r["elapsed"] * r["cpus"] for r in rs)
            w("  CPU use %.0f%% of the reserved core time" % (100.0 * sum(r["cpu"] for r in rs) / reserved if reserved else 0))
            rss = [(r["rss"], r["rule"], r["req"]) for r in rs if r["rss"] == r["rss"]]
            if rss:
                top = max(rss)
                w("  highest peak memory %.1f GB (rule %s, requested %.0f GB)" % (top[0] / 1024, top[1], top[2] / 1024))
            w("  five rules with the most core-hours:")
            mine = sorted(((core_h(v), k[1], len(v)) for k, v in by.items() if k[0] == lab), reverse=True)[:5]
            for ch, rule, n in mine:
                w("    %-28s %8.0f core-hours  %5d jobs" % (rule, ch, n))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    pal = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#666666", "#E69F00"]
    col = {lab: pal[i % len(pal)] for i, lab in enumerate(order)}
    shown = rules[:a.top]
    rest = rules[a.top:]
    names = shown + (["other (%d rules)" % len(rest)] if rest else [])
    group = lambda rule: rule if rule in shown else names[-1]
    y = {n: i for i, n in enumerate(names)}
    nr = len(order)
    off = lambda i: (i - (nr - 1) / 2.0) * (0.8 / nr)

    fig = plt.figure(figsize=(13.5, 9.5))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.0, 1.9], hspace=0.32, wspace=0.08,
                          left=0.19, right=0.985, top=0.94, bottom=0.09)
    ax = fig.add_subplot(gs[0, :])
    for lab in order:
        rs = [r for r in rows if r["run"] == lab and r["start"] and r["end"] and r["submit"]]
        if not rs:
            continue
        t0 = min(r["submit"] for r in rs)
        ev = sorted([(hours(r["start"] - t0), 1) for r in rs] + [(hours(r["end"] - t0), -1) for r in rs])
        xs, ys, n = [0.0], [0], 0
        for t, d in ev:
            xs += [t, t]
            ys += [n, n + d]
            n += d
        ax.plot(xs, ys, color=col[lab], lw=1.2, label="%s: %.1f h, %.0f core-hours, %d jobs" % (
            lab, max(xs), core_h([r for r in rows if r["run"] == lab]), len([r for r in rows if r["run"] == lab])))
    ax.set_xlabel("hours since the first job of the run was submitted")
    ax.set_ylabel("SLURM jobs running")
    ax.set_title("Jobs running over time", loc="left", fontsize=11)
    ax.legend(frameon=False, fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)

    axb = fig.add_subplot(gs[1, 0])
    axc = fig.add_subplot(gs[1, 1], sharey=axb)
    axd = fig.add_subplot(gs[1, 2], sharey=axb)
    h = 0.8 / nr
    for i, lab in enumerate(order):
        okh, badh, el, mem = defaultdict(float), defaultdict(float), defaultdict(list), defaultdict(list)
        for r in rows:
            if r["run"] != lab:
                continue
            g = group(r["rule"])
            (okh if r["state"] == OK else badh)[g] += r["elapsed"] * r["cpus"] / 3600.0
            if r["state"] == OK:
                el[g].append(r["elapsed"] / 60.0)
            mem[g].append((r["rss"] / 1024.0, r["req"] / 1024.0))
        pos = np.array([y[n] + off(i) for n in names])
        a_ok = np.array([okh[n] for n in names])
        a_bad = np.array([badh[n] for n in names])
        axb.barh(pos, a_ok, height=h, color=col[lab], label=lab)
        axb.barh(pos, a_bad, left=a_ok, height=h, color=col[lab], alpha=0.35, hatch="////", edgecolor="white", lw=0)
        for n in names:
            if el[n]:
                v = np.array(el[n])
                axc.plot([max(v.min(), 0.02), v.max()], [y[n] + off(i)] * 2, color=col[lab], lw=1.5, alpha=0.6)
                axc.plot([np.median(v)], [y[n] + off(i)], "o", color=col[lab], ms=4.5)
            m = np.array(mem[n]) if mem[n] else np.zeros((0, 2))
            rss = m[:, 0][m[:, 0] == m[:, 0]] if len(m) else []
            if len(rss):
                axd.plot([max(np.median(rss), 0.01), max(rss.max(), 0.01)], [y[n] + off(i)] * 2, color=col[lab], lw=1.5, alpha=0.6)
                axd.plot([max(rss.max(), 0.01)], [y[n] + off(i)], "o", color=col[lab], ms=4.5)
            if len(m) and np.isfinite(m[:, 1]).any():
                axd.plot([np.nanmax(m[:, 1])], [y[n] + off(i)], marker="|", color=col[lab], ms=11, mew=1.8)
    axb.set_yticks(range(len(names)))
    axb.set_yticklabels(names, fontsize=8.5)
    axb.invert_yaxis()
    axb.set_xlabel("core-hours\n(hatched: jobs that did not complete)")
    axb.set_title("Reserved core time by rule", loc="left", fontsize=11)
    axb.legend(frameon=False, fontsize=9, loc="lower right")
    axc.set_xscale("log")
    axc.set_xlabel("minutes per completed job\n(dot: median; line: shortest to longest)")
    axc.set_title("Job duration", loc="left", fontsize=11)
    axd.set_xscale("log")
    axd.set_xlabel("GB (dot: highest peak; line: from the median\npeak; upright bar: requested)")
    axd.set_title("Peak memory against requested", loc="left", fontsize=11)
    for x in (axb, axc, axd):
        x.spines[["top", "right"]].set_visible(False)
        x.grid(axis="x", color="#dddddd", lw=0.6)
        x.set_axisbelow(True)
    for x in (axc, axd):
        plt.setp(x.get_yticklabels(), visible=False)
    fig.savefig(a.out + ".pdf")
    fig.savefig(a.out + ".png", dpi=200)
    print(open(a.out + ".summary.txt").read())
    print("wrote %s.{jobs.tsv,by_rule.tsv,summary.txt,pdf,png}" % a.out)


if __name__ == "__main__":
    main()
