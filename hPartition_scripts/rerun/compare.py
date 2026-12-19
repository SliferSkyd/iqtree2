#!/usr/bin/env python3
"""Compare run times of finished partitioning jobs with the values in the manuscript.

Run times come from each tool's own clock:
  hPar     "hPartition before merging took" (from a -hPartition-pf run) or "Split partitions took"
  hPar-PF  "Split partitions took"
  gPar     RUNTIME line: Finish - Start
  mPar     RUNTIME line: Finish - Start
  Psi      no clock of its own: wall time of the job (.start/.end)
"""
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_jobs import DNA, DNA_HPAR, PROT, secs  # noqa: E402  (make_jobs only defines tables)

R = os.environ.get("RERUN_ROOT", os.getcwd())


def iq_time(text, label):
    m = re.search(label + r" (\d+)h:(\d+)m:(\d+)s \(of wall-clock time\)", text)
    return int(m[1]) * 3600 + int(m[2]) * 60 + int(m[3]) if m else None


def runtime_line(text):
    m = re.search(r"RUNTIME:.*?Start:\s*([\d.]+).*Finish:?\s*([\d.]+)", text)
    return float(m[2]) - float(m[1]) if m else None


def fmt(s):
    if s is None:
        return "-"
    s = int(round(s))
    h, m, x = s // 3600, s % 3600 // 60, s % 60
    return f"{h}h{m:02d}m{x:02d}s" if h else (f"{m}m{x:02d}s" if m else f"{x}s")


def read(p):
    try:
        with open(p, errors="replace") as f:
            return f.read()
    except OSError:
        return ""


def old_time(cat, method, ds):
    if cat == "dna":
        if method == "hPar":
            return secs(DNA_HPAR[ds])
        pf, g, p = DNA[ds]
        return secs({"hPar-PF": pf, "gPar": g, "Psi": p or ""}[method]) or None
    if cat == "prot":
        h, p, m = PROT[ds]
        return secs({"hPar": h, "Psi": p or "", "mPar": m or ""}[method]) or None
    return None


rows = []
for cat in ("dna", "prot", "rna"):
    for method in ("hPar-PF", "hPar", "gPar", "mPar", "Psi"):
        base = f"{R}/out/{cat}/{method}"
        if not os.path.isdir(base):
            continue
        for ds in sorted(os.listdir(base)):
            d = f"{base}/{ds}"
            log = read(f"{d}/cmd.log")
            new = None
            if method == "hPar-PF":
                new = iq_time(log, "Split partitions took")
                # hPartition time from the same run
                h = iq_time(log, "hPartition before merging took")
                if h is not None:
                    rows.append((cat, "hPar", ds, h, old_time(cat, "hPar", ds)))
            elif method == "hPar":
                new = iq_time(log, "Split partitions took")
            elif method in ("gPar", "mPar"):
                new = runtime_line(log)
            elif method == "Psi" and os.path.exists(f"{d}/.end"):
                new = float(read(f"{d}/.end")) - float(read(f"{d}/.start"))
            if new is not None:
                rows.append((cat, method, ds, new, old_time(cat, method, ds)))

print(f"{'cat':<5}{'method':<9}{'dataset':<16}{'new':>12}{'paper':>12}{'new/paper':>11}")
for cat, method, ds, new, old in sorted(rows):
    ratio = f"{new / old:.2f}x" if old else "-"
    print(f"{cat:<5}{method:<9}{ds:<16}{fmt(new):>12}{fmt(old):>12}{ratio:>11}")
