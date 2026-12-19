#!/usr/bin/env python3
"""Paired comparison of the rerun hPartition with the earlier gPartition / PsiPartition (and the
earlier hPartition) on SimDNA1/2, as in the paper: per alignment better / worse / tied on RF,
and a two-sided Wilcoxon signed-rank test over the non-tied pairs."""
import os
import csv, io, subprocess, sys
from scipy.stats import wilcoxon
R = os.environ.get("RERUN_ROOT", os.getcwd()); D = os.environ.get("DATA", "../hPartition-datasets")
new = {}
for r in csv.DictReader(io.StringIO(subprocess.run([sys.executable, f"{R}/sim_rf.py", "--csv"], capture_output=True, text=True).stdout)):
    new[(r["set"], int(r["loci"]), int(r["replicate"]))] = int(r["RF"])
old = {}
for s, f in (("sim1", "SimDNA1.csv"), ("sim2", "SimDNA2.csv")):
    for r in csv.DictReader(open(f"{D}/Raw_results/{f}")):
        old[(s, int(r["loci"]), int(r["replicate"]), r["method"])] = int(r["RF"])
for s, name in (("sim1", "SimDNA1"), ("sim2", "SimDNA2")):
    keys = [k for k in new if k[0] == s]
    if not keys: continue
    print(f"== {name}: {len(keys)} alignments")
    for m in ("gPartition", "PsiPartition", "hPartition"):
        pairs = [(new[k], old[k + (m,)]) for k in keys if k + (m,) in old]
        b = sum(a < o for a, o in pairs); w = sum(a > o for a, o in pairs); t = len(pairs) - b - w
        diff = [a - o for a, o in pairs if a != o]
        p = wilcoxon(diff).pvalue if len(diff) > 0 else float("nan")
        mean_new = sum(a for a, _ in pairs) / len(pairs); mean_old = sum(o for _, o in pairs) / len(pairs)
        label = "earlier hPartition" if m == "hPartition" else m
        print(f"  vs {label:<19} better {b:>3}  worse {w:>3}  tied {t:>3}   mean RF {mean_new:.2f} vs {mean_old:.2f}   p = {p:.2g}")
