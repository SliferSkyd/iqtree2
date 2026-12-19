#!/usr/bin/env python3
"""Raw_results/ of the hPartition-datasets deposit, rebuilt from the rerun, in the deposit's formats.

  SimDNA1.csv, SimDNA2.csv  loci,replicate,method,RF,maxRF,nRF,BIC
      RF: unrooted Robinson-Foulds distance to the true tree, as in sim_rf_all.py; maxRF = 2(n-3);
      nRF = RF / maxRF. BIC: hPartition and gPartition from the stock IQ-TREE evaluation of their
      scheme (aln.iqtree); PsiPartition its own best BIC, i.e. that of the iteration whose tree is used.
  Var_Invar.csv             Dataset,Partition_Name,Total_Sites,Variant,Invariant
      per subset of hPartition's scheme on the eight DNA datasets of Figures 5 and 6, from the
      evaluation report (out/dna/hPar-score/<ds>/aln.iqtree), as make_invariant_figs.py reads it.
Usage: make_raw_results.py OUT_DIR"""
import csv, glob, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import importlib.util

R = os.path.dirname(os.path.abspath(__file__)); D = os.environ.get("DATA", "../hPartition-datasets")
OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)

# reuse the RF and BIC helpers of sim_rf_all.py without running its main body
src = open(f"{R}/sim_rf_all.py").read().split("rows, missing = [], []")[0]
ns = {"__file__": f"{R}/sim_rf_all.py"}; sys.argv = sys.argv[:1] + ["."]
exec(compile(src, "sim_rf_all.py", "exec"), ns)
rf, bic, tree_eval = ns["rf"], ns["bic"], ns["tree_eval"]

def psi_best(o):
    best = None
    for it in glob.glob(f"{o}/Psi/iters/*/aln.iqtree"):
        b = bic(it)
        if b and (best is None or b < best[0]): best = (b, os.path.dirname(it) + "/aln.treefile")
    return best

for s, sub, name in (("sim1", "simulated-1", "SimDNA1"), ("sim2", "simulated-2", "SimDNA2")):
    rows = []
    cats = sorted(os.listdir(f"{D}/DNA/{sub}"), key=lambda c: int(re.search(r"(\d+)$", c)[1]))
    for cat in cats:
        loci = int(re.search(r"(\d+)$", cat)[1])
        for tf in sorted(glob.glob(f"{D}/DNA/{sub}/{cat}/*.tree"), key=lambda p: int(os.path.basename(p)[:-5])):
            rep = int(os.path.basename(tf)[:-5]); o = f"{R}/out/sim/{s}/{cat}/{rep}"
            for meth, short in (("hPartition", "hPar"), ("gPartition", "gPar"), ("PsiPartition", None)):
                if short:
                    t = tree_eval(o, short)
                    b = t and bic(os.path.dirname(t) + "/aln.iqtree")
                else:
                    best = psi_best(o); b, t = best if best else (None, None)
                if not t: sys.exit(f"missing {name} {cat} {rep} {meth}")
                d, mx = rf(tf, t)
                rows.append([loci, rep, meth, d, mx, f"{d / mx:.6f}", f"{b:.4f}"])
    with open(f"{OUT}/{name}.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["loci", "replicate", "method", "RF", "maxRF", "nRF", "BIC"]); w.writerows(rows)
    print(name, len(rows), "rows")

rows = []
for ds in ["Noctuidae", "Choreutidae", "Morpho", "Arctiina", "Pieridae", "Coenonymphina", "Calisto", "Geometridae"]:
    t = open(f"{R}/out/dna/hPar-score/{ds}/aln.iqtree").read()
    for s_, i, pname in re.findall(r"^\s*\d+\s+DNA\s+\d+\s+(\d+)\s+\d+\s+\d+\s+(\d+)\s+\d+\s+(\S+)\s*$", t, re.M):
        rows.append([ds, pname, int(s_), int(s_) - int(i), int(i)])
with open(f"{OUT}/Var_Invar.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["Dataset", "Partition_Name", "Total_Sites", "Variant", "Invariant"]); w.writerows(rows)
print("Var_Invar", len(rows), "rows")
