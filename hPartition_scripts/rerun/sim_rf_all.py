#!/usr/bin/env python3
"""RF distance to the true tree of all three rerun methods on SimDNA1/2, and the paired comparison
of hPartition with each other method (better / worse / tied, two-sided Wilcoxon signed-rank on the
non-tied pairs, as in the paper).
  hPartition : out/sim/<set>/<cat>/<rep>/hPar-score[-test]/aln.treefile
  gPartition : out/sim/<set>/<cat>/<rep>/gPar-score[-test]/aln.treefile
  PsiPartition: out/sim/<set>/<cat>/<rep>/Psi/iters/<n>/aln.treefile of the iteration with the lowest
               BIC, i.e. the tree of PsiPartition's chosen scheme (shim/psi-sim keeps every iteration).
Writes per_rep.csv (category, rep, method, RF) for hPartition_scripts/simulated/plot.py.
Usage: sim_rf_all.py [out_dir]"""
import csv, glob, os, re, sys
from scipy.stats import wilcoxon
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from Bio import Phylo

def splits(path):
    t = Phylo.read(path, "newick"); taxa = frozenset(c.name for c in t.get_terminals())
    out = set()
    for c in t.get_nonterminals():
        s = frozenset(x.name for x in c.get_terminals())
        if 1 < len(s) < len(taxa) - 1:
            out.add(min(s, taxa - s, key=lambda z: sorted(z)))
    return out, len(taxa)

def rf(a, b):
    """unrooted RF (as ete3 robinson_foulds(unrooted_trees=True)); max 2(n-3)"""
    sa, n = splits(a); sb, _ = splits(b)
    return len(sa ^ sb), 2 * (n - 3)

def bic(path):
    try: m = re.search(r"\(BIC\) score: ([\d.]+)", open(path, errors="ignore").read())
    except OSError: return None
    return float(m[1]) if m else None
R = os.environ.get("RERUN_ROOT", os.getcwd()); D = os.environ.get("DATA", "../hPartition-datasets")
out = sys.argv[1] if len(sys.argv) > 1 else "."

def tree_eval(o, m):
    for sc in (f"{m}-score", f"{m}-score-test"):
        if bic(f"{o}/{sc}/aln.iqtree"): return f"{o}/{sc}/aln.treefile"

def tree_psi(o):
    best = None
    for it in glob.glob(f"{o}/Psi/iters/*/aln.iqtree"):
        b = bic(it)
        if b and (best is None or b < best[0]): best = (b, os.path.dirname(it) + "/aln.treefile")
    return best and best[1]

rows, missing = [], []
for s, sub, name in (("sim1", "simulated-1", "SimDNA1"), ("sim2", "simulated-2", "SimDNA2")):
    for cat in sorted(os.listdir(f"{D}/DNA/{sub}")):
        for tf in sorted(glob.glob(f"{D}/DNA/{sub}/{cat}/*.tree")):
            rep = int(os.path.basename(tf)[:-5]); o = f"{R}/out/sim/{s}/{cat}/{rep}"
            loci = re.search(r"(\d+)$", cat)[1]
            for meth, t in (("hPartition", tree_eval(o, "hPar")), ("gPartition", tree_eval(o, "gPar")),
                            ("PsiPartition", tree_psi(o))):
                if t: rows.append((f"{name}_loci_{loci}", rep, meth, rf(tf, t)[0]))
                else: missing.append((s, cat, rep, meth))
with open(f"{out}/per_rep.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["category", "rep", "method", "RF"]); w.writerows(rows)
print("missing:", missing or "none")
d = {(c, r, m): v for c, r, m, v in rows}
for name in ("SimDNA1", "SimDNA2"):
    keys = sorted({(c, r) for c, r, m, v in rows if c.startswith(name)})
    mean = lambda m: sum(d[k + (m,)] for k in keys) / len(keys)
    print(f"== {name}: {len(keys)} alignments; mean RF hPar {mean('hPartition'):.2f}  gPar {mean('gPartition'):.2f}  Psi {mean('PsiPartition'):.2f}")
    for m in ("gPartition", "PsiPartition"):
        pr = [(d[k + ("hPartition",)], d[k + (m,)]) for k in keys]
        b = sum(a < o for a, o in pr); wo = sum(a > o for a, o in pr); t = len(pr) - b - wo
        p = wilcoxon([a - o for a, o in pr if a != o]).pvalue
        print(f"  hPar vs {m:<13} better {b:>3}  worse {wo:>3}  tied {t:>3}   p = {p:.2g}")
