#!/usr/bin/env python3
"""RF distance of the rerun hPartition trees on SimDNA1/2 to the true trees, next to the earlier
gPartition and PsiPartition results (hPartition-datasets/Raw_results/SimDNA*.csv).
RF is unrooted (as ete3 robinson_foulds(unrooted_trees=True) in summarize.py): splits of the
taxon set, max RF = 2(n-3)."""
import csv, glob, os, re, sys, statistics
from Bio import Phylo
R = os.environ.get("RERUN_ROOT", os.getcwd()); D = os.environ.get("DATA", "../hPartition-datasets")

def splits(path):
    t = Phylo.read(path, "newick"); taxa = frozenset(c.name for c in t.get_terminals())
    out = set()
    for c in t.get_nonterminals():
        s = frozenset(x.name for x in c.get_terminals())
        if 1 < len(s) < len(taxa) - 1:
            out.add(min(s, taxa - s, key=lambda z: sorted(z)))
    return out, len(taxa)

def rf(a, b):
    sa, n = splits(a); sb, _ = splits(b)
    return len(sa ^ sb), 2 * (n - 3)

def bic(path):
    try: m = re.search(r"\(BIC\) score: ([\d.]+)", open(path, errors="ignore").read())
    except OSError: return None
    return float(m[1]) if m else None

old = {}
for s, f in (("sim1", "SimDNA1.csv"), ("sim2", "SimDNA2.csv")):
    for r in csv.DictReader(open(f"{D}/Raw_results/{f}")):
        old[(s, int(r["loci"]), int(r["replicate"]), r["method"])] = (int(r["RF"]), float(r["BIC"]) if r["BIC"] else None)

rows = []
for s, sub in (("sim1", "simulated-1"), ("sim2", "simulated-2")):
    for cat in sorted(os.listdir(f"{D}/DNA/{sub}")):
        loci = int(re.search(r"(\d+)$", cat)[1])
        for tf in sorted(glob.glob(f"{D}/DNA/{sub}/{cat}/*.tree")):
            rep = int(os.path.basename(tf)[:-5]); o = f"{R}/out/sim/{s}/{cat}/{rep}"
            for sc in ("hPar-score", "hPar-score-test"):
                t = f"{o}/{sc}/aln.treefile"
                # IQ-TREE rewrites aln.treefile during the search; only a finished run (its
                # report aln.iqtree written at the end) has the final tree
                if os.path.exists(t) and bic(f"{o}/{sc}/aln.iqtree"):
                    d, mx = rf(tf, t); rows.append((s, loci, rep, d, bic(f"{o}/{sc}/aln.iqtree"), sc.endswith("test"))); break

if "--csv" in sys.argv:
    w = csv.writer(sys.stdout); w.writerow(["set", "loci", "replicate", "method", "RF", "BIC", "m_TEST"])
    for s, l, r, d, b, t in rows: w.writerow([s, l, r, "hPartition(rerun)", d, b, int(t)])
    sys.exit()
for s in ("sim1", "sim2"):
    sel = [x for x in rows if x[0] == s]
    if not sel: continue
    print(f"== {s}: {len(sel)}/100 alignments done")
    print(f"{'loci':>5} {'n':>3} {'hPar new':>9} {'hPar old':>9} {'gPar':>7} {'Psi':>7}   new vs gPar  new vs Psi (better/worse/tie)")
    for l in sorted({x[1] for x in sel}):
        g = [x for x in sel if x[1] == l]
        def m(meth): 
            v = [old[(s, l, x[2], meth)][0] for x in g if (s, l, x[2], meth) in old]; return statistics.mean(v) if v else float("nan")
        def cmp(meth):
            b = w_ = t = 0
            for x in g:
                k = (s, l, x[2], meth)
                if k in old: b += x[3] < old[k][0]; w_ += x[3] > old[k][0]; t += x[3] == old[k][0]
            return f"{b}/{w_}/{t}"
        print(f"{l:>5} {len(g):>3} {statistics.mean(x[3] for x in g):>9.2f} {m('hPartition'):>9.2f} {m('gPartition'):>7.2f} {m('PsiPartition'):>7.2f}   {cmp('gPartition'):>11}  {cmp('PsiPartition'):>10}")
