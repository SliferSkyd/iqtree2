#!/usr/bin/env python3
"""BIC and run time of every finished result next to the manuscript's values (tables 4-8).
BIC: stock IQ-TREE 2.4.0 evaluation (out/<cat>/<method>-score*/<ds>/aln.iqtree); PsiPartition
reports its own best BIC (minimum of column 2 of <ds>.csv). Run times as in compare.py; gPar
times come from gPar-retime when the first run was on the slower second machine (marked *);
the BIC is still that of the first run's scheme."""
import os, re, subprocess
R = os.environ.get("RERUN_ROOT", os.getcwd()); M = os.environ.get("MANUSCRIPT", "../hPartition-manuscript")

def num(x):
    x = re.sub(r"\\textbf\{([^}]*)\}", r"\1", x).strip().strip("\\").strip()
    try: return float(x)
    except ValueError: return None

def table(path, ncol):
    out = {}
    for l in open(path):
        if "&" not in l or "Name" in l: continue
        c = [x.strip() for x in l.split("\\\\")[0].split("&")]
        if len(c) >= ncol:
            # the manuscript spells Irisarri, the dataset files Irissari
            out[re.sub(r"\\textbf\{([^}]*)\}", r"\1", c[0]).strip().replace("Irisarri", "Irissari")] = c[1:]
    return out

def bic(d):
    try: t = open(f"{d}/aln.iqtree", errors="ignore").read()
    except OSError: return None
    m = re.search(r"Bayesian information criterion \(BIC\) score: ([\d.]+)", t)
    return float(m[1]) if m else None

def psi_bic(cat, ds):
    p = f"{R}/out/{cat}/Psi/{ds}/{ds}.csv"
    if not os.path.exists(f"{R}/out/{cat}/Psi/{ds}/.end") or not os.path.exists(p): return None
    v = [float(l.split(",")[1]) for l in open(p) if l.strip()]
    return min(v) if v else None

def score(cat, meth, ds):
    sufs = ("-score", "-score-safe", "-score-test")   # -score-test: -m TEST retry of a failed evaluation
    for suf in sufs:
        b = bic(f"{R}/out/{cat}/{meth}{suf}/{ds}")
        if b: return b, suf[7:]
    return None, ""

times = {}
for l in subprocess.run(["python3", f"{R}/compare.py"], capture_output=True, text=True).stdout.splitlines():
    p = l.split()
    if len(p) >= 4 and p[0] in ("dna", "prot", "rna"): times[(p[0], p[1], p[2])] = (p[3], p[4] if len(p) > 4 else "")

def f(x): return f"{x:.2f}" if x else "-"
def runtime(path):
    try: t = open(path, errors="ignore").read()
    except OSError: return None
    m = re.search(r"RUNTIME:.*?Start:\s*([\d.]+).*Finish:?\s*([\d.]+)", t)
    return float(m[2]) - float(m[1]) if m else None

def t(cat, m, ds):
    if m == "gPar":
        r = runtime(f"{R}/out/dna/gPar-retime/{ds}/cmd.log")
        if r is not None:
            r = int(round(r)); h, mi, x = r // 3600, r % 3600 // 60, r % 60
            return (f"{h}h{mi:02d}m{x:02d}s" if h else f"{mi}m{x:02d}s" if mi else f"{x}s") + "*"
    v = times.get((cat, m, ds)); return v[0] if v else "-"

print("DNA  (paper BIC hPar | gPar | Psi)  ->  rerun BIC, run time")
pb = table(f"{M}/table04-result-dna-bic.tex", 4)
pf = table(f"{M}/table08-result-dna-hpar-hparpf.tex", 4)
for ds in sorted(pb):
    h, _ = score("dna", "hPar", ds); hp, _ = score("dna", "hPar-PF", ds); g, gs = score("dna", "gPar", ds); s = psi_bic("dna", ds)
    if not any((h, hp, g, s)): continue
    best = min(x for x in (h, g, s) if x)
    print(f"{ds:<15} hPar {f(h):>12} [{num(pb[ds][0]) or '-'}] {t('dna','hPar',ds):>9} | hPar-PF {f(hp):>12} [{num(pf[ds][3]) if ds in pf else '-'}] {t('dna','hPar-PF',ds):>9} | "
          f"gPar {f(g):>12}{('('+gs+')') if gs else ''} [{num(pb[ds][1]) or '-'}] {t('dna','gPar',ds):>9} | Psi {f(s):>12} [{num(pb[ds][2]) or '-'}] | best {'hPar' if best==h else 'gPar' if best==g else 'Psi'}")
print("\nProtein (paper BIC hPar | Psi | mPar)")
pb = table(f"{M}/table05-result-prot-bic.tex", 4)
for ds in sorted(pb):
    h, _ = score("prot", "hPar", ds); mm, _ = score("prot", "mPar", ds); s = psi_bic("prot", ds)
    if not any((h, mm, s)): continue
    best = min(x for x in (h, mm, s) if x)
    print(f"{ds:<14} hPar {f(h):>11} [{num(pb[ds][0]) or '-'}] {t('prot','hPar',ds):>9} | Psi {f(s):>11} [{num(pb[ds][1]) or '-'}] | "
          f"mPar {f(mm):>11} [{num(pb[ds][2]) or '-'}] {t('prot','mPar',ds):>9} | best {'hPar' if best==h else 'mPar' if best==mm else 'Psi'}")
