#!/usr/bin/env python3
"""Write the manuscript's result tables (main 4-8, 10; supplementary S1-S4) from the rerun, in the
formats of the existing .tex files.  Usage: make_paper_tables.py OUT_DIR

Sources
  scores  : evaluation report out/<cat>/<meth>-score[-safe|-test]/<ds>/aln.iqtree (stock IQ-TREE 2.4.0);
            -m TEST cells are listed on stderr.  PsiPartition: its own result, the row of <ds>.csv with
            the lowest BIC (columns: k, BIC, AICc, lnL, #params, weights...), AICc from that row.
  times   : compare.py (hPartition: IQ-TREE's "Split partitions took" / "hPartition before merging
            took"; others: wall clock of the run).
  #parts  : charsets in aln.hPar.partitions (hPartition) and aln.partitions (hPartition-PF).
  S2      : "Candidate models kept" in out/dna/hPar-mem/<ds>/cmd.log; gPartition: lines of its .sitelh
            (one per subset after its model merge)."""
import csv, os, re, subprocess, sys
R = os.path.dirname(os.path.abspath(__file__)); OUT = sys.argv[1]
sys.argv = ["x"]; sys.path.insert(0, R)
import make_jobs as mj

DNA = sorted(mj.DNA)
PROT = ["Ballesteros5", "Ballesteros10", "Ballesteros20", "Irissari5", "Irissari10", "Irissari20",
        "Jarvis5", "Jarvis10", "Jarvis20", "Ran5", "Ran10", "Ran20", "Ran"]
RNA = ["barkbeetles", "midges", "hummingbirds", "saxifragales"]
PNAME = lambda d: d.replace("Irissari", "Irisarri")   # spelling used in the paper
notes = []

def crit(path, which):
    try: t = open(path, errors="ignore").read()
    except OSError: return None
    key = {"BIC": r"Bayesian information criterion \(BIC\) score:\s*([\d.]+)",
           "AICc": r"Corrected Akaike information criterion \(AICc\) score:\s*([\d.]+)"}[which]
    m = re.search(key, t); return float(m[1]) if m else None

def score(cat, meth, ds, which):
    if meth == "Psi":
        p = f"{R}/out/{cat}/Psi/{ds}/{ds}.csv"
        if not os.path.exists(p): return None
        rows = []
        for r in csv.reader(open(p)):
            try: rows.append((float(r[1]), float(r[2])))
            except (ValueError, IndexError): pass
        if not rows: return None
        best = min(rows); return best[0] if which == "BIC" else best[1]
    for suf in ("-score", "-score-safe", "-score-test"):
        v = crit(f"{R}/out/{cat}/{meth}{suf}/{ds}/aln.iqtree", which)
        if v is not None:
            if suf != "-score" and which == "BIC": notes.append(f"{cat} {meth} {ds}: {suf[7:]}")
            return v
    return None

times = {}
for l in subprocess.run(["python3", f"{R}/compare.py"], capture_output=True, text=True).stdout.splitlines():
    p = l.split()
    if len(p) >= 4 and p[0] in ("dna", "prot", "rna"): times[(p[0], p[1], p[2])] = p[3]
def secs(s):
    m = re.fullmatch(r"(?:(\d+)h)?(?:(\d+)m)?(?:(\d+)s)?", s); h, mi, x = (int(g or 0) for g in m.groups())
    return h * 3600 + mi * 60 + x
def t(cat, m, ds):
    v = times.get((cat, m, ds)); return secs(v) if v else None
def fmt(s, minutes=False):
    if minutes:
        s = int(round(s / 60)); h, mi = divmod(s, 60)
        return f"{h}h{mi}m" if h else f"{mi}m"
    h, r = divmod(int(s), 3600); mi, x = divmod(r, 60)
    return f"{h}h{mi}m{x}s" if h else f"{mi}m{x}s" if mi else f"{x}s"

def nparts(path):
    try: return len(re.findall(r"^\s*charset", open(path).read(), re.M))
    except OSError: return None

def bold_min(vals, fmtv):
    ok = [v for v in vals if v is not None]; lo = min(ok) if ok else None
    return [("NA" if v is None else (rf"\textbf{{{fmtv(v)}}}" if v == lo else fmtv(v))) for v in vals]
f4 = lambda v: f"{v:.4f}"; f1c = lambda v: f"{v:,.1f}"

# These tables close with \hline and have no trailing newline in the manuscript; keep that, so
# latexdiff marks only the numbers (a changed closing rule breaks the marked-up tabular).
HLINE_CLOSE = {"table06-result-dna-runtime.tex", "table08-result-dna-hpar-hparpf.tex",
               "table-s1-result-dna-aicc.tex"}
NO_FINAL_NL = {"table04-result-dna-bic.tex", "table05-result-prot-bic.tex",
               "table06-result-dna-runtime.tex", "table07-result-prot-runtime.tex",
               "table08-result-dna-hpar-hparpf.tex", "table-s1-result-dna-aicc.tex",
               "table-s2-num-candidate-models.tex", "table-s4-result-prot-aicc.tex"}

def write(name, lines):
    if name in HLINE_CLOSE:
        lines = ["\\hline" if l == "\\bottomrule" else l for l in lines]
    open(f"{OUT}/{name}", "w").write("\n".join(lines) + ("" if name in NO_FINAL_NL else "\n"))

# ---- Table 4 / S1: DNA BIC / AICc
for name, which, head in (("table04-result-dna-bic.tex", "BIC", ["\\begin{table}[H]", "% \\caption{Comparison of BIC scores across empirical DNA alignments.}", "% \\label{tab:empirical-dna-bic}"]),
                          ("table-s1-result-dna-aicc.tex", "AICc", ["\\begin{table}[htbp]", "\\caption{Comparison of AICc scores across empirical DNA alignments.}", "\\label{tab:empirical-dna-aicc}"])):
    L = head + ["\\begin{tabular}{@{}lrrr@{}}", "\\toprule",
                "\\textbf{Name} & \\textbf{hPartition} & \\textbf{gPartition} & \\textbf{PsiPartition} \\\\", "\\midrule"]
    for ds in DNA:
        c = bold_min([score("dna", m, ds, which) for m in ("hPar", "gPar", "Psi")], f4)
        L.append(f"{ds} & " + " & ".join(c) + " \\\\")
    L += ["\\bottomrule", "\\end{tabular}", "\\end{table}"]; write(name, L)

# ---- Table 6: DNA runtime with slow-down factor relative to hPartition
L = ["\\begin{table}[H]", "% \\caption{Comparison of running time across different empirical DNA datasets}",
     "% \\label{tab:partitioning-dna-runtime}", "\\begin{tabular}{@{}lrrr@{}}", "\\toprule",
     "\\textbf{Name} & \\textbf{hPartition} & \\textbf{gPartition} & \\textbf{PsiPartition} \\\\", "\\midrule"]
for ds in DNA:
    h, g, p = t("dna", "hPar", ds), t("dna", "gPar", ds), t("dna", "Psi", ds)
    cells = [h, g, p]; lo = min(x for x in cells if x)
    out = []
    for i, x in enumerate(cells):
        if x is None: out.append("NA"); continue
        s = fmt(x, minutes=(i == 2 and x >= 3600))
        s = rf"\textbf{{{s}}}" if x == lo else s
        if i: s += f" ({x / h:.1f}×)" if x / h < 100 else f" ({x / h:.0f}×)"
        out.append(s)
    L.append(f"{ds} & " + " & ".join(out) + " \\\\")
L += ["\\bottomrule", "\\end{tabular}", "\\end{table}"]; write("table06-result-dna-runtime.tex", L)

# ---- Table 8: hPartition vs hPartition-PF
L = ["\\begin{sidewaystable}[p]", "% \\caption{Comparison of hPartition and hPartition-PF on empirical DNA datasets.}",
     "% \\label{tab:empirical-dna-nopf-pf}", "\\begin{tabular*}{\\textheight}{@{\\extracolsep\\fill}lrrrrrr}", "\\toprule",
     "& \\multicolumn{3}{@{}c@{}}{\\textbf{hPartition}} & \\multicolumn{3}{@{}c@{}}{\\textbf{hPartition-PF}} \\\\",
     "\\cmidrule{2-4} \\cmidrule{5-7}", "Dataset & BIC & Time & \\#Partitions & BIC & Time & \\#Partitions \\\\", "\\midrule"]
for ds in DNA:
    o = f"{R}/out/dna/hPar-PF/{ds}"
    bh, bp = score("dna", "hPar", ds, "BIC"), score("dna", "hPar-PF", ds, "BIC")
    th, tp = t("dna", "hPar", ds), t("dna", "hPar-PF", ds)
    nh = nparts(f"{o}/aln.hPar.partitions") or nparts(f"{o}/aln.partitions"); np_ = nparts(f"{o}/aln.partitions")
    a, b = bold_min([bh, bp], f4)
    L.append(f"{ds} & {a} & {fmt(th)} & {nh} & {b} & {fmt(tp)} ({tp / th:.1f}x) & {np_} \\\\")
L += ["\\bottomrule", "\\end{tabular*}", "\\end{sidewaystable}"]; write("table08-result-dna-hpar-hparpf.tex", L)

# ---- Table 5 / S4: protein BIC / AICc
for name, which, head in (("table05-result-prot-bic.tex", "BIC", ["\\begin{table}[H]", "\\centering", "% \\caption{Comparison of BIC scores across empirical protein alignments.}", "% \\label{tab:empirical-prot-bic}"]),
                          ("table-s4-result-prot-aicc.tex", "AICc", None)):
    if head is None:
        head = open(f"{R}/../hPartition-manuscript/table-s4-result-prot-aicc.tex").read().split("\\begin{tabular}")[0].rstrip("\n").split("\n")
    L = head + ["\\begin{tabular}{@{}lrrr@{}}", "\\toprule",
                "\\textbf{Dataset} & \\textbf{hPartition} & \\textbf{PsiPartition} & \\textbf{mPartition} \\\\", "\\midrule"]
    for ds in PROT:
        c = bold_min([score("prot", m, ds, which) for m in ("hPar", "Psi", "mPar")], f4)
        L.append(f"{PNAME(ds)} & " + " & ".join(c) + " \\\\")
    L += ["\\bottomrule", "\\end{tabular}", "\\end{table}"]; write(name, L)

# ---- Table 7: protein runtime (minutes)
L = ["\\begin{table}[H]", "\\centering", "% \\caption{Comparison of running time across empirical protein alignments.}",
     "% \\label{tab:partitioning-protein-runtime}", "\\begin{tabular}{@{}lrrr@{}}", "\\toprule",
     "\\textbf{Dataset} & \\textbf{hPartition} & \\textbf{PsiPartition} & \\textbf{mPartition} \\\\", "\\midrule"]
for ds in PROT:
    h = t("prot", "hPar", ds); cells = [h, t("prot", "Psi", ds), t("prot", "mPar", ds)]; lo = min(x for x in cells if x)
    out = []
    for i, x in enumerate(cells):
        if x is None: out.append("NA"); continue
        s = fmt(x, minutes=True); s = rf"\textbf{{{s}}}" if x == lo else s
        if i: s += f" ({x / h:.1f}×)"
        out.append(s)
    L.append(f"{PNAME(ds)} & " + " & ".join(out) + " \\\\")
L += ["\\bottomrule", "\\end{tabular}", "\\end{table}"]; write("table07-result-prot-runtime.tex", L)

# ---- Table 10 / S3: RNA BIC / AICc
for name, which in (("table10-rna-bic.tex", "BIC"), ("table-s3-rna-aicc.tex", "AICc")):
    L = ["\\begin{table}[H]", "\\begin{tabular*}{\\textwidth}{@{\\extracolsep\\fill}lrrr@{}}", "\\toprule",
         "\\textbf{Name} & \\textbf{hPartition} & \\textbf{gPartition} & \\textbf{PsiPartition} \\\\", "\\midrule"]
    for ds in RNA:
        c = bold_min([score("rna", m, ds, which) for m in ("hPar", "gPar", "Psi")], f1c)
        L.append(f"{ds} & " + " & ".join(c) + " \\\\")
    L += ["\\bottomrule", "\\end{tabular*}", "\\end{table}"]; write(name, L)

# ---- S2: candidate model counts
head = open(f"{R}/../hPartition-manuscript/table-s2-num-candidate-models.tex").read().split("\\midrule")[0]
L = [head.rstrip("\n"), "\\midrule"]
for ds in DNA:
    k = re.search(r"Candidate models kept: (\d+)", open(f"{R}/out/dna/hPar-mem/{ds}/cmd.log").read())[1]
    with open(f"{R}/out/dna/gPar/{ds}/result/{ds}.phy.sitelh") as f: g = sum(1 for _ in f)
    L.append(f"{ds} & {k} & {g} \\\\")
L += ["\\bottomrule", "\\end{tabular}", "\\end{table}"]; write("table-s2-num-candidate-models.tex", L)

print("evaluations not from the default command:", *sorted(set(notes)), sep="\n  ", file=sys.stderr)
