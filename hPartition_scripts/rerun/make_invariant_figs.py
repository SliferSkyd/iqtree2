#!/usr/bin/env python3
"""Figures 5 and 6 (invariant / variant sites per subset of hPartition's DNA schemes) and the
statistics quoted beside them, from the rerun.

Per-subset counts come from the evaluation report of each scheme
(out/dna/hPar-score/<ds>/aln.iqtree, table "ID Type Seq Site Unique Infor Invar Const Name"):
Invar is IQ-TREE's own count of invariant sites, so ambiguity codes are treated as IQ-TREE treats
them (the condition invariant_subsets.py insists on); variant = Site - Invar.
Usage: make_invariant_figs.py OUT_DIR"""
import os, re, statistics as st, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
R = os.path.dirname(os.path.abspath(__file__)); OUT = sys.argv[1]
FIGS = {"Fig5": ["Arctiina", "Calisto", "Choreutidae", "Coenonymphina"],
        "Fig6": ["Geometridae", "Morpho", "Noctuidae", "Pieridae"]}

def subsets(ds):
    t = open(f"{R}/out/dna/hPar-score/{ds}/aln.iqtree").read()
    rows = re.findall(r"^\s*\d+\s+DNA\s+\d+\s+(\d+)\s+\d+\s+\d+\s+(\d+)\s+\d+\s+(\S+)\s*$", t, re.M)
    return [(name, int(s), int(s) - int(i), int(i)) for s, i, name in rows]   # name, total, variant, invariant

print(f'{"dataset":<15}{"k":>4}{"pure":>6}{"% aln":>8}{"inv frac min":>14}{"max":>8}{"median":>8}'
      f'{"largest share of invariants":>29}{"  largest pure subset"}')
for fig, dss in FIGS.items():
    fg, axes = plt.subplots(2, 2, figsize=(14.7, 7.8))
    for ax, ds, lab in zip(axes.flat, dss, "ABCD"):
        rows = subsets(ds)
        m = sum(r[1] for r in rows); inv = sum(r[3] for r in rows)
        pure = [r for r in rows if r[2] == 0]
        frac = [r[3] / r[1] for r in rows]
        big = max(pure, key=lambda r: r[1]) if pure else None
        print(f"{ds:<15}{len(rows):>4}{len(pure):>6}{sum(r[1] for r in pure) / m:>7.1%}{min(frac):>14.1%}"
              f"{max(frac):>8.1%}{st.median(frac):>8.1%}{max(r[3] for r in rows) / inv:>29.1%}  "
              + (f"{big[0]} {big[1]} sites ({big[1] / m:.1%}); sizes {[r[1] for r in pure]} = "
                 f"{[f'{r[1] / m:.1%}' for r in pure]}" if big else "-"))
        x = range(len(rows))
        ax.bar(x, [r[3] for r in rows], color="#0072CE", edgecolor="black", linewidth=0.6, label="Invariant")
        ax.bar(x, [r[2] for r in rows], bottom=[r[3] for r in rows], color="#FF7F0E", edgecolor="black",
               linewidth=0.6, label="Variant")
        ax.set_xticks(list(x)); ax.set_xticklabels([r[0] for r in rows], rotation=90, fontsize=9)
        ax.set_xlim(-0.6, len(rows) - 0.4)
        ax.set_title(f"Dataset: {ds}", fontsize=15, fontweight="bold")
        ax.text(-0.05, 1.04, lab, transform=ax.transAxes, fontsize=18, fontweight="bold")
        ax.yaxis.grid(True, linestyle="--", alpha=0.7); ax.set_axisbelow(True)
        for s in ("top", "right"): ax.spines[s].set_visible(False)
        ax.tick_params(axis="y", labelsize=12)
        if lab in "AC": ax.set_ylabel("Number of Sites", fontsize=15)
        if lab in "CD": ax.set_xlabel("Partition Name", fontsize=15)
        if lab == "A":
            h, l = ax.get_legend_handles_labels()
            ax.legend(h[::-1], l[::-1], title="Site Type", fontsize=12, title_fontsize=14)
    ymax = max(a.get_ylim()[1] for a in axes.flat)
    for a in axes.flat: a.set_ylim(0, ymax)
    fg.tight_layout()
    fg.savefig(f"{OUT}/{fig}.pdf"); fg.savefig(f"{OUT}/{fig}.png", dpi=150)
