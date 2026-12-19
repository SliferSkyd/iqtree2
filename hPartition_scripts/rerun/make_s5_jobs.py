#!/usr/bin/env python3
"""Supplementary Table S5: hPartition with -mset omitted (ModelFinder over IQ-TREE's full default
set, the set gPartition searches with -m MFP) on the 15 empirical DNA alignments other than
Aculeata and Spermatophyta. Plain -hPartition (no merge), seed 0, one core, on the primary host like
every algorithm run; the scheme is scored with the same stock IQ-TREE 2.4.0 evaluation on
the second host. gPartition's side of the table is the main rerun's gPar run (same machine).
Added 2026-12-14 at the user's request."""
import json, os, sys
R = os.environ.get("RERUN_ROOT", os.getcwd())
sys.argv = ["x"]; sys.path.insert(0, R)
import make_jobs as mj
mj.HPAR = f"{R}/bin/hpartition-ac660b08"
mj.jobs = []
DS = [d for d in mj.DNA if d not in ("Aculeata", "Spermatophyta")]
for ds in DS:
    aln = f"{mj.DATA}/DNA/empirical/{ds}.phy"
    o = f"{R}/out/dna/hPar-fullmset/{ds}"
    est = 4 * max(mj.secs(mj.DNA_HPAR[ds]), 60)
    mj.add(f"dna.hParFull.{ds}", est, f"""
"{mj.HPAR}" -seed 0 -s "{aln}" -pre "{o}/aln" -redo -hPartition > "{o}/cmd.log" 2>&1
""", o)
    mj.evaluation(f"dna.hParFull.{ds}.eval", aln, f'"{o}/aln.partitions"',
                  f"{R}/out/dna/hPar-fullmset-score/{ds}", est, [{"job": f"dna.hParFull.{ds}"}])
cur = json.load(open(f"{R}/jobs.json")); ids = {j["id"] for j in cur}
new = [j for j in mj.jobs if j["id"] not in ids]
for j in new: j["urgent"] = True
json.dump(cur + new, open(f"{R}/jobs.json.tmp", "w"), indent=1); os.replace(f"{R}/jobs.json.tmp", f"{R}/jobs.json")
print("added", len(new), "jobs:", ", ".join(DS))
