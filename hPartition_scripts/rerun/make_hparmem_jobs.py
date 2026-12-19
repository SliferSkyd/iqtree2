#!/usr/bin/env python3
"""Plain -hPartition (with -mset, no merge) on the 17 empirical DNA alignments, to measure hPartition's
own peak memory (/usr/bin/time -v, Maximum resident set size) and to log the candidate model count
for Supplementary Table S2 (binary a97ed724 = ac660b08 + two log lines). The scheme must equal the
hPar-PF run's aln.hPar.partitions, so no evaluation is queued. Added 2026-12-14 at the user's request."""
import json, os, sys
R = os.environ.get("RERUN_ROOT", os.getcwd())
sys.argv = ["x"]; sys.path.insert(0, R)
import make_jobs as mj
mj.HPAR = f"{R}/bin/hpartition-a97ed724"
mj.jobs = []
for ds in mj.DNA:
    aln = f"{mj.DATA}/DNA/empirical/{ds}.phy"
    o = f"{R}/out/dna/hPar-mem/{ds}"
    est = 2 * max(mj.secs(mj.DNA_HPAR[ds]), 60)
    mj.add(f"dna.hParMem.{ds}", est, f"""
/usr/bin/time -v -o "{o}/time.txt" "{mj.HPAR}" -seed 0 -s "{aln}" -pre "{o}/aln" -mset {mj.MSET} -redo -hPartition > "{o}/cmd.log" 2>&1
""", o)
cur = json.load(open(f"{R}/jobs.json")); ids = {j["id"] for j in cur}
new = [j for j in mj.jobs if j["id"] not in ids]
for j in new:
    j["urgent"] = True
    if j["id"].endswith(("Spermatophyta", "Aculeata")): j["mem_limit_gb"] = 96
json.dump(cur + new, open(f"{R}/jobs.json.tmp", "w"), indent=1); os.replace(f"{R}/jobs.json.tmp", f"{R}/jobs.json")
print("added", len(new))
