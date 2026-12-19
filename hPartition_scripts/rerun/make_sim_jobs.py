#!/usr/bin/env python3
"""Add the simulation study (SimDNA1, SimDNA2: 2 x 100 alignments) to jobs.json.

hPartition was rerun first (2026-12-12); on 2026-12-13 the user asked to rerun PsiPartition and
then gPartition as well, on the second host: Psi jobs come first ("defer" 1), gPartition after
("defer" 2). Running this again adds only the jobs not yet in jobs.json.

Commands as in iqtree2/hPartition_scripts/simulated/: hPartition (-hPartition, plain mode, the
DNA -mset) and gPartition, each scheme evaluated with stock IQ-TREE 2.4.0
(-seed 0 -s <aln> -p <scheme> -redo), whose tree is compared with the true tree; PsiPartition
(30 iterations, at most 30 partitions), whose tree is that of its best-BIC iteration
(shim/psi-sim/iqtree keeps every iteration). The study reports no run times, so all of it runs
on the second host ("only_host"), after that machine's evaluations for the main tables ("defer").
"""
import json, os, stat
R = os.environ.get("RERUN_ROOT", os.getcwd()); D = os.path.join(os.environ.get("DATA", "../hPartition-datasets"), "DNA")
T = os.environ.get("TOOLS", "../tools")
HPAR = f"{R}/bin/hpartition-ac660b08"; IQ = f"{R}/bin/iqtree2-2.4.0"
PY3 = f"{T}/envs/py3/bin"; PSIPY = f"{T}/envs/psi/bin/python"
HOST = os.environ.get("SECOND_HOST", "host-b")
RERUN_ALL = True    # False: hPartition only
SETS = {"sim1": f"{D}/simulated-1", "sim2": f"{D}/simulated-2"}

jobs = json.load(open(f"{R}/jobs.json")); ids = {j["id"] for j in jobs}; new = []

def add(jid, est, body, out, deps=(), wandb=False, defer=1):
    if jid in ids: return
    jd = f"{R}/jobs/{jid}"; os.makedirs(jd, exist_ok=True); sc = f"{jd}/run.sh"
    open(sc, "w").write(f"""#!/bin/bash
set -uo pipefail
export OMP_NUM_THREADS=1
mkdir -p "{out}" && cd "{out}"
{body.strip()}
""")
    os.chmod(sc, os.stat(sc).st_mode | stat.S_IXUSR)
    new.append({"id": jid, "est": est, "script": sc, "out": out, "deps": list(deps),
                "wandb": wandb, "only_host": HOST, "defer": defer})

for s, root in SETS.items():
    for cat in sorted(os.listdir(root)):
        for f in sorted(os.listdir(f"{root}/{cat}")):
            if not f.endswith(".phy"): continue
            rep = f[:-4]; aln = f"{root}/{cat}/{f}"; fa = f"{root}/{cat}/{rep}.fasta"
            o = f"{R}/out/sim/{s}/{cat}/{rep}"; key = f"{s}.{cat}.{rep}"
            nsite = int(open(aln).readline().split()[1])
            add(f"{key}.hPar", 120, f'"{HPAR}" -seed 0 -s "{aln}" -pre "{o}/hPar/aln" -hPartition -redo -mset JC69,F81,HKY,GTR > "{o}/hPar/cmd.log" 2>&1',
                f"{o}/hPar")
            add(f"{key}.hPar.eval", 300, f'"{IQ}" -seed 0 -s "{aln}" -p "{o}/hPar/aln.partitions" -pre "{o}/hPar-score/aln" -redo > "{o}/hPar-score/cmd.log" 2>&1',
                f"{o}/hPar-score", [{"job": f"{key}.hPar"}])
            if not RERUN_ALL: continue
            add(f"{key}.gPar", 300, f"""rm -rf work && mkdir work && cp -r {T}/gPartition/* work/
echo 'iqtree_path = "{R}/shim/iqbin/"' > work/config.py
cd work
PATH={PY3}:$PATH python gPartition.py -f "{aln}" -o "{o}/gPar/result" > "{o}/gPar/cmd.log" 2>&1""", f"{o}/gPar", defer=2)
            add(f"{key}.gPar.eval", 300, f'"{IQ}" -seed 0 -s "{aln}" -p "{o}/gPar/result/{rep}.phy.FINAL.nex" -pre "{o}/gPar-score/aln" -redo > "{o}/gPar-score/cmd.log" 2>&1',
                f"{o}/gPar-score", [{"job": f"{key}.gPar"}], defer=2)
            add(f"{key}.Psi", int(7200 * (nsite / 5000) ** 2), f"""rm -rf ThirdParty wandb iters aln.*
mkdir -p ThirdParty/iqtree-1.6.12-Linux/bin
ln -s "{R}/shim/psi-sim/iqtree" ThirdParty/iqtree-1.6.12-Linux/bin/iqtree
cp "{fa}" aln.fasta
"{PSIPY}" {T}/PsiPartition/PsiPartition_wandb.py --msa aln.fasta --format fasta --alphabet dna --max_partitions 30 --n_iter 30 > cmd.log 2>&1""",
                f"{o}/Psi", wandb=True, defer=1)

json.dump(jobs + new, open(f"{R}/jobs.json.tmp", "w"), indent=1); os.replace(f"{R}/jobs.json.tmp", f"{R}/jobs.json")
print("added", len(new), "jobs")
