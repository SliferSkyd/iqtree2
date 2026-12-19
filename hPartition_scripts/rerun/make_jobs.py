#!/usr/bin/env python3
"""Generate the job scripts and jobs.json for the rerun of the main-table experiments.

Every job is one bash script run on one pinned physical core. The partitioning commands are
those of hPartition_scripts/ (seed 0, the same -mset), and every scheme is evaluated with the
stock IQ-TREE 2.4.0 release using the command given in the paper:
    iqtree2 -seed 0 -s <alignment> -p <scheme> -pre <output> -redo
Cells that were NA in the paper are not rerun.

hPartition on DNA is not run on its own: the -hPartition-pf run writes the scheme it has before
the merge to aln.hPar.partitions, which is exactly the -hPartition output, together with its
time ("hPartition before merging took ..."). Its evaluation starts as soon as that file exists.
"""
import json
import os
import re
import stat

ROOT = os.environ.get("RERUN_ROOT", os.getcwd())
DATA = os.environ.get("DATA", "../hPartition-datasets")
TOOLS = os.environ.get("TOOLS", "../tools")
HPAR = f"{ROOT}/bin/hpartition-2f7faa73"
IQ = f"{ROOT}/bin/iqtree2-2.4.0"
PY3 = f"{TOOLS}/envs/py3/bin"
PSIPY = f"{TOOLS}/envs/psi/bin/python"
MSET = "JC69,F81,HKY,GTR"


def secs(t):
    """'43h6m14s', '2h51m', '53m', '17s' -> seconds."""
    total = 0
    for v, u in re.findall(r"(\d+)([hms])", t):
        total += int(v) * {"h": 3600, "m": 60, "s": 1}[u]
    return total


# Previous run times, used only to start the longest jobs first.
DNA = {  # dataset: (hPar-PF, gPar, Psi or None for NA)
    "Actinopterygii": ("2h44m2s", "18m37s", None),
    "Aculeata": ("43h6m14s", "9h25m7s", None),
    "Arctiina": ("6m38s", "3m47s", "2h51m"),
    "Calisto": ("4m59s", "1m56s", "2h19m"),
    "Choreutidae": ("57s", "47s", "1h10m"),
    "Coenonymphina": ("1m28s", "1m14s", "1h28m"),
    "Geometridae": ("9m47s", "12m57s", "9h56m"),
    "Morpho": ("1m23s", "28s", "53m"),
    "Neoaves": ("7h34m4s", "2h10m27s", None),
    "Noctuidae": ("4m18s", "2m29s", "2h40m"),
    "Osteichthyes": ("18m21s", "10m44s", "8h"),
    "Phasianidae": ("45m15s", "30m7s", None),
    "Pieridae": ("4m44s", "6m14s", "3h29m"),
    "Rodent": ("2h23m11s", "1h54m1s", None),
    "Spermatophyta": ("39h47m39s", "14h23m15s", None),
    "Vertebrata": ("36m58s", "21m8s", "22h37m"),
    "Xenopsminutus": ("2m25s", "13m7s", None),
}
DNA_HPAR = {  # hPar time, used as the size estimate for evaluations
    "Actinopterygii": "11m48s", "Aculeata": "7h48m58s", "Arctiina": "1m3s", "Calisto": "1m4s",
    "Choreutidae": "17s", "Coenonymphina": "30s", "Geometridae": "3m24s", "Morpho": "15s",
    "Neoaves": "1h48m2s", "Noctuidae": "1m12s", "Osteichthyes": "2m11s", "Phasianidae": "28m17s",
    "Pieridae": "1m33s", "Rodent": "1h34m28s", "Spermatophyta": "14h12m34s",
    "Vertebrata": "5m54s", "Xenopsminutus": "2m4s",
}
PROT = {  # dataset: (hPar, Psi, mPar), None for NA
    "Ballesteros5": ("14m", "4h46m", "8h21m"),
    "Ballesteros10": ("30m", "7h48m", "12h24m"),
    "Ballesteros20": ("2h5m", "49h2m", "46h29m"),
    "Irissari5": ("3h16m", "11h2m", "10h17m"),
    "Irissari10": ("3h31m", "12h27m", "8h22m"),
    "Irissari20": ("5h35m", "28h41m", "36h14m"),
    "Jarvis5": ("37m", "8h21m", "7h35m"),
    "Jarvis10": ("20m", "9h24m", "3h36m"),
    "Jarvis20": ("45m", "17h16m", "12h23m"),
    "Ran5": ("3m", "1h33m", "53m"),
    "Ran10": ("6m", "3h8m", "2h34m"),
    "Ran20": ("30m", "5h29m", "6h25m"),
    "Ran": ("31h4m", None, None),
}
RNA = ["barkbeetles", "hummingbirds", "midges", "saxifragales"]

HEADER = """#!/bin/bash
set -euo pipefail
export OMP_NUM_THREADS=1
mkdir -p {out}
cd {out}
date +%s.%N > {out}/.start
"""
FOOTER = """date +%s.%N > {out}/.end
"""

jobs = []


def add(jid, est, body, out, deps=(), wandb=False):
    jdir = f"{ROOT}/jobs/{jid}"
    os.makedirs(jdir, exist_ok=True)
    script = f"{jdir}/run.sh"
    with open(script, "w") as f:
        f.write(HEADER.format(out=out) + body.strip() + "\n" + FOOTER.format(out=out))
    os.chmod(script, os.stat(script).st_mode | stat.S_IXUSR)
    jobs.append({"id": jid, "est": est, "script": script, "out": out,
                 "deps": list(deps), "wandb": wandb})


def evaluation(jid, aln, scheme_expr, out, est, deps):
    add(jid, est, f"""
scheme={scheme_expr}
"{IQ}" -seed 0 -s "{aln}" -p "$scheme" -pre "{out}/aln" -redo > "{out}/cmd.log" 2>&1
""", out, deps)


def hpar_pf(cat, ds, aln, est_pf, est_hpar):
    o = f"{ROOT}/out/{cat}/hPar-PF/{ds}"
    add(f"{cat}.hParPF.{ds}", est_pf, f"""
"{HPAR}" -seed 0 -s "{aln}" -pre "{o}/aln" -mset {MSET} -redo -hPartition-pf > "{o}/cmd.log" 2>&1
""", o)
    # hPartition scheme: written before the merge; if Stage 6 is skipped (one subset) it is
    # the final .partitions file
    evaluation(f"{cat}.hPar.{ds}.eval", aln,
               f'"{o}/aln.hPar.partitions"; [ -f "$scheme" ] || scheme="{o}/aln.partitions"',
               f"{ROOT}/out/{cat}/hPar-score/{ds}", est_hpar,
               [{"any": [{"file": f"{o}/aln.hPar.partitions"}, {"job": f"{cat}.hParPF.{ds}"}]}])
    evaluation(f"{cat}.hParPF.{ds}.eval", aln, f'"{o}/aln.partitions"',
               f"{ROOT}/out/{cat}/hPar-PF-score/{ds}", est_hpar, [{"job": f"{cat}.hParPF.{ds}"}])


def hpar(cat, ds, aln, est, mset=True):
    o = f"{ROOT}/out/{cat}/hPar/{ds}"
    ms = f"-mset {MSET} " if mset else ""
    add(f"{cat}.hPar.{ds}", est, f"""
"{HPAR}" -seed 0 -s "{aln}" -pre "{o}/aln" {ms}-redo -hPartition > "{o}/cmd.log" 2>&1
""", o)
    evaluation(f"{cat}.hPar.{ds}.eval", aln, f'"{o}/aln.partitions"',
               f"{ROOT}/out/{cat}/hPar-score/{ds}", est, [{"job": f"{cat}.hPar.{ds}"}])


def gpar(cat, ds, aln, est, est_eval):
    o = f"{ROOT}/out/{cat}/gPar/{ds}"
    base = os.path.basename(aln)
    add(f"{cat}.gPar.{ds}", est, f"""
rm -rf work && mkdir work && cp -r {TOOLS}/gPartition/* work/
echo 'iqtree_path = "{ROOT}/shim/iqbin/"' > work/config.py
cd work
PATH={PY3}:$PATH python gPartition.py -f "{aln}" -o "{o}/result" > "{o}/cmd.log" 2>&1
""", o)
    evaluation(f"{cat}.gPar.{ds}.eval", aln, f'"{o}/result/{base}.FINAL.nex"',
               f"{ROOT}/out/{cat}/gPar-score/{ds}", est_eval, [{"job": f"{cat}.gPar.{ds}"}])


def mpar(cat, ds, aln, est, est_eval):
    o = f"{ROOT}/out/{cat}/mPar/{ds}"
    base = os.path.basename(aln)
    add(f"{cat}.mPar.{ds}", est, f"""
rm -rf work && mkdir work && cp -r {TOOLS}/mPartition-2.1.1/mPartition/* work/
printf 'iqtree_path = "{ROOT}/shim/iqbin/"\\ntiger_path = "{ROOT}/shim/tigerbin/"\\n' > work/config.py
cd work
PATH={PY3}:$PATH python mPartition.py -f "{aln}" -o "{o}/result" > "{o}/cmd.log" 2>&1
""", o)
    evaluation(f"{cat}.mPar.{ds}.eval", aln, f'"{o}/result/Results/par.{base}"',
               f"{ROOT}/out/{cat}/mPar-score/{ds}", est_eval, [{"job": f"{cat}.mPar.{ds}"}])


def psi(cat, ds, alphabet, est):
    o = f"{ROOT}/out/{cat}/Psi/{ds}"
    add(f"{cat}.Psi.{ds}", est, f"""
rm -rf ThirdParty wandb {ds}.*
mkdir -p ThirdParty/iqtree-1.6.12-Linux/bin
ln -s "{ROOT}/shim/psi/iqtree" ThirdParty/iqtree-1.6.12-Linux/bin/iqtree
cp "{ROOT}/inputs/fasta/{ds}.fasta" .
"{PSIPY}" {TOOLS}/PsiPartition/PsiPartition_wandb.py --msa {ds}.fasta --format fasta \\
    --alphabet {alphabet} --max_partitions 30 --n_iter 30 > "{o}/cmd.log" 2>&1
""", o, wandb=True)


if __name__ == "__main__":
    for ds, (pf, g, p) in DNA.items():
        aln = f"{DATA}/DNA/empirical/{ds}.phy"
        e = max(secs(DNA_HPAR[ds]), 60)
        hpar_pf("dna", ds, aln, secs(pf), e)
        gpar("dna", ds, aln, secs(g), e)
        if p:
            psi("dna", ds, "dna", secs(p))

    for ds, (h, p, m) in PROT.items():
        aln = f"{DATA}/Protein/{ds}.phy" if ds != "Ran" else f"{DATA}/Protein/Ran.nex"
        e = max(secs(h), 60)
        hpar("prot", ds, aln, secs(h), mset=False)
        if m:
            mpar("prot", ds, aln, secs(m), e)
        if p:
            psi("prot", ds, "aa", secs(p))

    # RNA: the paper reports no run times here (Tables 10, S3 are BIC/AICc only), and the
    # competitors' code is unchanged, so only hPartition is rerun.
    for ds in RNA:
        aln = f"{DATA}/RNA/{ds}.phy"
        hpar("rna", ds, aln, 900)

    with open(f"{ROOT}/jobs.json", "w") as f:
        json.dump(jobs, f, indent=1)
    print(len(jobs), "jobs;", sum(1 for j in jobs if not j["id"].endswith(".eval")), "partitioning")
