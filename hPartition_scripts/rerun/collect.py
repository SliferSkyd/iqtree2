#!/usr/bin/env python3
"""Copy the results and logs of the rerun into this repository; safe to run again as more jobs
finish (it rebuilds runs/ and results/ from scratch).

Source: $RERUN_ROOT (jobs.json, state/, out/). Only finished jobs
("done") are taken, and for an evaluation only the run the tables use: when IQ-TREE aborted on a
scheme (RateFree EM assertion), the -m TEST rerun (<method>-score-test) replaces it and the
aborted runs are left out. Kept per run: the command (run.sh), start/end time stamps, the scheme,
IQ-TREE reports, trees and logs; left out: site log-likelihoods, checkpoints, model caches,
distance matrices, alignment copies and the tools' scratch directories. Text files over 1 MB are
stored gzipped.
"""
import gzip, json, os, re, shutil, subprocess, sys
SRC = os.environ.get("RERUN_ROOT", os.getcwd())
DST = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GZ_OVER = 1 << 20
SKIP_DIRS = {"work", "wandb", "ThirdParty", "siteLH"}
SKIP_RE = re.compile(r"\.(sitelh|ckp\.gz|model\.gz|mldist|bionj|fasta|uniqueseq\.phy)$|\.srate$")

def copy_tree(src, dst):
    n = 0
    for root, dirs, files in os.walk(src):
        dirs[:] = [d for d in dirs if d not in SKIP_DIRS]
        for f in files:
            if SKIP_RE.search(f): continue
            s = os.path.join(root, f); rel = os.path.relpath(s, src)
            # an evaluation's cmd.log is IQ-TREE's screen output, the same text as its aln.log
            a = os.path.join(root, "aln.log")
            if f == "cmd.log" and os.path.exists(a) and os.path.getsize(a) == os.path.getsize(s): continue
            d = os.path.join(dst, rel); os.makedirs(os.path.dirname(d), exist_ok=True)
            if os.path.getsize(s) > GZ_OVER:
                with open(s, "rb") as i, gzip.open(d + ".gz", "wb", compresslevel=9) as o:
                    shutil.copyfileobj(i, o)
            else:
                shutil.copy2(s, d)
            n += 1
    return n

def main():
    jobs = json.load(open(f"{SRC}/jobs.json"))
    state = {}
    for j in jobs:
        p = f"{SRC}/state/{j['id']}.json"
        state[j["id"]] = json.load(open(p)) if os.path.exists(p) else None
    done = {i for i, s in state.items() if s and s["status"] == "done"}
    for d in ("runs", "results"):
        shutil.rmtree(f"{DST}/{d}", ignore_errors=True)
    index = []
    for j in jobs:
        i = j["id"]
        if i not in done or i.startswith("validate"): continue
        out = j["out"].rstrip("/")
        rel = os.path.relpath(out, f"{SRC}/out")
        if rel.startswith(".."): continue
        dst = f"{DST}/runs/{rel}"
        n = copy_tree(out, dst)
        shutil.copy2(j["script"], f"{dst}/run.sh")
        st = state[i]
        index.append({"job": i, "dir": f"runs/{rel}", "host": st.get("host", os.environ.get("PRIMARY_HOST", "host-a")),
                      "start": st["start"], "end": st["end"], "hours": round((st["end"] - st["start"]) / 3600, 3),
                      "peak_rss_gb": st.get("peak_rss_gb"), "files": n})
    # an evaluation replaced by its -m TEST rerun: keep only the rerun
    for e in [x for x in index if x["job"].endswith(".eval_test")]:
        base = e["job"][:-len("_test")]
        for x in [x for x in index if x["job"] in (base, base + "_safe")]:
            shutil.rmtree(f"{DST}/{x['dir']}", ignore_errors=True); index.remove(x)
    os.makedirs(f"{DST}/results", exist_ok=True)
    with open(f"{DST}/results/runs.tsv", "w") as f:
        cols = ["job", "dir", "host", "start", "end", "hours", "peak_rss_gb"]
        f.write("\t".join(cols) + "\n")
        for x in sorted(index, key=lambda x: x["job"]):
            f.write("\t".join(str(x[c]) for c in cols) + "\n")
    # summary tables
    def run(cmd, path):
        r = subprocess.run(cmd, cwd=SRC, capture_output=True, text=True)
        open(f"{DST}/results/{path}", "w").write(r.stdout)
    run([sys.executable, f"{SRC}/summary.py"], "summary.txt")
    psi = os.environ.get("PSI_PYTHON", "python3")
    # RF of all three rerun methods (per_rep.csv) and the paired Wilcoxon comparison
    run([psi, f"{SRC}/sim_rf_all.py", f"{DST}/results"], "simulation_stats.txt")
    for old in ("simulation_rf.csv",):
        if os.path.exists(f"{DST}/results/{old}"): os.remove(f"{DST}/results/{old}")
    os.replace(f"{DST}/results/per_rep.csv", f"{DST}/results/simulation_rf.csv")
    # the manuscript's tables and the invariant-site figures, as built from these runs
    os.makedirs(f"{DST}/results/paper", exist_ok=True)
    run([sys.executable, f"{SRC}/make_paper_tables.py", f"{DST}/results/paper"], "paper/notes.txt")
    run([psi, f"{SRC}/make_invariant_figs.py", f"{DST}/results/paper"], "paper/invariant_sites.txt")
    # hPartition's own peak memory (plain -hPartition under /usr/bin/time -v) and S2 counts
    with open(f"{DST}/results/hpar_memory_candidates.tsv", "w") as f:
        f.write("dataset\tmax_rss_gb\tcandidate_models_fitted\tcandidate_models_kept\n")
        import glob, re
        for d in sorted(glob.glob(f"{SRC}/out/dna/hPar-mem/*/")):
            ds = os.path.basename(d.rstrip("/")); t = open(f"{d}/time.txt").read(); c = open(f"{d}/cmd.log").read()
            kb = int(re.search(r"Maximum resident set size \(kbytes\): (\d+)", t)[1])
            f.write(f"{ds}\t{kb / 2**20:.3f}\t{re.search(r'fitted: (\d+)', c)[1]}\t{re.search(r'kept: (\d+)', c)[1]}\n")
    # the scripts that produced it all
    os.makedirs(f"{DST}/scripts/rerun", exist_ok=True)
    for f in ("make_jobs.py", "make_sim_jobs.py", "scheduler.py", "summary.py", "compare.py",
              "sim_rf.py", "sim_stats.py", "sim_rf_all.py", "phy2fasta.py", "make_s5_jobs.py",
              "make_hparmem_jobs.py", "make_paper_tables.py", "make_invariant_figs.py"):
        shutil.copy2(f"{SRC}/{f}", f"{DST}/scripts/rerun/{f}")
    shutil.rmtree(f"{DST}/scripts/rerun/shim", ignore_errors=True)
    shutil.copytree(f"{SRC}/shim", f"{DST}/scripts/rerun/shim", symlinks=True)
    print(f"{len(index)} runs copied")

if __name__ == "__main__":
    main()
