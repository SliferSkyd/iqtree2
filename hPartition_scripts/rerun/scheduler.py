#!/usr/bin/env python3
"""Run jobs.json on this shared machine, one job per physical core.

* Only physical cores are used: a core is taken only if both of its SMT threads (cpu p and
  p+48) have been idle over the last sampling window, and a job is pinned to thread p with
  taskset, so its sibling stays free and no two jobs share a core.
* RESERVE idle physical cores are always left for other users.
* The longest ready job (by previous run time) starts first.
* Each job runs in its own session; the resident memory of all its processes is summed every
  loop, its peak is recorded, and the job is killed if it exceeds MEM_LIMIT_GB.
* A job is ready when its dependencies are met; PsiPartition jobs also wait for a wandb login.

State per job is in state/<id>.json; the scheduler re-reads jobs.json every loop, so jobs can be
added while it runs. It survives the end of the session that started it (setsid + nohup).

Several machines sharing this directory can each run one scheduler. A job is claimed by creating
state/<id>.claim exclusively before it starts, so no two machines start the same job; its state
records the host, and each scheduler watches only the jobs of its own host (a state without a
host belongs to PRIMARY_HOST, where the jobs ran before there were several machines). To run a
job again, delete both state/<id>.json and state/<id>.claim.
"""
import json
import os
import signal
import socket
import subprocess
import time

ROOT = os.environ.get("RERUN_ROOT", os.getcwd())
NPHYS = 48            # physical cores; cpu p and p + NPHYS are SMT siblings
RESERVE = 4           # idle physical cores left for others
BUSY = 0.25           # a thread is busy above this utilisation
MEM_LIMIT_GB = 32
MEM_HEADROOM_GB = 32  # MemAvailable must exceed the limit plus this to start a job
LOOP = 20
MAX_START_PER_LOOP = 4
PSI_HOLD = 10                 # cores held for PsiPartition while waiting for the wandb login,
PSI_HOLD_UNTIL = 1797064200   # 2026-12-12 15:30 local time at the latest
PAGE = os.sysconf("SC_PAGE_SIZE")
HOST = socket.gethostname()
PRIMARY_HOST = os.environ.get("PRIMARY_HOST", "host-a")


def log(msg):
    with open(f"{ROOT}/scheduler.log", "a") as f:
        f.write(time.strftime("%Y-%m-%d %H:%M:%S ") + f"[{HOST}] " + msg + "\n")


def cpu_times():
    t = {}
    with open("/proc/stat") as f:
        for line in f:
            if line.startswith("cpu") and line[3].isdigit():
                p = line.split()
                v = list(map(int, p[1:]))
                t[int(p[0][3:])] = (v[3] + v[4], sum(v))   # idle + iowait, total
    return t


def mem_available_gb():
    with open("/proc/meminfo") as f:
        for line in f:
            if line.startswith("MemAvailable"):
                return int(line.split()[1]) / 1024 / 1024
    return 0


def session_rss_gb():
    """Resident memory summed by session id, in GB."""
    rss = {}
    for pid in os.listdir("/proc"):
        if not pid.isdigit():
            continue
        try:
            with open(f"/proc/{pid}/stat") as f:
                s = f.read()
            fields = s[s.rfind(")") + 2:].split()
            sid, pages = int(fields[3]), int(fields[21])
        except (OSError, IndexError, ValueError):
            continue
        rss[sid] = rss.get(sid, 0) + pages * PAGE
    return {k: v / 2**30 for k, v in rss.items()}


def wandb_ready():
    try:
        with open(os.path.expanduser("~/.netrc")) as f:
            return "api.wandb.ai" in f.read()
    except OSError:
        return False


def load_state(jid):
    try:
        with open(f"{ROOT}/state/{jid}.json") as f:
            return json.load(f)
    except OSError:
        return None


def save_state(jid, st):
    tmp = f"{ROOT}/state/{jid}.json.tmp"
    with open(tmp, "w") as f:
        json.dump(st, f, indent=1)
    os.replace(tmp, f"{ROOT}/state/{jid}.json")


def is_eval(j):
    """Evaluations only score a scheme (BIC), so they run on the other hosts, leaving
    PRIMARY_HOST's cores to the jobs whose run time is reported."""
    return ".eval" in j["id"]


def host_ok(j):
    """A job with "only_host" runs on that host alone (the simulation study, which reports
    no run times, runs on the second host). Otherwise the primary host runs every partitioning job
    and the others only evaluations."""
    if j.get("only_host"):
        return j["only_host"] == HOST
    return eval_only_ok(j) if HOST != PRIMARY_HOST else not is_eval(j)


def eval_only_ok(j):
    """Other hosts run only evaluations: their cores are ~15% slower than PRIMARY_HOST's, and
    every reported run time must come from one machine, while a BIC does not depend on it."""
    return ".eval" in j["id"] and not j.get("primary_only")


def add_test_fallback(j):
    """When an evaluation fails (e.g. IQ-TREE aborting inside the FreeRate EM), queue it again
    with the standard ModelFinder, -m TEST, which leaves out FreeRate models. The failed run is
    kept; the new job writes to <out with -score replaced by -score-test>. Returns its id."""
    tid = j["id"] + "_test"
    out = j["out"].replace("-score/", "-score-test/").replace("-score-safe/", "-score-test/")
    if out == j["out"]:
        out = j["out"].rstrip("/") + "-test"
    with open(j["script"]) as f:
        body = f.read()
    if " -redo" not in body:
        return None
    body = body.replace(j["out"], out).replace(" -redo", " -m TEST -redo", 1)
    jd = f"{ROOT}/jobs/{tid}"
    os.makedirs(jd, exist_ok=True)
    with open(f"{jd}/run.sh", "w") as f:
        f.write(body.replace("#!/bin/bash\n", "#!/bin/bash\n# automatic -m TEST retry of the "
                             f"failed evaluation {j['id']}\n", 1))
    os.chmod(f"{jd}/run.sh", 0o755)
    nj = {k: v for k, v in j.items() if k not in ("defer",)}
    nj.update(id=tid, script=f"{jd}/run.sh", out=out, deps=[], urgent=True)
    tmp = f"{ROOT}/jobs.json.{HOST}.tmp"
    with open(f"{ROOT}/jobs.json") as f:
        jobs = json.load(f)
    if any(x["id"] == tid for x in jobs):
        return None
    jobs.append(nj)
    with open(tmp, "w") as f:
        json.dump(jobs, f, indent=1)
    os.replace(tmp, f"{ROOT}/jobs.json")
    return tid


def claim(jid):
    """Claim a job for this host; False if another scheduler already has it."""
    try:
        fd = os.open(f"{ROOT}/state/{jid}.claim", os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
    except FileExistsError:
        return False
    with os.fdopen(fd, "w") as f:
        f.write(f"{HOST} {os.getpid()} {time.time()}\n")
    return True


def dep_met(d, states):
    if "any" in d:
        return any(dep_met(x, states) for x in d["any"])
    if "file" in d:
        return os.path.exists(d["file"])
    if "job" in d:
        st = states.get(d["job"])
        return bool(st) and st["status"] == "done"
    return False


def dep_failed(d, states):
    if "any" in d:
        return all(dep_failed(x, states) for x in d["any"])
    if "job" in d:
        st = states.get(d["job"])
        return bool(st) and st["status"] in ("failed", "oom")
    return False


def job_rc(jid, proc, pid):
    """Exit code of the job script, or None while it runs."""
    if proc is not None and proc.poll() is None:
        return None
    if proc is None:
        try:
            os.kill(pid, 0)
            return None
        except ProcessLookupError:
            pass
    try:
        with open(f"{ROOT}/jobs/{jid}/rc") as f:
            return int(f.read().strip())
    except (OSError, ValueError):
        return -1   # wrapper died without writing the exit code


def main():
    running = {}   # jid -> (Popen or None if adopted from an earlier scheduler, core, pid)
    with open(f"{ROOT}/jobs.json") as f:
        for j in json.load(f):
            st = load_state(j["id"])
            if st and st["status"] == "running" and st.get("host", PRIMARY_HOST) == HOST:
                running[j["id"]] = (None, st["core"], st["pid"])
                log(f"{j['id']}: adopted, pid {st['pid']} on core {st['core']}")
    prev = cpu_times()
    log(f"scheduler started, pid {os.getpid()}")
    while True:
        time.sleep(LOOP)
        cur = cpu_times()
        util = {c: 1 - (cur[c][0] - prev[c][0]) / max(cur[c][1] - prev[c][1], 1) for c in cur}
        prev = cur
        with open(f"{ROOT}/jobs.json") as f:
            jobs = json.load(f)
        states = {j["id"]: load_state(j["id"]) for j in jobs}

        # finished jobs and memory
        rss = session_rss_gb()
        limit_of = {j["id"]: j.get("mem_limit_gb", MEM_LIMIT_GB) for j in jobs}
        for jid, (proc, core, pid) in list(running.items()):
            st = states[jid]
            mem = rss.get(pid, 0.0)
            st["peak_rss_gb"] = round(max(st.get("peak_rss_gb", 0.0), mem), 3)
            rc = job_rc(jid, proc, pid)
            limit = limit_of.get(jid, MEM_LIMIT_GB)   # a job may carry its own "mem_limit_gb"
            if rc is None and mem > limit:
                os.killpg(pid, signal.SIGKILL)
                if proc:
                    proc.wait()
                st.update(status="oom", end=time.time(), rc=-9)
                log(f"{jid}: killed, {mem:.1f} GB > {limit} GB")
                del running[jid]
            elif rc is not None:
                st.update(status="done" if rc == 0 else "failed", end=time.time(), rc=rc)
                log(f"{jid}: {st['status']} rc={rc} on core {core}, "
                    f"{(st['end'] - st['start']) / 3600:.2f} h, peak {st['peak_rss_gb']} GB")
                del running[jid]
                job = next((x for x in jobs if x["id"] == jid), None)
                if (rc != 0 and job and ".eval" in jid and not jid.endswith(("_test", "_safe"))
                        and not any(x["id"] in (jid + "_test", jid + "_safe".replace("_safe", "_test"))
                                    for x in jobs)):
                    base = jid.rsplit(".eval", 1)[0] + ".eval_test"
                    if not any(x["id"] == base for x in jobs):
                        tid = add_test_fallback(job)
                        if tid:
                            log(f"{tid}: queued, -m TEST retry of {jid}")
            save_state(jid, st)
            states[jid] = st

        # jobs whose dependency failed will never run
        for j in jobs:
            if states[j["id"]] is None and any(dep_failed(d, states) for d in j["deps"]):
                states[j["id"]] = {"status": "skipped", "reason": "dependency failed"}
                save_state(j["id"], states[j["id"]])
                log(f"{j['id']}: skipped, a dependency failed")

        # free physical cores: both threads idle and not ours
        mine = {core for _, core, _ in running.values()}
        free = [p for p in range(NPHYS)
                if p not in mine and util[p] < BUSY and util[p + NPHYS] < BUSY]
        usable = max(len(free) - RESERVE, 0)
        if not wandb_ready() and time.time() < PSI_HOLD_UNTIL:
            usable = max(usable - PSI_HOLD, 0)

        ready = [j for j in jobs if states[j["id"]] is None
                 and all(dep_met(d, states) for d in j["deps"])
                 and (not j["wandb"] or wandb_ready())
                 and host_ok(j)
                 and not j.get("hold")]   # held jobs wait until "hold" is removed from jobs.json
        # evaluations first: each one finishes a result and its partitioning is already done;
        # then the longest partitioning job
        # jobs marked "urgent" in jobs.json jump the queue
        # order: urgent jobs, then gPartition and PsiPartition (and gPartition's evaluations),
        # then other evaluations, then the longest partitioning job
        def competitor(j):
            return ".gPar." in j["id"] or ".Psi." in j["id"]
        # jobs marked "defer" run only once nothing else is ready; a larger value waits longer
        ready.sort(key=lambda j: (not j.get("urgent"), int(j.get("defer", 0)), not competitor(j),
                                  not j["id"].endswith(".eval"), -j["est"]))

        started = 0
        for j in ready:
            if started >= min(usable, MAX_START_PER_LOOP):
                break
            if mem_available_gb() < j.get("mem_limit_gb", MEM_LIMIT_GB) + MEM_HEADROOM_GB:
                log("not starting: low memory")
                break
            if not claim(j["id"]) or load_state(j["id"]) is not None:
                continue   # another machine took it
            core = free[started]
            logf = open(f"{ROOT}/jobs/{j['id']}/job.log", "w")
            rcfile = f"{ROOT}/jobs/{j['id']}/rc"
            if os.path.exists(rcfile):
                os.remove(rcfile)
            wrapper = f'bash "{j["script"]}"; echo $? > "{rcfile}"'
            proc = subprocess.Popen(["taskset", "-c", str(core), "bash", "-c", wrapper],
                                    stdout=logf, stderr=subprocess.STDOUT,
                                    start_new_session=True, cwd=f"{ROOT}/jobs/{j['id']}")
            running[j["id"]] = (proc, core, proc.pid)
            st = {"status": "running", "host": HOST, "core": core, "pid": proc.pid,
                  "start": time.time()}
            save_state(j["id"], st)
            log(f"{j['id']}: started on core {core} (est {j['est'] / 3600:.2f} h), "
                f"{len(free)} cores free")
            started += 1

        pending = sum(1 for j in jobs if states[j["id"]] is None)
        if not running and pending == 0 and HOST == PRIMARY_HOST:
            log("all jobs finished")
            return


if __name__ == "__main__":
    main()
