# Rerun driver

The scripts that produced every table and figure of the paper: job generators, a scheduler that
pins each job to a free physical core, the wrappers it puts on the methods' `PATH`, and the
scripts that turn the outputs into the paper's tables, figures and the deposited `Raw_results/`.

Paths and host names are read from the environment:

| Variable | Default | What it is |
|---|---|---|
| `RERUN_ROOT` | current directory | working root; jobs write to `out/`, state to `state/` |
| `DATA` | `../hPartition-datasets` | the deposited alignments |
| `TOOLS` | `../tools` | checkouts of gPartition, mPartition, PsiPartition and their Python environments |
| `PRIMARY_HOST` | `host-a` | machine that runs every job whose run time is reported |
| `SECOND_HOST` | `host-b` | machine that runs only evaluations and the simulation study |
| `IQ240`, `PY27`, `MPDIR`, `PSI_PYTHON`, `PSIDIR` | see the scripts | used by the wrappers |

Binaries are expected in `$RERUN_ROOT/bin`: the hPartition builds named after their commit
(`hpartition-<commit>`) and stock IQ-TREE 2.4.0 as `iqtree2-2.4.0`. gPartition and mPartition
find IQ-TREE through `shim/iqbin/iqtree2`, which should be (a link to) the same stock release.

| Script | Role |
|---|---|
| `make_jobs.py`, `make_sim_jobs.py`, `make_s5_jobs.py`, `make_hparmem_jobs.py` | write `jobs.json`: one job per method and alignment, then its evaluation |
| `scheduler.py` | runs `jobs.json`, one job per physical core (`taskset`), with a memory limit per job |
| `shim/psi/iqtree`, `shim/psi-sim/iqtree` | IQ-TREE for PsiPartition with `-nt 4` replaced by `-nt 1` |
| `shim/tigerbin/tiger` | TIGER for mPartition |
| `run_psi_mem128.sh` | PsiPartition on the seven largest DNA alignments and Ran under a 128 GiB limit |
| `summary.py`, `compare.py` | per-cell BIC and run time |
| `collect.py` | gathers the finished runs and their logs into a results tree |
| `make_paper_tables.py` | the paper's result tables |
| `make_invariant_figs.py` | Figures 5 and 6 |
| `sim_rf_all.py`, `sim_rf.py`, `sim_stats.py` | RF distances for Figures 3 and 4 (plotted by `../simulated/plot.py`) and the paired tests |
| `make_raw_results.py` | `Raw_results/` of the data deposit |
| `phy2fasta.py` | PHYLIP to FASTA for PsiPartition |
