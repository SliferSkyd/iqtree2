# hPartition Benchmark Scripts

This directory contains the scripts used to benchmark **hPartition**, **hPartition-PF**, **gPartition**, **mPartition**, and **PsiPartition** on empirical, simulated and RNA-containing datasets as described in our paper, together with the analysis scripts that turn their output into the reported figures and tables.

## Server Environment

Every result in the paper comes from one run of all experiments with the corrected hPartition
(tag `hPartition-v2.0`), on machines of a single configuration: 2 x AMD EPYC 7413 (48 physical
cores) with 503 GB of memory. Every partitioning run whose time is reported ran on the same machine,
so the run times are directly comparable.

* Every job was pinned to one physical core (`taskset`) and used random seed 0.
* hPartition, gPartition and mPartition run IQ-TREE single-threaded. PsiPartition's distributed
  driver passes `-nt 4` to every IQ-TREE call and offers no option to change it, so an `iqtree`
  wrapper placed first on its `PATH` replaces it with `-nt 1`; every method therefore ran
  single-threaded on its core.
* Schemes were scored with stock IQ-TREE 2.4.0 (see *General Script Flow*).

The scripts below give, per method, the exact commands that were run. They were written for the
PBS and Slurm clusters of the original submission and submit one job per alignment; for the rerun
the same commands were driven by the scheduler in `rerun/`, which pins each job to a free core
instead (see `rerun/README.md`).

## Configuring the paths

None of the scripts hardcodes an installation path. Each reads the following from the environment, with the defaults shown:

| Variable | Default | What it is |
|---|---|---|
| `HPAR` | `../build/iqtree2` | the hPartition fork of IQ-TREE 2 built from this repository |
| `IQ` | `iqtree2` on `$PATH` | **stock** IQ-TREE 2.4.0, used only for the evaluation step |
| `PYTHON` | `python3` | interpreter for `gPartition.py` / `mPartition.py` |
| `GDIR`, `PSIDIR` | `../gPartition`, `../PsiPartition` | checkouts of the competing methods |
| `ALN`, `OUT` | see each script | input alignments and output root |

For example:

```bash
HPAR=/opt/hpartition/bin/iqtree2 IQ=/opt/iqtree-2.4.0/bin/iqtree2 ./empirical/dna/hPartition.sh
```

## Directory Structure

```
hPartition_scripts/
├── empirical/                  original benchmark, PBS
│   ├── dna/
│   │   ├── gPartition.sh
│   │   ├── hPartition.sh
│   │   ├── hPartition-PF.sh
│   │   └── PsiPartition.sh
│   └── protein/
│       ├── extract.py
│       ├── hPartition.sh
│       ├── mPartition.sh
│       └── PsiPartition.sh
├── simulated/                  original benchmark, PBS
│   ├── gPartition.sh
│   ├── hPartition.sh
│   ├── PsiPartition.sh
│   ├── summarize.py            RF distances, one row per alignment
│   └── plot.py                 Figures 3 and 4, and the paired tests
├── revision/                   experiments added during revision, Slurm
└── rerun/                      the driver that ran every experiment reported in the paper
    ├── rna.sh                  Tables 4, 6, S3
    ├── matched_model_set.sh    Table S5
    ├── stage2_ablation.sh      Stage 2 ablation (not in the paper)
    └── binary_data.sh          binary-data check
```

## General Script Flow

Most scripts follow a two-step process:

1. **Partitioning:** run the partitioning algorithm on the input alignment to produce a scheme.
2. **Evaluation:** score that scheme with a consistent stock IQ-TREE 2.4.0 command (`iqtree2 -seed 0 -s <alignment> -p <partition_file> -pre <output> -redo`).

The evaluation re-estimates the tree and all model parameters from scratch, so no score reported in the paper depends on whatever provisional tree a method used internally while building its scheme.

**`PsiPartition` is an exception.** It scores candidate schemes inside its own Bayesian optimisation loop (`PsiPartition_wandb.py`) and does not expose a scheme for external evaluation, so its criterion comes from its own final evaluation and no separate step is run.

## 1. Empirical Data Scripts (`empirical/`)

Scripts for the real-world DNA and protein alignments. Each generates one PBS job per alignment in `../pbs_scripts` and submits it.

### 1.1 DNA Alignments (`empirical/dna/`)

Iterate over all `.phy` files in `../test/`.

* **`hPartition.sh`** — runs `-hPartition`, restricting the candidate model set to `JC69,F81,HKY,GTR`, then evaluates.
* **`hPartition-PF.sh`** — runs `-hPartition-pf`, the optional Stage 6 merge (relaxed clustering, following the PartitionFinder logic), then evaluates. This is the comparison in Table 10.
* **`gPartition.sh`** — runs `gPartition.py`, then evaluates.
* **`PsiPartition.sh`** — runs `PsiPartition_wandb.py` with `--max_partitions 30 --n_iter 30`, the configuration distributed by its authors in `comparison/test_PsiPartition.py`.

### 1.2 Protein/Amino Acid Alignments (`empirical/protein/`)

Operate on the alignments in `../test/AA/`. `-mset` is not used here: it applies to nucleotide data only, since empirical amino-acid models differ between subsets only in their state frequencies.

* **`hPartition.sh`**, **`mPartition.sh`**, **`PsiPartition.sh`** (the last with `--alphabet aa`). `gPartition` is absent because it does not support protein data.
* **`extract.py`** — draws *k* random `CHARSET`s from a large NEXUS alignment and writes the concatenated subset in PHYLIP format with its partition scheme, which is how the 5-, 10- and 20-locus subsets were built. The draw is seeded (`--seed`, default 0); note that the exact subsets benchmarked in the paper are deposited with the data, so they need not be regenerated.

## 2. Simulated Data Scripts (`simulated/`)

Evaluate topological accuracy against the known true trees for SimDNA1 (1–10 loci) and SimDNA2 (6–15 loci), 100 alignments each.

* **`hPartition.sh`**, **`gPartition.sh`**, **`PsiPartition.sh`** — generate and submit one job per alignment. All three use the plain partitioning mode; Stage 6 is not enabled anywhere in the simulated benchmark.
* **`summarize.py`** — computes Robinson-Foulds distances between each inferred tree and its true tree with `ete3`, writing **one row per alignment** as CSV.
* **`plot.py`** — draws the RF **distributions** that appear as Figures 3 and 4 (box, median, interquartile range, whiskers at 1.5 × IQR, and a diamond for the mean RF that the Results compare), reading the CSV so that the figure is always drawn from measured trees. With `--paired` it also prints the per-alignment comparison reported in the Results: because all methods analyse the same alignments, each competitor is compared with hPartition alignment by alignment and tested with a two-sided Wilcoxon signed-rank test over the non-tied pairs.

```bash
cd simulated
python3 summarize.py --summary > per_rep.csv
python3 plot.py per_rep.csv --out . --paired
```

## 3. Revision Experiments (`revision/`)

Added in response to the reviewers.

* **`rna.sh`** — the four multi-locus alignments containing ribosomal or transfer RNA (Tables 4 and 6; AICc in Supplementary Table S3). Note that no method compared here models the covariation between paired stem positions: IQ-TREE 2.4.0 provides no RNA secondary-structure model, so the comparison is between partitioning schemes built on site-independent models.
* **`matched_model_set.sh`** — reruns hPartition with `-mset` omitted, so that it and gPartition search the same candidate set, and reruns gPartition beside it on the same node (Supplementary Table S5). This tests whether the difference in model fit follows from the model sets rather than the partitioning.
* **`stage2_ablation.sh`** — three builds differing **only** in Stage 2, everything downstream identical, isolating the seeding step; its results are not reported in the paper. It also runs the standard build at five seeds, so the ablation differences can be read against hPartition's own seed-to-seed variation. The two patched builds are separate checkouts of this repository; point `GPAR2` and `NOVAR` at their binaries.
* **`binary_data.sh`** — RY-recodes a DNA alignment and runs it with `-st BIN`, checking the claim that the pipeline is not restricted to four states. Morphological and codon data were checked the same way, on simulated alignments; neither is benchmarked and the paper does not claim they are.
