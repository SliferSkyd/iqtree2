#!/bin/bash
# Run PsiPartition, exactly as in the benchmark, under a 128 GiB per-job memory limit (RLIMIT_AS),
# on the DNA datasets it has no result for and on the full Ran alignment, to record how it fails.
set -u
R=${RERUN_ROOT:-$PWD}
PY=${PSI_PYTHON:-python3}
LIMIT=$((128 * 1024 * 1024 * 1024))
run() {  # run <name> <alphabet> <fasta-producing command...>
  local ds=$1 alpha=$2; shift 2
  local o=$R/out/psi-mem128/$ds
  mkdir -p "$o" && cd "$o" || return
  rm -rf ThirdParty wandb "$ds".*
  mkdir -p ThirdParty/iqtree-1.6.12-Linux/bin
  ln -s "$R/shim/psi/iqtree" ThirdParty/iqtree-1.6.12-Linux/bin/iqtree
  "$@" > convert.log 2>&1
  date +%s.%N > .start
  OMP_NUM_THREADS=1 taskset -c 47 prlimit --as=$LIMIT \
    "$PY" ${PSIDIR:-../tools/PsiPartition}/PsiPartition_wandb.py --msa "$ds.fasta" --format fasta \
      --alphabet "$alpha" --max_partitions 30 --n_iter 30 > cmd.log 2>&1
  echo $? > .rc
  date +%s.%N > .end
  rm -f "$ds.fasta"
  echo "$ds rc=$(cat .rc) $(grep -m1 -o 'MemoryError.*\|Unable to allocate.*' cmd.log)"
}
for ds in Actinopterygii Aculeata Neoaves Phasianidae Xenopsminutus Rodent Spermatophyta; do
  run $ds dna python3 $R/phy2fasta.py ${DATA:-../hPartition-datasets}/DNA/empirical/$ds.phy $ds.fasta
done
run Ran aa "$PY" -c "from Bio import AlignIO; AlignIO.convert('${DATA:-../hPartition-datasets}/Protein/Ran.nex','nexus','Ran.fasta','fasta')"
echo ALL DONE
