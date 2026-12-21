#!/bin/bash
#SBATCH --job-name=metal_mix_grp
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=156G
#SBATCH --output=%x_%j.log

## WQS / qgcomp / BKMR metal-mixture models within one exposure group.
## Submit once per group, from the folder holding metal_mixture_input.csv and the R script:
##   cd <work folder>
##   sbatch metal_mixtures_by_group.sbatch exposed      # MRR -> results/exposed_paper/
##   sbatch metal_mixtures_by_group.sbatch unexposed    # NMR -> results/unexposed_paper/
## Progress: metal_mix_grp_<jobid>.log in the submit folder (the first log line names the group)
## One R process with 32 CPUs on one node: gwqs forks its workers on that node, so more nodes
## would not help. 32 workers run the 100 WQS holdouts in about 4 rounds.
## Keep Unix line endings in this file (dos2unix it if it was edited on Windows).

if [ "$1" != "exposed" ] && [ "$1" != "unexposed" ]; then
  echo "usage: sbatch metal_mixtures_by_group.sbatch exposed|unexposed" >&2
  exit 1
fi

## tiny matrices: single-threaded BLAS, so 32 forked R workers do not oversubscribe the CPUs
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

cd "$SLURM_SUBMIT_DIR"
## site R installation; packages come from the user library
Rscript metal_mixtures_by_group.R "$1"
