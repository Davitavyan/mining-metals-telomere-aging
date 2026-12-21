#!/bin/bash
#SBATCH --job-name=metal_mix_arr
#SBATCH --partition=compute
#SBATCH --array=1-8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=50
#SBATCH --mem=64G
#SBATCH --output=%x_%A_%a.log

## Fastest variant: one array task per outcome, the 8 outcomes of a group run side by side.
## Each task: one R process with 50 CPUs -> the 100 WQS holdouts in 2 rounds.
## Same seeds per outcome as the one-job script, so the results are the same.
## Submit once per group, from the folder holding metal_mixture_input.csv and the R script:
##   cd <work folder>
##   sbatch metal_mixtures_by_group_array.sbatch exposed      # MRR -> results/exposed_paper/
##   sbatch metal_mixtures_by_group_array.sbatch unexposed    # NMR -> results/unexposed_paper/
## Logs: metal_mix_arr_<jobid>_<task>.log (task 1-8 = outcome below)
## Keep Unix line endings in this file (dos2unix it if it was edited on Windows).

if [ "$1" != "exposed" ] && [ "$1" != "unexposed" ]; then
  echo "usage: sbatch metal_mixtures_by_group_array.sbatch exposed|unexposed" >&2
  exit 1
fi

OUTCOMES=(tel.corrected chr11_9384833 chr12_949953 chr3_169764968 RAD52_region RAD52 comet_OliveMoment RNAAge)
Y=${OUTCOMES[$((SLURM_ARRAY_TASK_ID - 1))]}

## tiny matrices: single-threaded BLAS, so the forked R workers do not oversubscribe the CPUs
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

cd "$SLURM_SUBMIT_DIR"
## site R installation; packages come from the user library
Rscript metal_mixtures_by_group.R "$1" "$Y"
