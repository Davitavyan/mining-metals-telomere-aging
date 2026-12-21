#!/bin/bash
#SBATCH --job-name=metal_mix
#SBATCH --nodes=1
#SBATCH --mem 100gb
#SBATCH --ntasks=32
#SBATCH --output=%x_%j.log

## WQS / qgcomp / BKMR metal-mixture models (MRR + NMR combined).
## Submit from the folder holding the three uploaded files:
##   cd <work folder> && sbatch metal_mixtures_combined.sbatch
## Results go to ./results/ ; progress is in metal_mix_<jobid>.log in the submit folder
## --nodes=1 keeps all 32 CPUs on the node where R runs (gwqs forks its workers there).
## Keep Unix line endings in this file (dos2unix it if it was edited on Windows).

## tiny matrices: single-threaded BLAS, so 32 forked R workers do not oversubscribe the CPUs
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

cd "$SLURM_SUBMIT_DIR"
## load R here if the server needs it, e.g.:  module load R   or   conda activate <env>
Rscript metal_mixtures_combined.R
