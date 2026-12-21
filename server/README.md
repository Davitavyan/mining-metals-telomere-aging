# Element-mixture models on the cluster

The three mixture methods are slow — 1000 bootstrap samples × 100 repetitions for
WQS and 10,000 MCMC iterations for BKMR, for each of eight outcomes — so they run
as a batch job and the project reads their output back.

## Files

| File | What it does |
| --- | --- |
| `metal_mixtures_combined.R` | WQS, qgcomp and BKMR for the eight outcomes, MRR and NMR participants together (the main models of the paper) |
| `metal_mixtures_by_group.R` | The same models within one region of residence, given on the command line |
| `metal_mixtures_combined.sbatch` | Slurm job for the combined run, one node, 32 CPUs |
| `metal_mixtures_by_group.sbatch` | Slurm job for one region, one node, 32 CPUs |
| `metal_mixtures_by_group_array.sbatch` | The same run as eight array tasks, one per outcome |

## Order

1. the `mixture-input` chunk of `Analysis.Rmd` writes `server/metal_mixture_input.csv`: one row per
   participant with region of residence, the covariates, the eight outcomes and
   the 19 z-scored element concentrations.
2. Copy that file and the scripts into one folder on the cluster and submit:

   ```bash
   sbatch metal_mixtures_combined.sbatch                  # MRR + NMR together
   sbatch metal_mixtures_by_group.sbatch exposed          # MRR
   sbatch metal_mixtures_by_group.sbatch unexposed        # NMR
   ```

   The scripts read the CPU count from `SLURM_CPUS_PER_TASK` (or `SLURM_NTASKS`)
   and hand it to the forked workers of `gwqs()`. The `.sbatch` files pin the BLAS
   to one thread so that the workers do not oversubscribe the node. Keep Unix line
   endings in them.

3. Copy back into the project, keeping the file names:

   | On the cluster | In the project |
   | --- | --- |
   | `results/` | `results/mixtures/combined/` |
   | `results/exposed_paper/` | `results/mixtures/exposed_paper/` |
   | `results/unexposed_paper/` | `results/mixtures/unexposed_paper/` |

   Needed back: `<outcome>_WQS.csv`, `<outcome>_qgcomp.csv`, `<outcome>_PIP.csv`
   and `mixture_effects.csv`. `sessionInfo.txt` and the WQS diagnostic PDFs are
   useful to keep; the `.rds` model objects are tens of megabytes each and can
   stay on the cluster.

4. the `mixture-results` chunk reads them, applies the thresholds and writes
   Supplementary Tables S10 to S12; the `figure-3` and `figure-s6-s7` chunks
   draw the figures.

## Settings

Identical in both scripts, so that the combined and the by-region models differ
only in the participants they use:

- every one of the 19 elements enters every model, none is dropped;
- all models are adjusted for age, sex, BMI and smoking;
- WQS: positive index, `q = NULL` (the elements arrive as z-scores),
  `validation = 0`, `b = 1000`, `rh = 100`, seed 2016. With `validation = 0` the
  weights and the index coefficient come from the same participants, so the index
  coefficient is descriptive, not a test;
- qgcomp: quartile scores, Bayesian ridge. An element whose quartile cut-points
  all fall on one value — Al, about 90 % of whose values sit at the detection
  limit — is scored detected / at the detection limit instead, so that it enters
  the model rather than as an all-zero column;
- BKMR: outcome split at its median, component-wise variable selection,
  10,000 iterations, seed 123.
