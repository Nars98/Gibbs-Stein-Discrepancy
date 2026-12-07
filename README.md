# Gibbs–Stein Discrepancy

R code for *A Gibbs–Stein Discrepancy for Assessing Sample Quality in High-Dimensional Binary Spaces*.

## Layout

```
setup.R                  loads utils/, gksd/, alt_stein/
run_all.R, run_all.txt   run all experiments and plots (R / bash)
plot_all.R               BVS and Ising figures
gksd/
  gksd.R                 GKSD with the Hamming kernel (GKSD loop, GKSD_fast_hamming)
  rf_gksd.R              random-feature GKSD with Walsh features
  gibbs_poly.R           linear and linear + pairwise polynomial Stein features
alt_stein/
  dksd.R                 difference-operator discrete KSD (ksd_langevin_discrete loop, DKSD_fast)
  zksd.R                 Zanella-type KSD for the Ising model (ZKSD loop, ZKSD_fast)
utils/
  binary_states.R        enumerate {-1,+1}^d
  distances.R            TV and squared distances
experiments/
  bvs/
    bvs_model.R          simulated data, exact posterior, full conditionals
    samplers.R           GS_full, TGS_full
    bvs_final.R          GS vs TGS at matched cost, p = 10
    results/
  ising/
    ising_model.R        Glauber simulator, exact pmf, difference scores
    ising_exp.R          GKSD, RF-GKSD, ZKSD, DKSD and TV against sample size
    run_1d.sub           PBS job script
    results/
```

## Running

Run everything from the repository root (in RStudio, open `gibbs-stein-discrepancy.Rproj`).

```bash
Rscript run_all.R                                   # everything
Rscript experiments/bvs/bvs_final.R 2               # one BVS scenario (1-4)
Rscript experiments/ising/ising_exp.R 10000 -1      # n_tot, eps
Rscript plot_all.R
```

## Vectorised and pairwise-loop discrepancies

Both experiments use the vectorised Stein kernel matrices by default (`GKSD_fast_hamming`, `DKSD_fast`, `ZKSD_fast`).
The pairwise-loop versions (`GKSD`, `ksd_langevin_discrete`, `ZKSD`) return the same
N x N matrices and are included as an option in `ising_exp.R` and `bvs_final.R`, commented out. To use one,
uncomment it in place of the vectorised call.

The loop versions cost O(N^2 d^2) kernel evaluations in R loops, so for large N they would require
parallelisation (e.g. over rows of the kernel matrix). For small to moderate N the vectorised version works best.

R packages: `MASS`, `xtable`; for plots `ggplot2`, `dplyr`, `tidyr`, `scales`.
