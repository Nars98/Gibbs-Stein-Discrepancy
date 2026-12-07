## Ising experiment: GKSD, RF-GKSD, ZKSD, DKSD and TV against sample size.
## Run from the repository root:  Rscript experiments/ising/ising_exp.R <n_tot> <eps>

source("setup.R")
source("experiments/ising/ising_model.R")
library(xtable)

out_dir <- file.path("experiments", "ising", "results")

args <- commandArgs(trailingOnly = TRUE)

n_tot <- as.integer(args[1])
eps <- as.numeric(args[2])

d=15

J <- matrix(0, d, d)

for (i in seq_len(d - 1)) {
  J[i, i + 1] <- 0.5
  J[i + 1, i] <- 0.5
}

J_data <- matrix(0, d, d)

for(i in seq_len(d-1)){
  J_data[i,i+1] <- 2
  J_data[i+1,i] <- 2
}

set.seed(10)
h <- runif(d, min = -0.5, max = 0.5)

beta <- 1

beta_data <- beta + eps


res <- exact_ising_pmf(J, h, beta)

state_labels <- apply(
  res$states,
  1,
  paste,
  collapse = ""
)

sim <- simulate_ising_fast(
  J,
  h,
  beta = beta_data,
  n_samples = n_tot,
  burn = 1000
)

X <- sim$samples
sim_probs <- get_cond_probs(X, J, h, beta = beta)

gibbs_probs <- sim_probs

flip_probs <- ifelse(
  X == 1,
  1 - gibbs_probs,
  gibbs_probs
) / ncol(X)

N <- nrow(X)

sample_labels <- apply(
  X,
  1,
  paste,
  collapse = ""
)

emp_pmf <- table(
  factor(
    sample_labels,
    levels = state_labels
  )
) / N

emp_magnetisation <- colMeans(X)

glauber_list <- list(
  J = J,
  h = h,
  beta = beta
)

idx <- round(
  exp(
    seq(
      log(10),
      log(N),
      length.out = 10
    )
  )
)

cache_env <- new.env(parent = emptyenv())

b_ising <- 2 / d   # exponential Hamming kernel rho^H, rho = 1 - 2b (rbar = d*b = 2), used for all discrepancies

## Vectorised (default). The pairwise-loop versions below give the same N x N matrices;
## they scale as O(N^2 d^2) in R loops, so use them only for checking or with parallelisation.

gksd_k0 <- GKSD_fast_hamming(
            X,
            cbind(flip_probs),
            b = b_ising
          )

## GKSD (pairwise loop)
# gksd_k0 <- GKSD(
#   X,
#   cbind(flip_probs),
#   b = b_ising
# )

zksd_k0 <- ZKSD_fast(
            X,
            glauber_list,
            b = b_ising
          )

## ZKSD (pairwise loop)
# zksd_k0 <- ZKSD(
#   X,
#   glauber_list,
#   cache_env,
#   b = b_ising
# )


U <- difference_score(
  X = X,
  J = J,
  h = h,
  beta = beta,
  cache = cache_env
)

dksd_k0 <- DKSD_fast(
              X = X,
              U = U,
              b = b_ising
            )

## DKSD (pairwise loop)
# dksd_k0 <- ksd_langevin_discrete(
#   X = X,
#   U = U,
#   b = b_ising
# )

dksd_stats <- rep(NA, length(idx))
gksd_stats <- rep(NA, length(idx))
zksd_stats <- rep(NA, length(idx))
tv_stats <- rep(NA, length(idx))
rf_stat <- rep(NA, length(idx))

M_rf <- 400
r_samples <- rbinom(M_rf, d, b_ising)

for (k in seq_along(idx)) {
  n <- idx[k]
  print(n)
  X_dat <- X[1:n, ]

  ko_g <- gksd_k0[1:n, 1:n]

  gksd_stats[k] <- sum(ko_g) / (n^2)
  print(gksd_stats[k])

  ko_z <- zksd_k0[1:n, 1:n]

  zksd_stats[k] <- sum(ko_z) / (n^2)

  K <- dksd_k0[1:n, 1:n]

  dksd_stats[k] <- sum(K) / (n^2)

  emp_states <- apply(
    X_dat,
    1,
    paste,
    collapse = ""
  )

  emp_counts <- table(
    factor(
      emp_states,
      levels = state_labels
    )
  )

  emp_dist <- emp_counts / n

  tv_stats[k] <- tv_distance(
    emp_dist,
    res$pmf
  )

  rf_stat[k] <- mean(rf_gksd(
    X_dat,
    flip_probs[1:n, , drop = FALSE],
    r_samples = r_samples
  ))

  print(rf_stat[k])

  cat(
    "Computed n =",
    n,
    "\n"
  )
}

results_table <- data.frame(
  Samples = idx,
  GKSD = gksd_stats,
  ZKSD = zksd_stats,
  DKSD = dksd_stats,
  TV = tv_stats,
  RF_GKSD = rf_stat
)

tex_file <- file.path(out_dir, paste0(
  "diagnostic_convergence_eps_", eps,
  "_n_tot_", n_tot, ".tex"
))

csv_file <- file.path(out_dir, paste0(
  "diagnostic_convergence_eps_", eps,
  "_n_tot_", n_tot, ".csv"
))

tex_table <- xtable(
  results_table,
  digits = 6,
  caption = "Diagnostic statistics across sample sizes.",
  label = "tab:diagnostic_convergence"
)

write.csv(results_table, csv_file, row.names = FALSE)

print(
  tex_table,
  file = tex_file,
  include.rownames = FALSE
)
