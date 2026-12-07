## BVS experiment at p = 50 (no exact posterior).
## Run from the repository root:  Rscript experiments/bvs/bvs_highdim.R
##
## NOTE: as in the original script, lines using true_incl_probs,
## inclusion_prob_est_gs/_tgs and flip_probs_gs/_tgs rely on objects that are
## not created here (they came from an earlier bvs_final.R session). See README.

source("setup.R")
source("experiments/bvs/bvs_model.R")
source("experiments/bvs/samplers.R")
library(ggplot2)


set.seed(3)
# Define parameters
n_o <- 20  # Number of observations
p <- 50# Number of covariates
c <- 10^3  # Prior hyperparameter for the covariance matrix
mu <- 1
epsilon <- 0.5
lambda <- 1
prior_p_incl <- 1/p  # Prior probability of inclusion

scenario <- 1
SNR <- 2

true_par <- simulate_data(n = n_o, p = p, c = c, SNR = SNR, scenario = scenario, mu = mu, lambda = lambda, prior_p_incl= prior_p_incl)

# Generate simulated data
#hyper_par <- simulate_data(n = n, p = p, c = c, SNR = 3, scenario = 1, mu = mu, lambda = lambda, prior_p_incl= prior_p_incl)
hyper_par <- true_par

e <- function(idx) { g <- rep(0, p); g[idx] <- 1; g }

states <- list(
  "(1,0,0,...)" = e(1),
  "(0,1,0,...)" = e(2),
  "(1,1,0,...)" = e(c(1, 2)),
  "(0,0,0,...)" = e(integer(0))
)

lp <- sapply(states, posterior_gamma_unnormalized, hyper_par = true_par)
lp                      # unnormalised log posteriors
lp - max(lp)            # log ratios relative to the best state
exp(lp - max(lp))       # unnormalised posterior ratios


n=10000

cost_matched <- FALSE    # CM: moved up from the plotting section — now applies to the whole run
# TRUE: TGS run for N/p iterations (same cost as N GS steps)
# FALSE: TGS run for the same number of iterations as GS
n_tgs   <- if (cost_matched) n / p else n    # CM: TGS chain length
seed_rf <- 1                                 # CM: was used below but never defined

MCMC <- GS_full(p = p, hyper_par = hyper_par, T = n*5)
MCMC_2 <- TGS_full(p = p, hyper_par = hyper_par, T = n_tgs)   # CM: T = n_tgs instead of n

gamma <- MCMC$gamma_all

#Inclusion probabilities
p_gamma <- MCMC$p_gamma_all


gamma_tgs <- MCMC_2$gamma_all
p_gamma_tgs <- MCMC_2$p_gamma_all

weights_tgs <- MCMC_2$sample_weights
weights_tgs <- weights_tgs / sum(weights_tgs)


# output_tgs <- resample_gamma(MCMC_2$gamma_all,  MCMC_2$p_gamma_all, MCMC_2$sample_weights, n_samples = n)
# gamma_tgs <- output_tgs$gamma
# 
# p_gamma_tgs <- output_tgs$p_gamma
 
k <- 10
df <- data.frame(
  var = factor(rep(paste0("X", 1:k), 3), levels = paste0("X", 1:k)),
  method = rep(c("Truth", "GS", "TGS"), each = k),
  pip = c(true_incl_probs[1:k], inclusion_prob_est_gs[1:k], inclusion_prob_est_tgs[1:k])
)
ggplot(df, aes(var, pip, fill = method)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  labs(x = NULL, y = "Posterior inclusion probability", fill = NULL) +
  theme_minimal(base_size = 12) + theme(legend.position = "top")

#Experiment

X_dat_gs  <- 2*gamma - 1
X_dat_tgs <- 2*gamma_tgs - 1

N_keep <- 2000
idx_gs  <- round(seq(1, nrow(X_dat_gs),  length.out = N_keep))
idx_tgs <- round(seq(1, nrow(X_dat_tgs), length.out = N_keep))

X_dat_gs       <- X_dat_gs[idx_gs, ]
flip_probs_gs  <- flip_probs_gs[idx_gs, ]

X_dat_tgs      <- X_dat_tgs[idx_tgs, ]
flip_probs_tgs <- flip_probs_tgs[idx_tgs, ]
weights_tgs    <- weights_tgs[idx_tgs] / sum(weights_tgs[idx_tgs])


gksd_gs_ko  <- GKSD_fast_hamming(X_dat_gs,  flip_probs_gs)     # N x N
gksd_tgs_ko <- GKSD_fast_hamming(X_dat_tgs, flip_probs_tgs)    # N_tgs x N_tgs, unweighted — weights applied at aggregation

p <- ncol(X_dat_gs)
M <- 400
r_samples <- rbinom(M, p, 2/p)                     # fixed once, shared across GS/TGS and all n


# Stein features for the linear (order 1) and linear + pairwise (order 2) kernels
Z1_gs  <- gibbs_cv(X_dat_gs,  flip_probs_gs,  p, poly_order = 1)   # N x p
Z1_tgs <- gibbs_cv(X_dat_tgs, flip_probs_tgs, p, poly_order = 1)
Z2_gs  <- gibbs_cv(X_dat_gs,  flip_probs_gs,  p, poly_order = 2)   # N x p(p+1)/2
Z2_tgs <- gibbs_cv(X_dat_tgs, flip_probs_tgs, p, poly_order = 2)

# squared discrepancy from features: sum of squared (weighted) means
disc2 <- function(Z, w = NULL) {
  if (is.null(w)) return(sum(colMeans(Z)^2))
  sum((colSums(w * Z) / sum(w))^2)
}


## ---- Full-chain values ----

                                                 # CM: same RF seed for GS and TGS
rf_gs_full  <- mean(rf_gksd(X_dat_gs,  flip_probs_gs,  r_samples = r_samples, M = M))

set.seed(seed_rf)
rf_tgs_full <- mean(rf_gksd(X_dat_tgs, flip_probs_tgs, r_samples = r_samples, M = M,
                            weights = weights_tgs / sum(weights_tgs)))

lin_gs_full   <- disc2(Z1_gs)
lin_tgs_full  <- disc2(Z1_tgs, weights_tgs)
quad_gs_full  <- disc2(Z2_gs)
quad_tgs_full <- disc2(Z2_tgs, weights_tgs)


## ---- Sweep over idx ----

N     <- nrow(X_dat_gs)
N_tgs <- nrow(X_dat_tgs)                                     # CM: = N/p when cost_matched
idx <- round(exp(seq(log(10), log(N), length.out = 10)))
K   <- length(idx)

rf_stat_gs  <- gksd_stats_gs  <- lin_stat_gs  <- quad_stat_gs  <- rep(NA, K)
rf_stat_tgs <- gksd_stats_tgs  <- lin_stat_tgs <- quad_stat_tgs <- rep(NA, K)

for (k in seq_len(K)) {
  n <- idx[k]
  
  # --- GS ---
  gksd_stats_gs[k] <- sum(gksd_gs_ko[1:n, 1:n]) / n^2
  
  set.seed(seed_rf)                                          # CM: match TGS
  rf_stat_gs[k] <- mean(rf_gksd(X_dat_gs[1:n, , drop = FALSE], flip_probs_gs[1:n, , drop = FALSE],
                                r_samples = r_samples, M = M))
  
  lin_stat_gs[k]  <- disc2(Z1_gs[1:n, , drop = FALSE])
  quad_stat_gs[k] <- disc2(Z2_gs[1:n, , drop = FALSE])
  
  # --- TGS (importance-weighted, weights renormalised over the prefix) ---
  if (n <= N_tgs) {                                          # CM: TGS chain only has N_tgs draws; beyond that stays NA
    w_n <- weights_tgs[1:n]
    
    gksd_stats_tgs[k] <- sum(gksd_tgs_ko[1:n, 1:n] * outer(w_n, w_n)) / sum(w_n)^2
    
    set.seed(seed_rf)
    rf_stat_tgs[k] <- mean(rf_gksd(X_dat_tgs[1:n, , drop = FALSE], flip_probs_tgs[1:n, , drop = FALSE],
                                   r_samples = r_samples, M = M, weights = w_n / sum(w_n)))
    
    lin_stat_tgs[k]  <- disc2(Z1_tgs[1:n, , drop = FALSE], w_n)
    quad_stat_tgs[k] <- disc2(Z2_tgs[1:n, , drop = FALSE], w_n)
    

 }
  
  cat("Computed n =", n, "\n")
}

# discrepancies on the norm scale (square roots of the squared statistics)
gksd_stats_gs <- sqrt(gksd_stats_gs);  gksd_stats_tgs <- sqrt(gksd_stats_tgs)
rf_stat_gs    <- sqrt(rf_stat_gs);     rf_stat_tgs    <- sqrt(rf_stat_tgs)
lin_stat_gs   <- sqrt(lin_stat_gs);    lin_stat_tgs   <- sqrt(lin_stat_tgs)
quad_stat_gs  <- sqrt(quad_stat_gs);   quad_stat_tgs  <- sqrt(quad_stat_tgs)


# CM: cost_matched is now set at the top of the script

gs_from <- 100
keep_gs <- idx >= gs_from                        # NEW
x_gs    <- idx[keep_gs] 

keep_tgs <- idx <= N_tgs                                              # CM: all TGS draws that exist
x_tgs    <- if (cost_matched) idx[keep_tgs] * p else idx[keep_tgs]    # TGS x-position in the GS vs TGS panels

## ---- Plots 1: GS vs TGS, one panel per metric (2 x 3) ----

plot_pair <- function(y_gs, y_tgs, ylab, main) {
  y_gs  <- y_gs[keep_gs] 
  y_tgs <- y_tgs[keep_tgs]
  plot(x_gs, y_gs, type = "b", pch = 16, col = "blue", log = "x",
       xlim = range(x_gs, x_tgs), ylim = c(0, max(y_gs, y_tgs, na.rm = TRUE)),
       xlab = if (cost_matched) "Number of samples (TGS: n x d)" else "Number of samples",
       ylab = ylab, main = main)
  lines(x_tgs, y_tgs, type = "b", pch = 17, col = "red")
  legend("topright", legend = c("GS", "TGS"), pch = c(16, 17), col = c("blue", "red"),
         lty = 1, cex = 0.7, pt.cex = 0.9)
}

par(mfrow = c(2, 3), mar = c(5.1, 4.1, 4.1, 2.1))
plot_pair(gksd_stats_gs,   gksd_stats_tgs,   "GKSD",               "GKSD")
plot_pair(rf_stat_gs,      rf_stat_tgs,      "RF-GKSD",            "RF-GKSD")
plot_pair(lin_stat_gs,     lin_stat_tgs,     "Linear GSD",         "Linear kernel")
plot_pair(quad_stat_gs,    quad_stat_tgs,    "Lin + pairwise GSD", "Linear + pairwise kernel")
par(mfrow = c(1, 1))

# ---- Plots 2: GS panel + TGS panel, each metric normalised to its maximum ----

cols <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100")
pchs <- c(16, 17, 15, 18)

plot_all <- function(x, stats, main) {
  norm <- sapply(stats, function(y) y / max(y, na.rm = TRUE))      # each metric scaled to max = 1
  plot(x, norm[, 1], type = "n", log = "x", ylim = c(0, 1),
       xlab = "Number of samples", ylab = "Metric / its maximum", main = main)
  for (j in seq_along(stats))
    lines(x, norm[, j], type = "b", pch = pchs[j], col = cols[j], lwd = 1.5)
}

stats_gs  <- list("GKSD" = gksd_stats_gs,  "RF-GKSD" = rf_stat_gs,  "Linear GSD" = lin_stat_gs,
                  "Lin + pairwise GSD" = quad_stat_gs)
stats_tgs <- list("GKSD" = gksd_stats_tgs, "RF-GKSD" = rf_stat_tgs, "Linear GSD" = lin_stat_tgs,
                  "Lin + pairwise GSD" = quad_stat_tgs)

# --- main figure: two panels, no legend ---
par(mfrow = c(1, 2), mar = c(5.1, 4.1, 4.1, 2.1))
plot_all(x_gs, lapply(stats_gs, function(y) y[keep_gs]),
         paste0("Gibbs sampler (n >= ", gs_from, ")"))
plot_all(idx[keep_tgs], lapply(stats_tgs, function(y) y[keep_tgs]),
         if (cost_matched) "Tempered Gibbs (N/p iterations)"
         else              "Tempered Gibbs (all)")
par(mfrow = c(1, 1))

# --- separate legend-only plot ---
par(mar = c(0, 0, 0, 0))
plot.new()
legend("center", legend = names(stats_gs), col = cols, pch = pchs, lty = 1, lwd = 1.5,
       cex = 1, pt.cex = 1.2, bty = "n")
par(mar = c(5.1, 4.1, 4.1, 2.1))
