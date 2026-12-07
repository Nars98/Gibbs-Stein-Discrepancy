## BVS experiment: GS vs TGS at matched cost, p = 10.
## Run from the repository root:  Rscript experiments/bvs/bvs_final.R <scenario>

source("setup.R")
source("experiments/bvs/bvs_model.R")
source("experiments/bvs/samplers.R")

out_dir <- file.path("experiments", "bvs", "results")

set.seed(3)
n_o <- 100
p <- 10
c <- 10^3
mu <- 1
epsilon <- 0.5
lambda <- 1
prior_p_incl <- 1/p

args <- commandArgs(trailingOnly = TRUE)
scenario <- if (length(args) >= 1) as.integer(args[1]) else 1
if (!scenario %in% 1:4) stop("scenario must be 1, 2, 3 or 4")
SNR <- 2

true_par <- simulate_data(n = n_o, p = p, c = c, SNR = SNR, scenario = scenario, mu = mu, lambda = lambda, prior_p_incl= prior_p_incl)

hyper_par <- true_par

states= generate_all_binary_vectors(p)
true_posterior_prob = posterior_gamma(true_par)

state_labels <- apply(
  states,
  1,
  paste,
  collapse = ""
)

states = (states+1)/2
true_incl_probs <- colSums(true_posterior_prob * states)
true_incl_probs

n=20000

MCMC <- GS_full(p = p, hyper_par = hyper_par, T = n)
MCMC_2 <- TGS_full(p = p, hyper_par = hyper_par, T = n)

gamma <- MCMC$gamma_all

p_gamma <- MCMC$p_gamma_all

gamma_tgs <- MCMC_2$gamma_all
p_gamma_tgs <- MCMC_2$p_gamma_all

weights_tgs <- MCMC_2$sample_weights
weights_tgs <- weights_tgs / sum(weights_tgs)

flip_probs_gs <- ifelse(
  gamma == 1,
  1 - p_gamma,
  p_gamma
) / ncol(gamma)

flip_probs_tgs <- ifelse(
  gamma_tgs == 1,
  1 - p_gamma_tgs,
  p_gamma_tgs
) / ncol(gamma_tgs)

pow2 <- 2^(0:(p-1))
states <- generate_all_binary_vectors(p)

gs_idx <- as.vector(gamma %*% pow2) + 1
counts_gs <- tabulate(gs_idx, nbins = 2^p)
estimated_probs_gs <- counts_gs / sum(counts_gs)

idx <- as.vector(gamma_tgs %*% pow2) + 1
sums <- rowsum(weights_tgs, group = idx)
estimated_probs_tgs <- numeric(2^p)
estimated_probs_tgs[as.integer(rownames(sums))] <- sums[, 1]

estimated_probs_gs <- estimated_probs_gs/sum(estimated_probs_gs)
estimated_probs_tgs <- estimated_probs_tgs/sum(estimated_probs_tgs)
inclusion_prob_est_gs = colMeans(gamma)
inclusion_prob_est_tgs = colSums(gamma_tgs*weights_tgs)

inclusion_prob_est_gs[1:10]
inclusion_prob_est_tgs[1:10]

n_cm <- floor(nrow(gamma) / p)
w_cm <- weights_tgs[1:n_cm] / sum(weights_tgs[1:n_cm])
inclusion_prob_est_tgs <- colSums(gamma_tgs[1:n_cm, , drop = FALSE] * w_cm)

var_labels <- sapply(seq_len(p), function(i) as.expression(bquote(gamma[.(i)])))

bar_x <- barplot(true_incl_probs, names.arg = var_labels, col = "grey90", border = "black",
                 ylim = c(0, 1), xlab = "Variable", ylab = "Inclusion probability",
                 main = "Inclusion probabilities: True  vs GS / TGS (N/d)")

bar_width <- diff(bar_x)[1]
jitter_amt <- bar_width * 0.15

points(bar_x - jitter_amt, inclusion_prob_est_gs,  pch = 17, col = "blue", cex = 1.3)
points(bar_x + jitter_amt, inclusion_prob_est_tgs, pch = 15, col = "red",  cex = 1.3)

legend("topright", legend = c("True", "GS", "TGS"),
       pch = c(15, 17, 15), pt.cex = c(2.2, 1.3, 1.3),
       col = c("grey80", "blue", "red"), bty = "n")
incl_table <- data.frame(
  Variable = sapply(seq_len(p), function(i) paste0("$\\gamma_", i, "$")),
  True     = true_incl_probs,
  GS       = inclusion_prob_est_gs,
  TGS      = inclusion_prob_est_tgs,
  GS_err   = inclusion_prob_est_gs  - true_incl_probs,
  TGS_err  = inclusion_prob_est_tgs - true_incl_probs
)

X_dat_gs  <- 2*gamma - 1
X_dat_tgs <- 2*gamma_tgs - 1

## Vectorised (default). The pairwise-loop versions below give the same N x N matrices;
## they scale as O(N^2 d^2) in R loops, so use them only for checking or with parallelisation.
gksd_gs_ko  <- GKSD_fast_hamming(X_dat_gs,  flip_probs_gs)
gksd_tgs_ko <- GKSD_fast_hamming(X_dat_tgs, flip_probs_tgs)

## GKSD (pairwise loop)
# gksd_gs_ko  <- GKSD(X_dat_gs,  flip_probs_gs,  b = 2/ncol(X_dat_gs))
# gksd_tgs_ko <- GKSD(X_dat_tgs, flip_probs_tgs, b = 2/ncol(X_dat_tgs))



p <- ncol(X_dat_gs)
M <- 400
r_samples <- rbinom(M, p, 2/p)

Z1_gs  <- gibbs_cv(X_dat_gs,  flip_probs_gs,  p, poly_order = 1)
Z1_tgs <- gibbs_cv(X_dat_tgs, flip_probs_tgs, p, poly_order = 1)
Z2_gs  <- gibbs_cv(X_dat_gs,  flip_probs_gs,  p, poly_order = 2)
Z2_tgs <- gibbs_cv(X_dat_tgs, flip_probs_tgs, p, poly_order = 2)

disc2 <- function(Z, w = NULL) {
  if (is.null(w)) return(sum(colMeans(Z)^2))
  sum((colSums(w * Z) / sum(w))^2)
}

rf_gs_full  <- mean(rf_gksd(X_dat_gs,  flip_probs_gs,  r_samples = r_samples, M = M))

rf_tgs_full <- mean(rf_gksd(X_dat_tgs, flip_probs_tgs, r_samples = r_samples, M = M,
                            weights = weights_tgs / sum(weights_tgs)))

lin_gs_full   <- disc2(Z1_gs)
lin_tgs_full  <- disc2(Z1_tgs, weights_tgs)
quad_gs_full  <- disc2(Z2_gs)
quad_tgs_full <- disc2(Z2_tgs, weights_tgs)

cost_matched <- TRUE

n_points <- 10
log_grid <- function(from, to, k) unique(round(exp(seq(log(from), log(to), length.out = k))))

N_gs  <- nrow(X_dat_gs)
N_tgs <- nrow(X_dat_tgs)

if (cost_matched) {
  M_max   <- min(N_tgs, floor(N_gs / p))
  idx_tgs <- log_grid(10, M_max, n_points)
  idx_gs  <- idx_tgs * p
} else {
  idx_tgs <- log_grid(10, N_tgs, n_points)
  idx_gs  <- log_grid(10 * p, N_gs, n_points)
}
K_gs  <- length(idx_gs)
K_tgs <- length(idx_tgs)

tv_stats_gs  <- rf_stat_gs  <- gksd_stats_gs  <- sqdist_stats_gs  <- lin_stat_gs  <- quad_stat_gs  <- rep(NA, K_gs)
tv_stats_tgs <- rf_stat_tgs <- gksd_stats_tgs <- sqdist_stats_tgs <- lin_stat_tgs <- quad_stat_tgs <- rep(NA, K_tgs)

for (k in seq_len(K_gs)) {
  n <- idx_gs[k]

  gksd_stats_gs[k] <- sum(gksd_gs_ko[1:n, 1:n]) / n^2

  rf_stat_gs[k] <- mean(rf_gksd(X_dat_gs[1:n, , drop = FALSE], flip_probs_gs[1:n, , drop = FALSE],
                                r_samples = r_samples, M = M))

  lin_stat_gs[k]  <- disc2(Z1_gs[1:n, , drop = FALSE])
  quad_stat_gs[k] <- disc2(Z2_gs[1:n, , drop = FALSE])

  emp_states <- apply(X_dat_gs[1:n, , drop = FALSE], 1, paste, collapse = "")
  emp_dist   <- table(factor(emp_states, levels = state_labels)) / n
  tv_stats_gs[k] <- tv_distance(emp_dist, true_posterior_prob)

  sqdist_stats_gs[k] <- square_distance(colMeans(gamma[1:n, , drop = FALSE]), true_incl_probs)

  cat("GS  computed n =", n, "\n")
}

for (k in seq_len(K_tgs)) {
  n   <- idx_tgs[k]
  w_n <- weights_tgs[1:n]

  gksd_stats_tgs[k] <- sum(gksd_tgs_ko[1:n, 1:n] * outer(w_n, w_n)) / sum(w_n)^2

  rf_stat_tgs[k] <- mean(rf_gksd(X_dat_tgs[1:n, , drop = FALSE], flip_probs_tgs[1:n, , drop = FALSE],
                                 r_samples = r_samples, M = M, weights = w_n / sum(w_n)))

  lin_stat_tgs[k]  <- disc2(Z1_tgs[1:n, , drop = FALSE], w_n)
  quad_stat_tgs[k] <- disc2(Z2_tgs[1:n, , drop = FALSE], w_n)

  emp_states <- apply(X_dat_tgs[1:n, , drop = FALSE], 1, paste, collapse = "")
  w_sum      <- tapply(w_n, factor(emp_states, levels = state_labels), sum)
  emp_dist   <- setNames(rep(0, length(state_labels)), state_labels)
  emp_dist[names(w_sum)[!is.na(w_sum)]] <- w_sum[!is.na(w_sum)]
  tv_stats_tgs[k] <- tv_distance(emp_dist / sum(w_n), true_posterior_prob)

  incl_tgs_n <- colSums(gamma_tgs[1:n, , drop = FALSE] * w_n) / sum(w_n)
  sqdist_stats_tgs[k] <- square_distance(incl_tgs_n, true_incl_probs)

  cat("TGS computed n =", n, "(cost", n * p, ")\n")
}

gksd_stats_gs <- sqrt(gksd_stats_gs);  gksd_stats_tgs <- sqrt(gksd_stats_tgs)
rf_stat_gs    <- sqrt(rf_stat_gs);     rf_stat_tgs    <- sqrt(rf_stat_tgs)
lin_stat_gs   <- sqrt(lin_stat_gs);    lin_stat_tgs   <- sqrt(lin_stat_tgs)
quad_stat_gs  <- sqrt(quad_stat_gs);   quad_stat_tgs  <- sqrt(quad_stat_tgs)
sqdist_stats_gs <- sqrt(sqdist_stats_gs); sqdist_stats_tgs <- sqrt(sqdist_stats_tgs)

x_gs  <- idx_gs
x_tgs <- idx_tgs * p

plot_pair <- function(y_gs, y_tgs, ylab, main) {
  plot(x_gs, y_gs, type = "b", pch = 16, col = "blue", log = "x",
       xlim = range(x_gs, x_tgs), ylim = c(0, max(y_gs, y_tgs, na.rm = TRUE)),
       xlab = "Cost (GS steps; TGS: n x p)", ylab = ylab, main = main)
  lines(x_tgs, y_tgs, type = "b", pch = 17, col = "red")
}

par(mfrow = c(2, 3))
plot_pair(gksd_stats_gs,   gksd_stats_tgs,   "GKSD",               "GKSD")
plot_pair(rf_stat_gs,      rf_stat_tgs,      "RF-GKSD",            "RF-GKSD")
plot_pair(lin_stat_gs,     lin_stat_tgs,     "Linear GSD",         "Linear kernel")
plot_pair(quad_stat_gs,    quad_stat_tgs,    "Lin + pairwise GSD", "Linear + pairwise kernel")
plot_pair(tv_stats_gs,     tv_stats_tgs,     "TV distance",        "TV distance")
plot_pair(sqdist_stats_gs, sqdist_stats_tgs, "PIP distance",       "PIP distance")
par(mfrow = c(1, 1))

cols <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#008300", "#e87ba4")
pchs <- c(16, 17, 15, 18, 1, 2)

plot_all <- function(x, stats, main, xlab) {
  norm <- sapply(stats, function(y) y / max(y, na.rm = TRUE))
  plot(x, norm[, 1], type = "n", log = "x", ylim = c(0, 1),
       xlab = xlab, ylab = "Metric / its maximum", main = main)
  for (j in seq_along(stats))
    lines(x, norm[, j], type = "b", pch = pchs[j], col = cols[j], lwd = 1.5)
}

stats_gs  <- list("GKSD" = gksd_stats_gs,  "RF-GKSD" = rf_stat_gs,  "Linear GSD" = lin_stat_gs,
                  "Lin + pairwise GSD" = quad_stat_gs,  "TV distance" = tv_stats_gs,
                  "PIP distance" = sqdist_stats_gs)
stats_tgs <- list("GKSD" = gksd_stats_tgs, "RF-GKSD" = rf_stat_tgs, "Linear GSD" = lin_stat_tgs,
                  "Lin + pairwise GSD" = quad_stat_tgs, "TV distance" = tv_stats_tgs,
                  "PIP distance" = sqdist_stats_tgs)

bvs_curves <- rbind(
  data.frame(Sampler = "GS",  Samples = idx_gs,  Cost = x_gs,  as.data.frame(stats_gs,  check.names = FALSE), check.names = FALSE),
  data.frame(Sampler = "TGS", Samples = idx_tgs, Cost = x_tgs, as.data.frame(stats_tgs, check.names = FALSE), check.names = FALSE)
)
write.csv(bvs_curves, file.path(out_dir, paste0("bvs_curves_scenario_", scenario, ".csv")), row.names = FALSE)

par(mfrow = c(1, 2))
plot_all(idx_gs,  stats_gs,  "Gibbs sampler",  "Number of samples")
plot_all(idx_tgs, stats_tgs,
         if (cost_matched) "Tempered Gibbs (cost-matched)" else "Tempered Gibbs (all)",
         "Number of samples")
par(mfrow = c(1, 1))

par(mar = c(0, 0, 0, 0))
plot.new()
legend("center", legend = names(stats_gs), col = cols, pch = pchs, lty = 1, lwd = 1.5,
       cex = 1, pt.cex = 1.2, bty = "n")
par(mfrow = c(1, 1), mar = c(5.1, 4.1, 4.1, 2.1), oma = c(0, 0, 0, 0))

metric_names <- c("GKSD", "RF-GKSD", "Linear GSD", "Lin + pairwise GSD",
                  "TV distance", "PIP distance")

fmt <- function(v) ifelse(is.na(v), "--", formatC(v, format = "e", digits = 2))
big <- function(v) format(v, big.mark = ",", trim = TRUE)

make_rows <- function(sampler, stats, n_lab) {
  K <- length(n_lab)
  out <- character(K)
  for (k in seq_len(K)) {
    vals  <- sapply(stats, function(y) y[k])
    first <- if (k == 1) sprintf("\\multirow{%d}{*}{%s}", K, sampler) else ""
    out[k] <- paste0(first, " & ", n_lab[k], " & ",
                     paste(fmt(vals), collapse = " & "), " \\\\")
  }
  out
}

n_gs  <- big(idx_gs)
n_tgs <- paste0(big(idx_tgs), " (", big(idx_tgs * p), ")")

tex <- c(
  "\\begin{table}[ht]",
  "\\centering",
  "\\caption{Discrepancies across different scenarios. For TGS, the bracketed value is $np$, the equivalent number of GS steps.}",
  "\\label{tab:discrepancies}",
  "\\resizebox{\\textwidth}{!}{%",
  paste0("\\begin{tabular}{ll", strrep("c", length(metric_names)), "}"),
  "\\toprule",
  paste0("Sampler & $n$ & ", paste(metric_names, collapse = " & "), " \\\\"),
  "\\midrule",
  make_rows("GS",  stats_gs,  n_gs),
  "\\midrule",
  make_rows("TGS", stats_tgs, n_tgs),
  "\\bottomrule",
  "\\end{tabular}}",
  "\\end{table}"
)

writeLines(tex, file.path(out_dir, paste0("discrepancy_table_scenario_", scenario, ".tex")))
cat(tex, sep = "\n")

if (cost_matched) {
  ratios <- sapply(seq_along(stats_gs), function(j) stats_tgs[[j]] / stats_gs[[j]])
  colnames(ratios) <- names(stats_gs)
  rownames(ratios) <- big(idx_gs)
  print(round(ratios, 2))
}
