## Exploratory: assess GS / TGS samples against the tempered target pi_T ∝ pi * Z
## (dropped from the paper for now).
## Not standalone: run experiments/bvs/bvs_final.R first in the same session,
## then  source("experiments/bvs/tempered_target.R")

TGS_posterior_conditional <- function(gamma, p_gamma, Z, hyper_par){
  p <- length(gamma)
  
  f <- ifelse(gamma == 1, p_gamma, 1 - p_gamma)
  
  p_gamma_newtgs <- rep(NaN, p)
  
  for (i in 1:p){
    gamma_flipi <- gamma
    gamma_flipi[i] <- 1-gamma[i]
    
    fc <- full_cond(gamma_flipi,hyper_par)$fc
    Z_flipped <- mean(1/(2*fc))
    
    p_gamma_newtgs[i] <- f[i] * Z/(f[i] * Z + (1-f[i]) * Z_flipped)
  }
  
  return(p_gamma_newtgs)
}

reweight_to_TGS <- function(gamma_all, p_gamma_all, log_Z_source = NULL, hyper_par = NULL) {
  
  p <- ncol(gamma_all)
  
  # full conditional of the CURRENT value (0/1 coding)
  f <- ifelse(gamma_all == 1, p_gamma_all, 1 - p_gamma_all)
  
  # log Z(gamma) = log( mean_j 1/(2 f_j) ), computed stably
  a <- -log(f)
  m <- apply(a, 1, max)
  log_Z <- m + log(rowSums(exp(a - m))) - log(2 * p)
  
  logw <- if (is.null(log_Z_source)) log_Z else log_Z - log_Z_source
  w <- exp(logw - max(logw)); w <- w / sum(w)
  
  if (is.null(hyper_par)){
    p_gamma_new = p_gamma_all
  } else {
    p_gamma_new <- t(sapply(seq_len(nrow(gamma_all)), function(t) {
      p_cur <- TGS_posterior_conditional(gamma_all[t, ], p_gamma_all[t, ], exp(log_Z[t]), hyper_par)
      ifelse(gamma_all[t, ] == 1, p_cur, 1 - p_cur)          # pi_T(gamma_j = 1 | rest)
    }))
  }
  
  list(weights = w,
       p_gamma_new  = p_gamma_new, # inclusion freq. under f * Z
       Z   = exp(log_Z))
}

# n = 10000
# 
# MCMC   <- GS_full(p = p, hyper_par = hyper_par, T = n)
# MCMC_2 <- TGS_full(p = p, hyper_par = hyper_par, T = n)

# gamma       <- MCMC$gamma_all
# p_gamma     <- MCMC$p_gamma_all
# gamma_tgs   <- MCMC_2$gamma_all
# p_gamma_tgs <- MCMC_2$p_gamma_all
# 
# ## CHANGED: tempered conditionals for both chains; Gibbs weights w ∝ Z map pi -> pi_T
# rw_gs  <- reweight_to_TGS(gamma,     p_gamma,     hyper_par = hyper_par)
# rw_tgs <- reweight_to_TGS(gamma_tgs, p_gamma_tgs, hyper_par = hyper_par)   # only p_gamma_new used

## ---- burn-in (cost-matched: 1,000 GS steps = 100 TGS iterations) ----
burn_gs  <- 10
burn_tgs <- burn_gs / p

keep_gs_b  <- (burn_gs  + 1):nrow(MCMC$gamma_all)
keep_tgs_b <- (burn_tgs + 1):nrow(MCMC_2$gamma_all)

gamma       <- MCMC$gamma_all[keep_gs_b, , drop = FALSE]
p_gamma     <- MCMC$p_gamma_all[keep_gs_b, , drop = FALSE]
gamma_tgs   <- MCMC_2$gamma_all[keep_tgs_b, , drop = FALSE]
p_gamma_tgs <- MCMC_2$p_gamma_all[keep_tgs_b, , drop = FALSE]

## TGS -> pi weights: subset to match, then renormalise
weights_tgs <- MCMC_2$sample_weights[keep_tgs_b]
weights_tgs <- weights_tgs / sum(weights_tgs)

X_dat_gs_postTGS  <- 2*gamma - 1
X_dat_tgs_postTGS <- 2*gamma_tgs - 1
N     <- nrow(X_dat_gs_postTGS)
n_tgs <- floor(N / p)

## Tempered conditionals for both chains; Gibbs weights w ∝ Z map pi -> pi_T
rw_gs  <- reweight_to_TGS(gamma,     p_gamma,     hyper_par = hyper_par)
rw_tgs <- reweight_to_TGS(gamma_tgs, p_gamma_tgs, hyper_par = hyper_par)   # only p_gamma_new used

w_gs <- rw_gs$weights                         # Gibbs -> pi_T importance weights
## TGS: no weights (chain already targets pi_T)

## CHANGED: flip probs from the TEMPERED conditionals
flip_probs_gs_postTGS <- ifelse(gamma == 1, 1 - rw_gs$p_gamma_new, rw_gs$p_gamma_new) / ncol(gamma)
flip_probs_tgs_postTGS <- ifelse(gamma_tgs == 1, 1 - rw_tgs$p_gamma_new, rw_tgs$p_gamma_new) / ncol(gamma_tgs)

## FIX: stop if rows ever disagree (instead of silently recycling)
stopifnot(nrow(X_dat_gs_postTGS)  == nrow(flip_probs_gs_postTGS),
          nrow(X_dat_tgs_postTGS) == nrow(flip_probs_tgs_postTGS),
          length(w_gs)            == N)

## CHANGED: true TGS posterior pi_T ∝ pi * Z on the enumerated states
state_pm  <- t(sapply(regmatches(state_labels, gregexpr("-?1", state_labels)), as.numeric))
state_01  <- (state_pm + 1) / 2
Z_states  <- apply(state_01, 1, function(g) {
  fc <- pmax(full_cond(g, hyper_par)$fc, .Machine$double.xmin); mean(1 / (2 * fc))
})
true_posterior_prob_T <- true_posterior_prob * Z_states
true_posterior_prob_T <- true_posterior_prob_T / sum(true_posterior_prob_T)
true_incl_probs_T     <- colSums(state_01 * as.numeric(true_posterior_prob_T))


#Experiment

gksd_gs_ko_postTGS  <- GKSD_fast_hamming(X_dat_gs_postTGS,  flip_probs_gs_postTGS)     # N x N, unweighted — weights applied at aggregation


gksd_tgs_ko_postTGS <- GKSD_fast_hamming(X_dat_tgs_postTGS[1:n_tgs, ], flip_probs_tgs_postTGS[1:n_tgs, ])
#gksd_tgs_ko_postTGS <- GKSD_fast_hamming(X_dat_tgs_postTGS, flip_probs_tgs_postTGS)    # N x N

M <- 400
r_samples <- rbinom(M, p, 2/p)

Z1_gs_postTGS  <- gibbs_cv(X_dat_gs_postTGS,  flip_probs_gs_postTGS,  p, poly_order = 1)
Z1_tgs_postTGS <- gibbs_cv(X_dat_tgs_postTGS, flip_probs_tgs_postTGS, p, poly_order = 1)
Z2_gs_postTGS  <- gibbs_cv(X_dat_gs_postTGS,  flip_probs_gs_postTGS,  p, poly_order = 2)
Z2_tgs_postTGS <- gibbs_cv(X_dat_tgs_postTGS, flip_probs_tgs_postTGS, p, poly_order = 2)

disc2 <- function(Z, w = NULL) {
  if (is.null(w)) return(sum(colMeans(Z)^2))
  sum((colSums(w * Z) / sum(w))^2)
}


## ---- Full-chain values ----   ## CHANGED: GS weighted, TGS unweighted

rf_gs_full_postTGS  <- mean(rf_gksd(X_dat_gs_postTGS,  flip_probs_gs_postTGS,  r_samples = r_samples, M = M,
                                    weights = w_gs / sum(w_gs)))
rf_tgs_full_postTGS <- mean(rf_gksd(X_dat_tgs_postTGS, flip_probs_tgs_postTGS, r_samples = r_samples, M = M))

lin_gs_full_postTGS   <- disc2(Z1_gs_postTGS, w_gs)
lin_tgs_full_postTGS  <- disc2(Z1_tgs_postTGS)
quad_gs_full_postTGS  <- disc2(Z2_gs_postTGS, w_gs)
quad_tgs_full_postTGS <- disc2(Z2_tgs_postTGS)


## ---- Sweep over idx ----

N   <- nrow(X_dat_gs_postTGS)
idx <- round(exp(seq(log(10), log(N), length.out = 10)))
K   <- length(idx)

tv_stats_gs_postTGS  <- rf_stat_gs_postTGS  <- gksd_stats_gs_postTGS  <- sqdist_stats_gs_postTGS  <- lin_stat_gs_postTGS  <- quad_stat_gs_postTGS  <- rep(NA, K)
tv_stats_tgs_postTGS <- rf_stat_tgs_postTGS <- gksd_stats_tgs_postTGS <- sqdist_stats_tgs_postTGS <- lin_stat_tgs_postTGS <- quad_stat_tgs_postTGS <- rep(NA, K)

for (k in seq_len(K)) {
  n <- idx[k]
  
  # --- GS (importance-weighted to pi_T, weights renormalised over the prefix) ---   ## CHANGED
  w_n <- w_gs[1:n]
  
  gksd_stats_gs_postTGS[k] <- sum(gksd_gs_ko_postTGS[1:n, 1:n] * outer(w_n, w_n)) / sum(w_n)^2
  
  rf_stat_gs_postTGS[k] <- mean(rf_gksd(X_dat_gs_postTGS[1:n, , drop = FALSE], flip_probs_gs_postTGS[1:n, , drop = FALSE],
                                        r_samples = r_samples, M = M, weights = w_n / sum(w_n)))
  
  lin_stat_gs_postTGS[k]  <- disc2(Z1_gs_postTGS[1:n, , drop = FALSE], w_n)
  quad_stat_gs_postTGS[k] <- disc2(Z2_gs_postTGS[1:n, , drop = FALSE], w_n)
  
  emp_states <- apply(X_dat_gs[1:n, , drop = FALSE], 1, paste, collapse = "")
  w_sum      <- tapply(w_n, factor(emp_states, levels = state_labels), sum)
  emp_dist   <- setNames(rep(0, length(state_labels)), state_labels)
  emp_dist[names(w_sum)[!is.na(w_sum)]] <- w_sum[!is.na(w_sum)]
  tv_stats_gs_postTGS[k] <- tv_distance(emp_dist / sum(w_n), true_posterior_prob_T)
  
  incl_gs_n <- colSums(gamma[1:n, , drop = FALSE] * w_n) / sum(w_n)
  sqdist_stats_gs_postTGS[k] <- square_distance(incl_gs_n, true_incl_probs_T)
  
  # --- TGS (unweighted: chain targets pi_T) ---   ## CHANGED
  if (n <= n_tgs) gksd_stats_tgs_postTGS[k] <- sum(gksd_tgs_ko_postTGS[1:n, 1:n]) / n^2
  
  rf_stat_tgs_postTGS[k] <- mean(rf_gksd(X_dat_tgs_postTGS[1:n, , drop = FALSE], flip_probs_tgs_postTGS[1:n, , drop = FALSE],
                                         r_samples = r_samples, M = M))
  
  lin_stat_tgs_postTGS[k]  <- disc2(Z1_tgs_postTGS[1:n, , drop = FALSE])
  quad_stat_tgs_postTGS[k] <- disc2(Z2_tgs_postTGS[1:n, , drop = FALSE])
  
  emp_states <- apply(X_dat_tgs[1:n, , drop = FALSE], 1, paste, collapse = "")
  emp_dist   <- table(factor(emp_states, levels = state_labels)) / n
  tv_stats_tgs_postTGS[k] <- tv_distance(emp_dist, true_posterior_prob_T)
  
  sqdist_stats_tgs_postTGS[k] <- square_distance(colMeans(gamma_tgs[1:n, , drop = FALSE]), true_incl_probs_T)
  
  cat("Computed n =", n, "\n")
}

gksd_stats_gs_postTGS <- sqrt(gksd_stats_gs_postTGS);  gksd_stats_tgs_postTGS <- sqrt(gksd_stats_tgs_postTGS)
rf_stat_gs_postTGS    <- sqrt(rf_stat_gs_postTGS);     rf_stat_tgs_postTGS    <- sqrt(rf_stat_tgs_postTGS)
lin_stat_gs_postTGS   <- sqrt(lin_stat_gs_postTGS);    lin_stat_tgs_postTGS   <- sqrt(lin_stat_tgs_postTGS)
quad_stat_gs_postTGS  <- sqrt(quad_stat_gs_postTGS);   quad_stat_tgs_postTGS  <- sqrt(quad_stat_tgs_postTGS)
sqdist_stats_gs_postTGS <- sqrt(sqdist_stats_gs_postTGS); sqdist_stats_tgs_postTGS <- sqrt(sqdist_stats_tgs_postTGS)

cost_matched <- TRUE    # TRUE: TGS only up to N/p iterations (same cost as N GS steps)
# FALSE: all TGS iterations

gs_from <- 100
keep_gs <- idx >= gs_from                        # NEW
x_gs    <- idx[keep_gs] 

keep_tgs <- if (cost_matched) idx <= N / p else rep(TRUE, length(idx))
x_tgs    <- if (cost_matched) idx[keep_tgs] * p else idx     # TGS x-position in the GS vs TGS panels

## ---- Plots 1: GS vs TGS, one panel per metric (2 x 3) ----

plot_pair <- function(y_gs, y_tgs, ylab, main) {
  y_gs  <- y_gs[keep_gs] 
  y_tgs <- y_tgs[keep_tgs]
  plot(x_gs, y_gs, type = "b", pch = 16, col = "blue", log = "x",
       xlim = range(x_gs, x_tgs), ylim = c(0, max(y_gs, y_tgs, na.rm = TRUE)),
       xlab = if (cost_matched) "Number of samples (TGS: n x d)" else "Number of samples",
       ylab = ylab, main = main)
  lines(x_tgs, y_tgs, type = "b", pch = 17, col = "red")
  #legend("topright", legend = c("GS", "TGS"), pch = c(16, 17), col = c("blue", "red"),
  #lty = 1, cex = 0.7, pt.cex = 0.9)
}

par(mfrow = c(2, 3))
plot_pair(gksd_stats_gs_postTGS,   gksd_stats_tgs_postTGS,   "GKSD",               "GKSD")
plot_pair(rf_stat_gs_postTGS,      rf_stat_tgs_postTGS,      "RF-GKSD",            "RF-GKSD")
plot_pair(lin_stat_gs_postTGS,     lin_stat_tgs_postTGS,     "Linear GSD",         "Linear kernel")
plot_pair(quad_stat_gs_postTGS,    quad_stat_tgs_postTGS,    "Lin + pairwise GSD", "Linear + pairwise kernel")
plot_pair(tv_stats_gs_postTGS,     tv_stats_tgs_postTGS,     "TV distance",        "TV distance")
plot_pair(sqdist_stats_gs_postTGS, sqdist_stats_tgs_postTGS, "PIP distance",       "PIP distance")
par(mfrow = c(1, 1))

# ---- Plots 2: GS panel + TGS panel, each metric normalised to its maximum ----

cols <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#008300", "#e87ba4")
pchs <- c(16, 17, 15, 18, 1, 2)

plot_all <- function(x, stats, main) {
  norm <- sapply(stats, function(y) y / max(y, na.rm = TRUE))      # each metric scaled to max = 1
  plot(x, norm[, 1], type = "n", log = "x", ylim = c(0, 1),
       xlab = "Number of samples", ylab = "Metric / its maximum", main = main)
  for (j in seq_along(stats))
    lines(x, norm[, j], type = "b", pch = pchs[j], col = cols[j], lwd = 1.5)
}

stats_gs  <- list("GKSD" = gksd_stats_gs_postTGS,  "RF-GKSD" = rf_stat_gs_postTGS,  "Linear GSD" = lin_stat_gs_postTGS,
                  "Lin + pairwise GSD" = quad_stat_gs_postTGS,  "TV distance" = tv_stats_gs_postTGS,
                  "PIP distance" = sqdist_stats_gs_postTGS)
stats_tgs <- list("GKSD" = gksd_stats_tgs_postTGS, "RF-GKSD" = rf_stat_tgs_postTGS, "Linear GSD" = lin_stat_tgs_postTGS,
                  "Lin + pairwise GSD" = quad_stat_tgs_postTGS, "TV distance" = tv_stats_tgs_postTGS,
                  "PIP distance" = sqdist_stats_tgs_postTGS)

# --- main figure: two panels, no legend ---
par(mfrow = c(1, 2))
plot_all(x_gs, lapply(stats_gs, function(y) y[keep_gs]),
         paste0("Gibbs sampler (n >= ", gs_from, ")"))
plot_all(idx[keep_tgs], lapply(stats_tgs, function(y) y[keep_tgs]),
         if (cost_matched) "Tempered Gibbs (first N/p)"
         else              "Tempered Gibbs (all)")
par(mfrow = c(1, 1))

# --- separate legend-only plot ---
par(mar = c(0, 0, 0, 0))
plot.new()
legend("center", legend = names(stats_gs), col = cols, pch = pchs, lty = 1, lwd = 1.5,
       cex = 1, pt.cex = 1.2, bty = "n")
par(mar = c(5.1, 4.1, 4.1, 2.1))

## ---- Plot 3: ESS (separate) ----

ess_gibbs_postTGS <- sapply(idx, function(n) { w <- w_gs[1:n]; sum(w)^2 / sum(w^2) })
ess_tgs_postTGS   <- idx                                   # TGS unweighted: IS-ESS = n

y_gs  <- ess_gibbs_postTGS[keep_gs]
y_tgs <- ess_tgs_postTGS[keep_tgs]

plot(x_gs, y_gs, type = "b", pch = 16, col = "blue", log = "xy",
     xlim = range(x_gs, x_tgs), ylim = range(y_gs, y_tgs),
     xlab = if (cost_matched) "Number of samples (TGS: n x d)" else "Number of samples",
     ylab = "Effective sample size", main = "ESS (importance weights)")
lines(x_tgs, y_tgs, type = "b", pch = 17, col = "red")
legend("topleft", legend = c("GS (reweighted to TGS posterior)", "TGS"),
       pch = c(16, 17), col = c("blue", "red"), lty = 1, bty = "n", cex = 0.8)

## V- vs U-statistic check for (weighted) GKSD
##   V    = w'Kw / (sum w)^2                     (what you have been plotting, squared)
##   diag = sum w^2 K_ii / (sum w)^2  ~  mean K_ii / ESS   (the degeneracy term)
##   U    = (w'Kw - sum w^2 K_ii) / ((sum w)^2 - sum w^2)  (diagonal removed)
# ustat_check <- function(K, w = NULL, idx) {
#   out <- t(sapply(idx[idx <= nrow(K)], function(n) {
#     Kn <- K[1:n, 1:n]
#     wn <- if (is.null(w)) rep(1, n) else w[1:n]
#     S  <- sum(wn); S2 <- sum(wn^2)
#     q  <- drop(crossprod(wn, Kn %*% wn))
#     d  <- sum(wn^2 * diag(Kn))
#     c(n = n, ess = S^2 / S2, V = q / S^2, diag = d / S^2, U = (q - d) / (S^2 - S2))
#   }))
#   out <- as.data.frame(out)
#   out$diag_frac <- out$diag / out$V          # share of V coming from the diagonal
#   out$gksd_V <- sqrt(out$V)
#   out$gksd_U <- sqrt(pmax(out$U, 0))         # U can be slightly negative
#   out
# }
# 
# ## Gibbs: tempered target (weighted) vs posterior (unweighted)
# chk_gs_T <- ustat_check(gksd_gs_ko_postTGS, w_gs, idx)
# chk_gs_0 <- ustat_check(gksd_gs_ko,         NULL, idx)
# 
# ## TGS: tempered target (unweighted, up to N/p) vs posterior (weighted)
# chk_tgs_T <- ustat_check(gksd_tgs_ko_postTGS, NULL,        idx)
# chk_tgs_0 <- ustat_check(gksd_tgs_ko,         weights_tgs, idx)
# 
# round(chk_gs_T, 4)
# 
# ## does the hard-case gap survive?
# data.frame(n     = chk_gs_T$n,
#            gap_V = chk_gs_T$gksd_V / chk_gs_0$gksd_V,
#            gap_U = chk_gs_T$gksd_U / chk_gs_0$gksd_U,  
#            ess   = chk_gs_T$ess)

