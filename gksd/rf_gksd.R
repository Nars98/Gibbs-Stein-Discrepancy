## Random-feature GKSD with Walsh features W_S(x) = prod_{i in S} x_i.
## Each draw r in r_samples uses one random subset S with |S| = r.
## Returns the per-draw statistics; mean() is unbiased for GKSD^2 when r ~ Bin(d, b).

rf_gksd <- function(X, cond_probs, r_samples, M = length(r_samples), weights = NULL) {
  
  n <- nrow(X); d <- ncol(X)
  if (is.null(weights)) weights <- rep(1/n, n)
  stats <- numeric(M)
  for (m in seq_len(M)) {
    r <- r_samples[m]
    if (r == 0) next
    
    S  <- sort(sample.int(d, r))
    Xs <- X[, S, drop = FALSE]
    Qs <- cond_probs[, S, drop = FALSE]
    
    Wcol  <- apply(Xs, 1, prod)
    psi_S <- Wcol * (-2 * rowSums(Qs))      # (P - I) W_S(x_i)
    stats[m] <- sum(weights * psi_S)^2
  }
  
  stats
}
