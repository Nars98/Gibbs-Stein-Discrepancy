## Gelman-Rubin statistic

rhat <- function(x) {
  # x: matrix with chains in rows
  m <- nrow(x)
  n <- ncol(x)
  
  chain_means <- rowMeans(x)
  overall_mean <- mean(chain_means)
  
  # Between-chain variance (B)
  B <- n * var(chain_means)
  
  # Within-chain variance (W)
  W <- mean(apply(x, 1, var))
  
  # Marginal posterior variance estimate (var_hat+)
  var_hat <- ((n - 1) / n) * W + (1 / n) * B
  
  # Rhat
  Rhat <- sqrt(var_hat / W)
  return(Rhat)
}