## Gibbs (GS_full) and tempered Gibbs (TGS_full) samplers for BVS.

GS_full <- function(p, gamma_start = NULL,
                    T, burn_in = 0, thin = 1,
                    hyper_par = NULL) {

  if (is.null(gamma_start)) {
    gamma_start <- rep(0, p)
  }
  gamma <- gamma_start

  total_iters <- burn_in + T

  indices_sequence <- rep(NA, total_iters)
  gamma_all <- matrix(NA, nrow = total_iters, ncol = p)
  p_gamma_all <- matrix(NA, nrow = total_iters, ncol = p)

  for (t in 1:total_iters) {
    for (iter in 1:thin) {
      j <- sample.int(n = p, size = 1)
      fc_j <- single_full_cond(j = j, gamma = gamma, hyper_par = hyper_par)$fc_j

      prob=ifelse(gamma[j]==1,fc_j,1-fc_j)
      gamma[j] <-rbinom(1,1,prob)
    }

    gamma_all[t, ] <- gamma

    for (j in 1:p) {
      fc_j <- single_full_cond(j = j, gamma = gamma, hyper_par = hyper_par)$fc_j
      p_gamma_all[t, j] <- ifelse(gamma[j] == 1, fc_j, 1 - fc_j)
    }
  }

  return(list(
    indices_sequence = indices_sequence,
    gamma_all = gamma_all,
    p_gamma_all = p_gamma_all,
    final_gamma = gamma
  ))
}

TGS_full <- function(p, gamma_start = NULL,
                     T, burn_in = 0,
                     hyper_par = NULL) {

  if (is.null(gamma_start)) {
    gamma_start <- rep(0, p)
  }
  gamma <- gamma_start

  total_iters <- burn_in + T

  indices_sequence <- rep(NA, total_iters)
  gamma_all <- matrix(NA, nrow = total_iters, ncol = p)
  p_gamma_all <- matrix(NA, nrow = total_iters, ncol = p)
  sample_weights <- rep(NA, T)

  output_fc <- full_cond(gamma = gamma, hyper_par = hyper_par, stored = NULL)

  for (t in 1:total_iters) {
    if (any(output_fc$fc == 0)) {
      j <- sample(which(output_fc$fc == 0), size = 1)
    } else {
      j <- which(cumsum(1 / output_fc$fc) > runif(1) * sum(1 / output_fc$fc))[1]
    }

    gamma[j] <- 1 - gamma[j]
    indices_sequence[t] <- j

    output_fc <- full_cond(gamma = gamma, hyper_par = hyper_par, stored = output_fc$stored)

    p_safe <- pmax(output_fc$fc, .Machine$double.xmin)
    pi_vec <- 1 / (2*p_safe)
    Z_gamma <- mean(pi_vec)

    sample_weights[t] <- 1 / Z_gamma

    gamma_all[t, ] <- gamma
    p_gamma_all[t, ] <- ifelse(gamma == 1, output_fc$fc, 1 - output_fc$fc)
  }

  return(list(
    indices_sequence = indices_sequence,
    gamma_all = gamma_all,
    sample_weights = sample_weights,
    p_gamma_all = p_gamma_all,
    final_gamma = gamma
  ))
}
