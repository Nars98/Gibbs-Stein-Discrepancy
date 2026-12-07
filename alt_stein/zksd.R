## Zanella-type KSD with g(t) = sqrt(t) and exponential Hamming kernel rho^H, rho = 1 - 2b, for the Ising model
## (params = list(J, h, beta)). b = NULL gives rho = exp(-1/d), i.e. exp(-H/d).
## ZKSD() (pairwise loop) and ZKSD_fast() (vectorised) return the same N x N kernel matrix.

k_hamming_exp <- function(x, y, b = NULL) {
  d <- length(x)
  H <- sum(x != y)
  if (is.null(b)) exp(-(1 / d) * H) else (1 - 2 * b)^H
}

g_balance <- function(x) {
  sqrt(x)
}

neighbourhood <- function(x) {
  p <- length(x)
  neighbours <- matrix(NA_real_, p, p)
  for (j in seq_len(p)) {
    x_n <- x
    x_n[j] <- -x_n[j]
    neighbours[j, ] <- x_n
  }
  neighbours
}

K_Z <- function(x, y, params, cache, b = NULL) {
  J <- params$J
  h <- params$h
  beta <- params$beta
  delta_x <- neighbourhood(x)
  delta_y <- neighbourhood(y)
  log_px <- log_unnormalised(x, J, h, beta, cache)
  log_py <- log_unnormalised(y, J, h, beta, cache)
  ratio1 <- apply(delta_x, 1, function(z) {
    exp(log_unnormalised(z, J, h, beta, cache) - log_px)
  })
  ratio2 <- apply(delta_y, 1, function(z) {
    exp(log_unnormalised(z, J, h, beta, cache) - log_py)
  })
  k_val <- 0
  for (i in seq_len(nrow(delta_x))) {
    for (j in seq_len(nrow(delta_y))) {
      k_val <- k_val +
        g_balance(ratio1[i]) * g_balance(ratio2[j]) *
        (
          k_hamming_exp(delta_x[i, ], delta_y[j, ], b) -
            k_hamming_exp(delta_x[i, ], y, b) -
            k_hamming_exp(x, delta_y[j, ], b) +
            k_hamming_exp(x, y, b)
        )
    }
  }
  k_val
}

ZKSD <- function(X, params, cache, b = NULL) {
  N <- nrow(X)
  zksd_matrix <- matrix(0, N, N)
  for (k in seq_len(N)) {
    for (j in k:N) {
      zksd_matrix[k, j] <- K_Z(
        X[k, ],
        X[j, ],
        params,
        cache,
        b
      )
      if (k != j) {
        zksd_matrix[j, k] <- zksd_matrix[k, j]
      }
    }
  }
  zksd_matrix
}

ising_log_unnormalised_rows <- function(X, J, h, beta = 1) {
  beta * (0.5 * rowSums((X %*% J) * X) + as.vector(X %*% h))
}

ising_flip_ratios <- function(X, J, h, beta = 1) {
  lp <- ising_log_unnormalised_rows(X, J, h, beta)
  R  <- matrix(0, nrow(X), ncol(X))
  for (i in seq_len(ncol(X))) {
    Xf <- X
    Xf[, i] <- -Xf[, i]
    R[, i] <- exp(ising_log_unnormalised_rows(Xf, J, h, beta) - lp)
  }
  R
}

ZKSD_fast <- function(X, params, b = NULL) {
  N <- nrow(X); d <- ncol(X)
  rho <- if (is.null(b)) exp(-1 / d) else 1 - 2 * b
  c0 <- (rho + 1 / rho) / 2;      c1 <- (rho - 1 / rho) / 2
  C0 <- (rho^2 + rho^-2) / 2;     C1 <- (rho^2 - rho^-2) / 2

  A  <- g_balance(ising_flip_ratios(X, params$J, params$h, params$beta))
  AX <- A * X

  XX <- tcrossprod(X)
  Tm <- (c0 - 1) * rowSums(A) + c1 * tcrossprod(AX, X)
  K  <- Tm * t(Tm)
  rm(Tm)
  K  <- K + (1 - C0) * tcrossprod(A) - C1 * tcrossprod(AX)
  K  <- K * rho^((d - XX) / 2)
  K
}
