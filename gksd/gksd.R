## GKSD with the Hamming kernel k(x, y) = rho^H(x, y), rho = 1 - 2b, on {-1,+1}^d.
## GKSD() (pairwise loop) and GKSD_fast_hamming() (vectorised) return the same N x N Stein kernel matrix.

k_hamming <- function(x, y, b = NULL) {
  d <- length(x)
  if (is.null(b)) b <- 2/d

  H <- sum(1 - x * y) / 2

  rho <- 1 - 2*b
  lambda <- -1 / log(rho)

  exp(-H / lambda)
}

flip_i <- function(x,i){
   x[i] = -x[i]
   return(x)
}

K_G <- function(x,y,cond_x,cond_y,b = NULL){
  x_prob <- 1- sum(cond_x)
  y_prob <- 1- sum(cond_y)

  d = length(x)

  k_x <- sum(
    sapply(1:d,function(i) k_hamming(y,flip_i(x,i),b)*cond_x[i])
  ) + k_hamming(x, y, b)*x_prob

  k_y <- sum(
    sapply(1:d,function(i) k_hamming(x,flip_i(y,i),b)*cond_y[i])
    ) + k_hamming(x, y, b)*y_prob

  D <- outer(1:d,
             1:d,
              Vectorize(function(i,j){
                k_hamming(flip_i(x,i),flip_i(y,j),b)*cond_x[i]*cond_y[j]
              }))

  flip_x_stay_y <-sapply(1:d, function(i){
                            k_hamming(flip_i(x, i), y, b)*cond_x[i]})* y_prob
  stay_x_flip_y <-sapply(1:d, function(j) {
                            k_hamming(x, flip_i(y, j), b) * cond_y[j]}) *x_prob

  stay_x_stay_y <- k_hamming(x, y, b) * x_prob * y_prob

  k_xy <- sum(D) +
    sum(flip_x_stay_y) +
    sum(stay_x_flip_y) +
    stay_x_stay_y

  k_hamming(x,y,b)-k_x-k_y+k_xy
}

GKSD_fast_hamming <- function(X, full_cond_probs, b = 2/ncol(X)) {
  N <- nrow(X); d <- ncol(X)
  rho <- 1 - 2*b

  Cx <- full_cond_probs

  dot <- X %*% t(X)
  H   <- (d - dot) / 2
  KH  <- rho^H

  c0 <- (rho + 1/rho)/2;     c1 <- (rho - 1/rho)/2
  d0 <- (rho^2 + 1/rho^2)/2; d1 <- (rho^2 - 1/rho^2)/2

  CX <- Cx * X
  rs <- rowSums(Cx)

  A <- (1-c0)*rs - c1*(CX %*% t(X))
  B <- (1-c0)*matrix(rs, N, N, byrow = TRUE) - c1*(X %*% t(CX))

  corr <- (d0-1)*(Cx %*% t(Cx)) + d1*(CX %*% t(CX))

  raw <- KH * (A * B - corr)
  (raw + t(raw)) / 2
}

GKSD <- function(X,full_cond_probs,b = NULL){
  N <- nrow(X)
  gksd_matrix <- matrix(0,N,N)

  for(k in seq_len(N)){
    for(j in k:N){
      gksd_matrix[k,j] <- K_G(X[k,],X[j,],full_cond_probs[k,],full_cond_probs[j,],b)

      if(k != j){
        gksd_matrix[j,k] <- gksd_matrix[k,j]
      }
    }
  }

  gksd_matrix
}
