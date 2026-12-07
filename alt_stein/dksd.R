## Discrete KSD with the difference Stein operator and exponential Hamming kernel rho^H, rho = 1 - 2b.
## b = NULL gives rho = exp(-1/d), i.e. exp(-H/d).
## ksd_langevin_discrete() (pairwise loop) and DKSD_fast() (vectorised) return the same N x N kernel matrix.

hamming_kernel <- function(x,y,b=NULL){
  d= length(x)
  H= sum(x != y)
  if (is.null(b)) return(exp(-(1/d) *H))
  return((1 - 2*b)^H)

}

alter_element <- function(lst, index) {
  lst[index] <- - lst[index]
  return(lst)
}

k_p <- function(x,y,ux,uy,b=NULL){
  N=length(x)
  divxy=matrix(NaN,N,N)
  gradx_k=rep(0,N)
  grady_k=rep(0,N)
  kxy=hamming_kernel(x,y,b)
  for (i in 1:N){
    x_shift= alter_element(x,i)
    y_shift= alter_element(y,i)
    gradx_k[i]=hamming_kernel(x,y,b) - hamming_kernel(x_shift,y,b)
    grady_k[i]=hamming_kernel(x,y,b) - hamming_kernel(x,y_shift,b)
    for(j in 1:N){
      y_new= alter_element(y,j)
      divxy[i,j]= hamming_kernel(x,y,b) - hamming_kernel(x_shift,y,b) - hamming_kernel(x,y_new,b) + hamming_kernel(x_shift,y_new,b)
    }}
  t= kxy*t(ux)%*%uy - t(ux)%*%grady_k - t(gradx_k)%*%uy + sum(diag(divxy))
  return(t)
}

ksd_langevin_discrete <- function(X,U,b=NULL){
  N=NROW(X)

  ksd_matrix=matrix(rep(0,N^2),N,N)
  for (k in 1:N){
    for (j in k:N){
      ksd_matrix[k,j]<- k_p(X[k,],X[j,],U[k,],U[j,],b)
      if (k!=j){
        ksd_matrix[j,k]= ksd_matrix[k,j]
      }
    }
  }
  return(ksd_matrix)
}

DKSD_fast <- function(X, U, b = NULL) {
  N <- nrow(X); d <- ncol(X)
  rho <- if (is.null(b)) exp(-1 / d) else 1 - 2 * b
  c0 <- (rho + 1 / rho) / 2; c1 <- (rho - 1 / rho) / 2

  XX <- tcrossprod(X)
  P <- (c0 - 1) * rowSums(U) + c1 * tcrossprod(U * X, X)
  K <- tcrossprod(U) + P + t(P)
  rm(P)
  K <- K - 2 * (d * (c0 - 1) + c1 * XX)
  K * rho^((d - XX) / 2)
}
