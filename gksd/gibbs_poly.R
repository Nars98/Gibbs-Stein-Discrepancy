## Stein features (I - P) f for the linear (poly_order = 1) and linear + pairwise
## (poly_order = 2) polynomial kernels; squared GSD = sum of squared feature means.

gibbs_cv <- function(gamma, p_gamma, p, poly_order = 1){
  CV <- do.call(cbind, lapply(1:p, function(t) (2/p) * gamma[, t] * p_gamma[, t]))
  
  if (poly_order >= 2){
    for (k in 2:p){
      for (j in 1:(k-1)){
        CV <- cbind(CV, (2/p) * gamma[,j] * gamma[,k] * (p_gamma[,j] + p_gamma[,k]))
      }
    }
  }
  CV
}
