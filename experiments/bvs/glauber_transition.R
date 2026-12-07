## Glauber dynamics transition matrix for BVS (gamma in {0,1}^p).
## Needs single_full_cond() from experiments/bvs/bvs_model.R.
## Not used by the current experiment scripts.

transition_matrix <- function(x, y, hyper_par){
  n <- length(x)
  diff <- which(x != y) 
  i <- diff        # site being updated
  
  # Compute local field at site i
  # local_field <- sum(J[i, ] * x) + h[i]
  
  # Conditional probability for spin = 1
  # p1 <- 1 / (1 + exp(-beta * local_field))
  out <- single_full_cond(i,x, hyper_par)$fc_j
  
  p1 <- if (x[i] == 1) out else (1 - out)
  
  # Transition probability
  # new spin is y[i]
  if (y[i] == 1) {
    p <- p1
  } else {
    p <- 1 - p1
  }
  
  # Choose site i with prob 1/n
  return(p / n)
}

P_xx <- function(x, hyper_par) {
  n <- length(x)
  total <- 0
  
  # Sum over all y differing at 1 site
  for (i in 1:n) {
    y <- x
    y[i] <- 1 - x[i]   # flip spin
    total <- total + transition_matrix(x, y, hyper_par)
  }
  
  return(1 - total)
}

transition_matrix_full <-  function(x, y, hyper_par){
  

  # diagonal entry x → x
  if (all(x == y)) {
    px <- P_xx(x, hyper_par)
    return(px)
  }
  
  # otherwise, must differ in exactly one coordinate
  diff <- which(x != y)
  
  if (length(diff) == 1) {
    return(transition_matrix(x, y, hyper_par))
  } else {
    return(0)
  }
}
