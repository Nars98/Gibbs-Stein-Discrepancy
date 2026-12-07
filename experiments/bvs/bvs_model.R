## BVS model: simulated data, exact posterior over gamma in {0,1}^p, full conditionals.

simulate_data<-function(n,p,c,SNR=2,scenario=1,prior_p_incl,mu,lambda){

  require(MASS)
  Sigma<-diag(1,p)
  if(scenario==1){
    rho<- 0.99
    Sigma[1,2]<-Sigma[2,1]<-rho
    X <- mvrnorm(n=n,mu=rep(0,p),Sigma=Sigma)
    beta0 <- matrix(c(3,rep(0,p-1)),ncol=1)
  }
  if(scenario==2){
    rho<- -0.4
    for (i in 1:3){for(j in 1:3){if(i!=j)Sigma[i,j]<-rho}}
    for (i in 4:6){for(j in 4:6){if(i!=j)Sigma[i,j]<-rho}}
    require(MASS)
    X <- mvrnorm(n=n,mu=rep(0,p),Sigma=Sigma)
    beta0<-matrix(c(-1,3,2,-2,3,1,rep(0,p-6)),ncol=1)
  }
  if(scenario==3){
    X <- matrix(rnorm(n*p),nrow=n,ncol=p)
    beta0 <- matrix(c(2,-3,0,-3,3,rep(0,p-5)),ncol=1)
  }
  if(scenario==4){
    rho<- 0.9
    for (i in 1:3){for(j in 1:3){if(i!=j)Sigma[i,j]<-rho}}
    for (i in 4:6){for(j in 4:6){if(i!=j)Sigma[i,j]<-rho}}
    require(MASS)
    X <- mvrnorm(n=n,mu=rep(0,p),Sigma=Sigma)
    beta0<-matrix(c(-1,3,2,-2,3,1,rep(0,p-6)),ncol=1)
  }
  sigma<-1
  beta<-SNR*sqrt(log(p)/n)*beta0
  y <- X %*% beta + rnorm(n,mean = 0,sd = sqrt(sigma))
  X<-t(t(X)-colMeans(X))
  y<-y-mean(y)

  XtX<-t(X)%*%X
  ytX<-t(y)%*%X
  yty<-sum(y^2)
  hyper_par<-list(
    n=n,y=y,X=X,XtX=XtX, ytX=ytX, yty=yty,
    prior_p_incl=prior_p_incl, lambda=lambda, mu=mu,
    c=c
  )
  return(hyper_par)
}

prior_gamma <-  function(gamma,prior_p_incl){
  prior_prob=1
  for (i in gamma){
    if (i==1){
      prior_prob=prior_prob*prior_p_incl
    }else{
      prior_prob=prior_prob*(1-prior_p_incl)
    }
  }
  return(prior_prob)
}

posterior_gamma_unnormalized <- function(gamma,hyper_par){
  included<-which(gamma==1)
  q_gamma<-sum(gamma)
  n<-hyper_par$n
  p<-length(gamma)
  h<-hyper_par$prior_p_incl
  c<-hyper_par$c
  mu <- hyper_par$mu
  lambda <- hyper_par$lambda
  yty<-hyper_par$yty
  ytX<-hyper_par$ytX
  XtX<-hyper_par$XtX
  if (q_gamma==0){
    WtW <-0
  }else{
  T1 <- chol(XtX[included,included])
  W <- solve(t(T1))%*%ytX[included]
  WtW <- t(W)%*%W

  }

  log_g_gamma <- (-q_gamma/2) * log(1 + c) - ((n + mu) / 2) * log(mu * lambda + yty - (1 + 1/c)^(-1) * WtW) + log(prior_gamma(gamma,h))
  return(log_g_gamma)
}

posterior_gamma <- function(hyper_par){
  d=NCOL(hyper_par$X)
  gamma_matrix <- generate_all_binary_vectors(d)
  gamma_matrix <- (gamma_matrix + 1) / 2
  log_probs= apply(gamma_matrix,1,posterior_gamma_unnormalized,hyper_par=hyper_par)
  M = max(log_probs)
  log_normalize= M + log(sum(exp(log_probs-M)))
  probs=exp(log_probs-log_normalize)
  return(probs)
}

full_cond <- function(gamma, hyper_par = NULL, stored = NULL) {

  fc <- rep(NA, length(gamma))
  included <- which(gamma == 1)
  p_gamma <- sum(gamma)
  n <- hyper_par$n
  p <- length(gamma)
  h <- hyper_par$prior_p_incl
  c <- hyper_par$c
  yty <- hyper_par$yty
  ytX <- hyper_par$ytX
  XtX <- hyper_par$XtX

  mu <- ifelse(is.null(hyper_par$mu), 0, hyper_par$mu)
  lambda <- ifelse(is.null(hyper_par$lambda), 0, hyper_par$lambda)

  if (p_gamma == 0) {
    S_old <- mu * lambda + yty
    for (j in 1:p) {
      S_new <- mu * lambda + yty - c / (1 + c) * ytX[j]^2 / XtX[j, j]
      post_ratio <- h / (1 - h) * (S_old / S_new)^((n + mu) / 2) / sqrt(1 + c)
      fc[j] <- 1 / (1 + post_ratio)
    }
  } else {
    ytX_gamma <- matrix(ytX[included], nrow = 1, ncol = p_gamma)

    Xg <- XtX[included, included, drop = FALSE] + diag(1e-8, length(included))
    R  <- chol(Xg)
    ytXFXty <- sum((solve(t(R)) %*% t(ytX_gamma))^2)
    S_old <- mu * lambda + yty - c / (1 + c) * ytXFXty
    F <- chol2inv(R)

    R_F <- tryCatch(
      chol(F),
      error = function(e) chol((F + t(F)) / 2 + diag(1e-8 * mean(diag(F)), nrow(F)))
    )
    d_vec <- 1 / (diag(XtX) - rowSums((XtX[, included] %*% t(R_F))^2))
    ytXFXtxj_vec <- ytX_gamma %*% F %*% XtX[included, ]
    S_new_vec <- mu * lambda + yty - c / (1 + c) * (ytXFXty + d_vec * (ytXFXtxj_vec - ytX)^2)
    post_ratio_vec <- h / (1 - h) * (S_old / S_new_vec)^((n + mu) / 2) / sqrt(1 + c)
    fc <- 1 / (1 + post_ratio_vec)

    for (j in included) {
      if (p_gamma == 1) {
        S_new <- mu * lambda + yty
      } else {
        pos_rem <- which(included == j)
        included_new <- included[-pos_rem]
        ytX_gamma_new <- matrix(ytX[included_new], nrow = 1, ncol = p_gamma - 1)

        F_new <- F[-pos_rem, -pos_rem] -
          (F[-pos_rem, pos_rem, drop = FALSE] %*% F[pos_rem, -pos_rem, drop = FALSE]) / F[pos_rem, pos_rem]

        S_new <- mu * lambda + yty - c / (1 + c) * (ytX_gamma_new %*% F_new %*% t(ytX_gamma_new))
      }
      post_ratio <- (1 - h) / h * (S_old / S_new)^((n + mu) / 2) * sqrt(1 + c)
      fc[j] <- 1 / (1 + post_ratio)
    }
  }

  output <- list(fc = fc, stored = NULL)
  return(output)
}
single_full_cond<-function(j,gamma,hyper_par=NULL,stored=NULL){

  included<-which(gamma==1)
  p_gamma<-sum(gamma)
  n<-hyper_par$n
  p<-length(gamma)

  h<-hyper_par$prior_p_incl
  c<-hyper_par$c
  mu <- hyper_par$mu
  lambda <- hyper_par$lambda

  yty<-hyper_par$yty
  ytX<-hyper_par$ytX
  XtX<-hyper_par$XtX

  if(p_gamma==0){
    S_old<-mu*lambda + yty
    S_new<-mu*lambda+ yty-c/(1+c)*ytX[j]^2/XtX[j,j]
    post_ratio<-h/(1-h)*(S_old/S_new)^((n+mu)/2)/(sqrt(1+c))
    fc_j<-1/(1+post_ratio)
  }else{
    ytX_gamma<-matrix(ytX[included],nrow = 1,ncol = p_gamma)
    Xg <- XtX[included, included, drop = FALSE] + diag(1e-8, length(included))
    ytXFXty <- sum((solve(t(chol(Xg))) %*% t(ytX_gamma))^2)

    S_old<-mu*lambda+yty-c/(1+c)*ytXFXty

    F <- solve(Xg)
    if(gamma[j]==0){
      xjtX<-matrix(XtX[j,included],nrow=1,ncol=length(included))
      d<-c(1/(XtX[j,j]-xjtX%*%F%*%t(xjtX)))
      ytXFXtxj<-ytX_gamma%*%F%*%t(xjtX)
      S_new<-mu*lambda + yty-c/(1+c)*(ytXFXty+d*(ytXFXtxj-ytX[j])^2)
      post_ratio<-h/(1-h)*(S_old/S_new)^((n+mu)/2)/(sqrt(1+c))
      fc_j<-1/(1+post_ratio)
    }
    if(gamma[j]==1){
      if(p_gamma==1){
        S_new<-mu*lambda+yty
      }else{
        pos_rem<-which(included==j)
        included_new<-included[-pos_rem]
        ytX_gamma_new<-matrix(ytX[included_new],nrow = 1,ncol = p_gamma-1)
        F_new<-F[-pos_rem,-pos_rem]-(as.matrix(F[-pos_rem,pos_rem],nrow=p_gamma-1)%*%F[pos_rem,-pos_rem])/F[pos_rem,pos_rem]
        S_new<-mu*lambda+yty-c/(1+c)*ytX_gamma_new%*%F_new%*%t(ytX_gamma_new)
      }
      post_ratio<-(1-h)/h*(S_old/S_new)^((n+mu)/2)*(sqrt(1+c))
      fc_j<-1/(1+post_ratio)
    }
  }
  output<-list(fc_j=fc_j,stored=NULL)
  return(output)
}
