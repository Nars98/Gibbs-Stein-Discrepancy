## Ising model on {-1,+1}^d: Glauber simulator, exact pmf, log-density and difference scores.

state_key <- function(x) paste(x, collapse = "_")

get_local_fields <- function(x, J, h, beta, cache) {

  key <- state_key(x)

  if (!exists(key, envir = cache, inherits = FALSE)) {

    lf <- as.vector(J %*% x + h)

    p_plus <- 1 / (1 + exp(-2 * beta * lf))

    cache[[key]] <- list(
      local_field = lf,
      p_plus = p_plus
    )
  }

  cache[[key]]
}

get_cond_probs <- function(X, J, h, beta = 1) {

  n_samples <- nrow(X)
  n <- ncol(X)

  probs <- matrix(NA_real_, n_samples, n)

  for (k in seq_len(n_samples)) {

    x <- X[k, ]
    local_field <- as.vector(J %*% x + h)

    probs[k, ] <- 1 / (1 + exp(-2 * beta * local_field))
  }

  probs
}

simulate_ising_fast <- function(J, h, beta = 1,
                                n_samples = 100,
                                burn = 0) {

  n <- nrow(J)

  x <- sample(c(-1, 1), n, replace = TRUE)

  local_field <- as.vector(J %*% x + h)

  step <- function(x, local_field) {

    i <- sample.int(n, 1)

    p_plus <- 1 / (1 + exp(-2 * beta * local_field[i]))

    new_spin <- if (runif(1) < p_plus) 1 else -1

    if (new_spin != x[i]) {

      delta <- new_spin - x[i]

      local_field <- local_field + J[, i] * delta

      x[i] <- new_spin
    }

    list(
      x = x,
      local_field = local_field,
      p_plus = p_plus
    )
  }

  for (t in seq_len(burn)) {

    tmp <- step(x, local_field)

    x <- tmp$x
    local_field <- tmp$local_field
  }

  samples <- matrix(NA_real_, n_samples, n)
  probs <- matrix(NA_real_, n_samples, n)

  for (k in seq_len(n_samples)) {

    tmp <- step(x, local_field)

    x <- tmp$x
    local_field <- tmp$local_field

    samples[k, ] <- x

    probs[k, ] <- 1 / (1 + exp(-2 * beta * local_field))
  }

  list(
    samples = samples,
    cond_probs = probs
  )
}

ising_energy <- function(x, J, h) {

  interaction <- -0.5 * sum(J * (x %o% x))
  field <- -sum(h * x)

  interaction + field
}

exact_ising_pmf <- function(J, h, beta = 1) {

  d <- length(h)

  states <- generate_all_binary_vectors(d)

  energies <- apply(
    states,
    1,
    ising_energy,
    J = J,
    h = h
  )

  unnorm <- exp(-beta * energies)

  Z <- sum(unnorm)

  pmf <- unnorm / Z

  magnetisation <- colSums(
    sweep(states, 1, pmf, "*")
  )

  list(
    states = states,
    energies = energies,
    Z = Z,
    pmf = pmf,
    magnetisation = magnetisation
  )
}

log_unnormalised <- function(x, J, h, beta = 1, cache) {

  info <- get_local_fields(x, J, h, beta, cache)

  field_sum <- sum(x * info$local_field)

  interaction_term <- 0.5 * sum(x * (J %*% x))

  field_term <- sum(h * x)

  beta * (interaction_term + field_term)
}

s_p_xi <- function(x, i, J, h, beta = 1, cache) {

  x_flip <- x
  x_flip[i] <- -x_flip[i]

  log_p_x    <- log_unnormalised(x, J, h, beta, cache)
  log_p_flip <- log_unnormalised(x_flip, J, h, beta, cache)

  ratio <- exp(log_p_flip - log_p_x)

  s <- 1 - ratio
  return(s)
}

difference_score <- function(X, J, h, beta = 1, cache) {

  N <- nrow(X)
  p <- ncol(X)

  U <- matrix(0, N, p)

  for (t in seq_len(N)) {
    for (i in seq_len(p)) {
      U[t, i] <- s_p_xi(X[t, ], i, J, h, beta, cache)
    }
  }

  return(U)
}
