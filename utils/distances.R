tv_distance <- function(p, q) {
  0.5 * sum(abs(p - q))
}

square_distance <- function(p, q) {
  sum((p - q)^2)
}
