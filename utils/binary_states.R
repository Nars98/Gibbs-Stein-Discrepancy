## All 2^d states of {-1,+1}^d, one per row.
generate_all_binary_vectors <- function(d) {
  as.matrix(expand.grid(replicate(d, c(-1, +1), simplify = FALSE)))
}
