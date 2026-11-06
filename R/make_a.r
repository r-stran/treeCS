make_a <- function(df, node_df, csplit, var, split, ncat) {
  node_idx <- match(rownames(node_df),rownames(df))
  if (anyNA(node_idx)) {stop("Could not match node observations to original data.")}
  lr <- get_L_R(df = node_df,
                csplit = csplit,
                v = var,
                s = split,
                k = ncat)

  # Full-data indices for L and R
  left_idx <- node_idx[lr$left]
  right_idx <- node_idx[lr$right]

  # Sample sizes
  n_node <- length(node_idx)
  n_left <- length(left_idx)
  n_right <- length(right_idx)
  if (n_left == 0 || n_right == 0) {stop("Split produces an empty child.")}

  # Rank-one coefficient
  # a = sqrt(nL*nR/nj) * (1_R/nR - 1_L/nL)
  scale <- sqrt(n_left * n_right / n_node)

  # Full n-vector
  a <- numeric(nrow(df))
  a[left_idx] <- -scale / n_left
  a[right_idx] <-  scale / n_right
  a
}