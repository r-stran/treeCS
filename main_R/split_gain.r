split_gain <- function(y, y_left) {
  n <- length(y)
  n_left <- length(y_left)
  n_right <- n - n_left
  if (n_left == 0 || n_right == 0) {
    return(0)
  }
  left_sum <- sum(y_left)
  right_sum <- sum(y) - left_sum
  (
    n_left * n_right / n
  ) *
    (
      left_sum / n_left -
        right_sum / n_right
    )^2
}