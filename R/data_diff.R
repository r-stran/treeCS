# ======== PARTITION DISCREPANCY ======== #
# Returns TRUE if the partitions induced by two cutpoints differ
# by more than tol of the observations at the current node.

data_diff <- function(df, var, c1, c2, tol = 0.01) {
    n1 <- sum(df[[var]] < c1, na.rm = TRUE)
    n2 <- sum(df[[var]] < c2, na.rm = TRUE)
    abs(n2 - n1) / nrow(df) > tol
}