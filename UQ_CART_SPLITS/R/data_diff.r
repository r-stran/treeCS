# FUNCTION data_diff 
# sample-size stopping rule - 5% data difference between old and new cutpoint
# input: df at node, prim_var, cutpoint 1, cutpoint 2
# output: true/false

data_diff <- function(df, var, c1, c2, tol = 0.01) {
  n1 <- sum(df[[var]] < c1, na.rm = TRUE); n2 <- sum(df[[var]] < c2, na.rm = TRUE)
  abs(n2 - n1) / nrow(df) > tol
}