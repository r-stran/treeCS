# ============================================================
# EVALUATE GAMMA
#
# Returns TRUE iff every quadratic constraint is satisfied.
# ============================================================


in_gamma <- function(U, gamma, tol = 1e-10) {

  U <- as.matrix(U)

  keep <- rep(TRUE, nrow(U))

  if (length(gamma$constraints) == 0L) {
    return(keep)
  }

  u1 <- U[, 1]
  u2 <- U[, 2]

  for (con in gamma$constraints) {

    H <- con$H
    b <- con$b
    c0 <- con$c

    value <-
      H[1, 1] * u1^2 +
      (H[1, 2] + H[2, 1]) * u1 * u2 +
      H[2, 2] * u2^2 +
      b[1] * u1 +
      b[2] * u2 +
      c0

    keep <- keep & (value <= tol)

    if (!any(keep)) break
  }

  keep
}