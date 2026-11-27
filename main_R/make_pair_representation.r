# ============================================================
# TWO-DIMENSIONAL PAIR REPRESENTATION
#
# Given a primary split s and competitor s',
#   A : n x 2 orthonormal basis span(a_s, a_s')
#   y0 = projection of y onto span(A)^perp
# so that
#   y_U = y0 + A U
# and both gains depend only on U.
# ============================================================

make_pair_representation <- function(y,
                                     a_primary,
                                     a_competitor) 
{
  V <- cbind(a_primary,a_competitor)
  qrV <- qr(V)

  # n x 2 orthonormal basis
  A <- qr.Q(qrV,complete = FALSE)[, 1:2, drop = FALSE]
 
  # Projection of y onto orthogonal complement
  y0 <- y - A %*% crossprod(A, y)
 
  # Coordinates of the two a-vectors in this basis
  c_primary <- as.vector(crossprod(A, a_primary))
  c_competitor <- as.vector(crossprod(A, a_competitor))  
  list(A = A, 
       y0 = as.vector(y0),
       c_primary = c_primary,
       c_competitor = c_competitor
      )
}