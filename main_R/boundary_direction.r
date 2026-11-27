# ============================================================
# BOUNDARY DIRECTIONS
# Null:
#   (c_comp' eta)^2 - (c_primary' eta)^2 <= 0 
# = (d_minus' eta)(d_plus' eta) <= 0
# where
#   d_plus  = c_comp + c_primary
#   d_minus = c_comp - c_primary
#
# Each boundary line is perpendicular to its d vector.
# ============================================================

boundary_direction <- function(d) {
  # perpendicular vector in R^2
  v <- c(-d[2],d[1])
  norm_v <- sqrt(sum(v^2))
  if (norm_v < 1e-12) {stop("Degenerate null boundary direction.")}
  v / norm_v
}