# ======== NULL BOUNDARY DIRECTIONS ======== #
# Each boundary line is perpendicular to its normal vector:
# d_plus = c_comp + c_primary, d_minus = c_comp - c_primary.

boundary_direction <- function(d) {
    v <- c(-d[2], d[1])
    norm_v <- sqrt(sum(v^2))
    if (norm_v < 1e-12) stop("Degenerate null boundary direction.")
    v / norm_v
}