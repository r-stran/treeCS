# ======== TWO-DIMENSIONAL PAIR REPRESENTATION ======== #

make_pair_representation <- function(y, a_primary, a_competitor) {
    V <- cbind(a_primary, a_competitor)
    qrV <- qr(V)

    # Check linear independence
    if (qrV$rank < 2L) stop("The two splits induce equivalent partitions.")

    # Orthonormal basis and orthogonal projection
    A <- qr.Q(qrV, complete = FALSE)[, 1:2, drop = FALSE]
    y0 <- y - A %*% crossprod(A, y)

    # Contrast coordinates
    c_primary <- as.vector(crossprod(A, a_primary))
    c_competitor <- as.vector(crossprod(A, a_competitor))

    list(A = A, y0 = as.vector(y0),
         c_primary = c_primary, c_competitor = c_competitor)
}