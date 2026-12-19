# ======== EXTRACT PRIMARY AND COMPETING SPLITS ======== #

get_splits <- function(fit) {
    frame <- fit$frame
    splits <- fit$splits
    row_idx <- 1L
    out <- data.frame()

    for (i in seq_len(nrow(frame))) {
        if (frame$var[i] == "<leaf>") next

        node <- rownames(frame)[i]
        ncomp <- frame$ncompete[i]
        nsurr <- frame$nsurrogate[i]

        # Primary split
        primary <- splits[row_idx, , drop = FALSE]
        tmp_primary <- data.frame(
            node = node, var = rownames(primary),
            split = primary[, "index"], ncat = primary[, "ncat"],
            type = "primary", row.names = NULL
        )

        # Competing splits
        if (ncomp > 0L) {
            comp <- splits[(row_idx + 1L):(row_idx + ncomp), , drop = FALSE]
            tmp_comp <- data.frame(
                node = node, var = rownames(comp),
                split = comp[, "index"], ncat = comp[, "ncat"],
                type = "competitor", row.names = NULL
            )
            tmp <- rbind(tmp_primary, tmp_comp)
        } else tmp <- tmp_primary
        
        out <- rbind(out, tmp)

        # Advance past primary, competing, and surrogate splits
        row_idx <- row_idx + ncomp + nsurr + 1L
    }

    out
}