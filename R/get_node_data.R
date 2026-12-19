# ======== EXTRACT OBSERVATIONS AT A GIVEN NODE ======== #

get_node_data <- function(node, df, splits, csplit) {
    if (node == 1) return(df)

    path <- get_branch(node)
    idx <- rep(TRUE, nrow(df))

    for (i in seq_len(length(path) - 1L)) {
        parent <- path[i]
        child <- path[i + 1L]
        split_row <- splits[splits$node == parent & splits$type == "primary", , drop = FALSE]

        var <- split_row$var[1]
        k <- split_row$ncat[1]
        split_val <- split_row$split[1]
        is_left <- child == 2 * parent

        if (k == -1) {
            idx <- idx & (if (is_left) df[[var]] < split_val else df[[var]] >= split_val)
        } else if (k == 1) {
            idx <- idx & (if (is_left) df[[var]] >= split_val else df[[var]] < split_val)
        } else if (k > 1) {
            v <- csplit[split_val, 1:k]
            levs <- levels(df[[var]])
            child_levels <- levs[v == if (is_left) 1 else 3]
            idx <- idx & (df[[var]] %in% child_levels)
        }
    }

    df[idx, , drop = FALSE]
}