# ============================================================
# BUILD GAMMA FOR ONE TARGET NODE
#
# Gamma_j preserves the entire observed branch leading
# to target node j.
#
# For every ancestor tau and every competitor t:
#   G_tau,t(y_U) - G_tau,s*(y_U) <= 0
#
# Since G_tau,t(Y) = (a_tau,t' Y)^2 and y_U = y0 + A U,
# each constraint becomes U' H U + b' U + c <= 0.
# ============================================================

get_all_candidate_splits <- function(node_df, predictors, minbucket = 5L) {
    candidates <- list()
    counter <- 0L

    for (var in predictors) {
        x <- node_df[[var]]

        if (!is.numeric(x) || anyNA(x)) {
            stop("Predictors must be numeric without missing values.")
        }

        values <- sort(unique(x))
        if (length(values) < 2L) next

        thresholds <- values[-length(values)] + diff(values) / 2

        for (threshold in thresholds) {
            n_left <- sum(x < threshold)
            n_right <- sum(x >= threshold)

            if (n_left < minbucket || n_right < minbucket) next

            counter <- counter + 1L
            candidates[[counter]] <- data.frame(
                var = var, split = threshold, ncat = -1,
                stringsAsFactors = FALSE
            )
        }
    }

    if (length(candidates) == 0L) {
        return(data.frame(var = character(), split = numeric(),
                          ncat = numeric()))
    }

    do.call(rbind, candidates)
}


build_gamma <- function(target_node, df, splits, csplit,
                        A, y0, predictors, minbucket = 5L) {

    path <- get_branch(as.integer(target_node))

    # Root has no ancestor decisions
    if (length(path) <= 1L) {
        return(list(constraints = list(), ancestors = integer(0)))
    }

    ancestors <- path[-length(path)]
    constraints <- list()
    counter <- 0L

    # --------------------------------------------------------
    # Loop over all ancestors
    # --------------------------------------------------------
    for (tau in ancestors) {

        tau_df <- get_node_data(node = as.integer(tau), df = df,
                                splits = splits, csplit = csplit)

        tau_rows <- splits[
            as.character(splits$node) == as.character(tau), , drop = FALSE
        ]

        if (nrow(tau_rows) == 0L) {
            stop("No splits found for ancestor node ", tau)
        }

        # ----------------------------------------------------
        # Observed primary split
        # ----------------------------------------------------
        pidx <- which(tau_rows$type == "primary")

        if (length(pidx) != 1L) {
            stop("Expected exactly one primary split at node ", tau)
        }

        p_row <- tau_rows[pidx, , drop = FALSE]

        # ----------------------------------------------------
        # Construct primary contrast
        # ----------------------------------------------------
        a_star <- make_a(df = df, node_df = tau_df, csplit = csplit,
                         var = p_row$var[1], split = p_row$split[1],
                         ncat = p_row$ncat[1])

        # ----------------------------------------------------
        # Generate ALL candidate splits
        # ----------------------------------------------------
        candidates <- get_all_candidate_splits(node_df = tau_df,
                                               predictors = predictors)

        if (nrow(candidates) == 0L) {
            stop("No candidate splits generated at ancestor node ", tau)
        }

        # ----------------------------------------------------
        # Precompute primary quantities
        # ----------------------------------------------------
        q_s <- sum(a_star * y0)
        r_s <- as.vector(crossprod(A, a_star))

        # ----------------------------------------------------
        # Compare primary against EVERY candidate
        # ----------------------------------------------------
        primary_found <- FALSE

        for (ii in seq_len(nrow(candidates))) {
            c_row <- candidates[ii, , drop = FALSE]

            # ------------------------------------------------
            # Construct competitor contrast
            # ------------------------------------------------
            a_t <- make_a(df = df, node_df = tau_df, csplit = csplit,
                          var = c_row$var[1], split = c_row$split[1],
                          ncat = c_row$ncat[1])

            # ------------------------------------------------
            # Check for equivalent partitions
            # ------------------------------------------------
            same_partition <- isTRUE(all.equal(
                as.vector(a_t), as.vector(a_star), tolerance = 1e-10
            ))

            opposite_partition <- isTRUE(all.equal(
                as.vector(a_t), -as.vector(a_star), tolerance = 1e-10
            ))

            if (same_partition || opposite_partition) {
                primary_found <- TRUE
                next
            }

            # ------------------------------------------------
            # Competitor quantities
            # ------------------------------------------------
            q_t <- sum(a_t * y0)
            r_t <- as.vector(crossprod(A, a_t))

            # ------------------------------------------------
            # Quadratic inequality
            # (q_t + r_t'U)^2 - (q_s + r_s'U)^2 <= 0
            # ------------------------------------------------
            H <- tcrossprod(r_t) - tcrossprod(r_s)
            b <- 2 * (q_t * r_t - q_s * r_s)
            c <- q_t^2 - q_s^2

            # ------------------------------------------------
            # Store constraint
            # ------------------------------------------------
            counter <- counter + 1L

            constraints[[counter]] <- list(
                H = H, b = b, c = c,

                # Metadata
                node = tau,
                primary_var = p_row$var[1],
                primary_split = as.numeric(p_row$split[1]),
                competitor_var = c_row$var[1],
                competitor_split = as.numeric(c_row$split[1]),

                # Rank-one objects
                a_primary = a_star, a_competitor = a_t,
                q_primary = q_s, q_competitor = q_t,
                r_primary = r_s, r_competitor = r_t
            )
        }

        # ----------------------------------------------------
        # Verify observed primary partition was enumerated
        # ----------------------------------------------------
        if (!primary_found) {
            stop("Observed primary partition not found among ",
                 "generated candidates at ancestor node ", tau)
        }
    }

    return(list(constraints = constraints, ancestors = ancestors))
}