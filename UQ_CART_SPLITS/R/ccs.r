ccs <- function(df, response, tree_fit, sigma,
                alpha = 0.05, B = 10000, d = 1,
                tau = 0.2, epsilon = 0.01, max_steps = 10000,
                n_cutpoint = 6, target_node = NULL,
                seed = 123, predictors = NULL) {

    # --------------------------------------------------
    # 1. Prepare data
    # --------------------------------------------------
    base_d <- as.data.frame(df)
    if (!("id" %in% names(base_d))) base_d$id <- seq_len(nrow(base_d))
    y <- base_d[[response]]
    if (is.null(predictors)) predictors <- setdiff(names(base_d), c(response, "id"))

    # --------------------------------------------------
    # 2. Extract CART split information
    # --------------------------------------------------
    splits <- get_splits(tree_fit)
    csplit <- tree_fit$csplit
    prim_row <- splits[splits$type == "primary", , drop = FALSE]
    minbucket <- tree_fit$control$minbucket

    # Restrict inference to specified nodes
    if (!is.null(target_node)) prim_row <- prim_row[prim_row$node %in% target_node, , drop = FALSE]

    # --------------------------------------------------
    # 3. Iterate over internal nodes
    # --------------------------------------------------
    out <- lapply(seq_len(nrow(prim_row)), function(i) {
        primary <- prim_row[i, , drop = FALSE]
        node <- as.numeric(primary$node[1])
        prim_var <- as.character(primary$var[1])
        prim_split <- primary$split[1]

        # Only continuous splitting variables
        if (!(primary$ncat[1] %in% c(-1, 1))) return(NULL)
        node_df <- get_node_data(node, base_d, splits, csplit)

        # --------------------------------------------------
        # 4. Construct admissible candidate cutpoints
        # --------------------------------------------------
        x <- node_df[[prim_var]]
        x <- x[is.finite(x)]
        x_unique <- sort(unique(x))

        if (length(x_unique) < 2L) return(NULL)

        # Midpoints between consecutive distinct values
        cutpoints <- (head(x_unique, -1L) + tail(x_unique, -1L)) / 2

        # Enforce CART minimum child-node size
        n_left <- vapply(cutpoints, function(c) sum(x < c), integer(1))
        n_right <- length(x) - n_left

        valid <- n_left >= minbucket & n_right >= minbucket
        cutpoints <- cutpoints[valid]
        n_left <- n_left[valid]

        # Exclude cutpoints inducing the primary partition
        n_left_primary <- sum(x < prim_split)
        cutpoints <- cutpoints[n_left != n_left_primary]

        # --------------------------------------------------
        # 5. Construct quantile cutpoints Q_j
        # --------------------------------------------------
        L_j <- sort(cutpoints[cutpoints < prim_split])
        U_j <- sort(cutpoints[cutpoints > prim_split])

        get_quantiles <- function(x) {
            if (length(x) == 0L) return(numeric(0))
            unique(as.numeric(quantile(x, probs = c(0.25, 0.50, 0.75),type = 1)))
        }

        Q_lower <- get_quantiles(L_j)
        Q_upper <- get_quantiles(U_j)
        candidates <- sort(unique(c(Q_lower, Q_upper)))
        m_j <- length(candidates)
        alpha_adj <- alpha / 6

        # --------------------------------------------------
        # 6. Pairwise selective test
        # --------------------------------------------------
        test_split <- function(new_split, test_seed) {
            competitor <- primary
            competitor$split <- new_split
            competitor$type <- "competitor"
            fit_pair <- algorithm_pair_2(
                y = y, df = base_d, node_df = node_df,
                csplit = csplit, splits = splits, target_node = node,
                primary_row = primary, competitor_row = competitor,
                sigma = sigma, B = B, d = d,
                tau = tau, epsilon = epsilon,
                max_steps = max_steps, predictors = predictors,
                seed = test_seed
            )
            return(fit_pair$p_value)
        }

        # --------------------------------------------------
        # 7. Test
        # --------------------------------------------------
        p_values <- vapply(
            seq_along(candidates),
            function(k) {
                test_split(new_split = candidates[k],
                           test_seed = seed + i * 10000 + k)
            },
            numeric(1)
        )

        # --------------------------------------------------
        # 8. Construct CCS_j
        # --------------------------------------------------
        keep <- !is.na(p_values) & p_values >= alpha_adj
        ccs <- candidates[keep]

        # Include the selected cutpoint
        ccs_full <- sort(unique(c(prim_split, ccs)))

        # Unresolved comparisons
        unresolved <- candidates[is.na(p_values)]

        # --------------------------------------------------
        # 9. Store pairwise test results
        # --------------------------------------------------
        tests <- data.frame(
            cutpoint = candidates,
            side = ifelse(candidates < prim_split, "lower", "upper"),
            p_value = p_values,
            p_adjusted = pmin(6 * p_values, 1),
            in_CCS = ifelse(is.na(p_values), NA, p_values >= alpha_adj)
        )

        # --------------------------------------------------
        # 10. Return node-level results
        # --------------------------------------------------
        data.frame(
            node = node,
            prim_var = prim_var,
            prim_split = prim_split,

            alpha = alpha,
            alpha_adj = alpha_adj,

            n_cutpoint = n_cutpoint,
            n_tests = m_j,
            n_tests_lower = length(Q_lower),
            n_tests_upper = length(Q_upper),

            n_CCS = length(ccs),
            n_unresolved = length(unresolved),

            lower = min(ccs_full),
            upper = max(ccs_full),

            status = if (m_j == 0L) {
                "no_candidates"
            } else if (length(unresolved) > 0L) {
                "incomplete"
            } else {
                "completed"
            },

            L_j = I(list(L_j)),
            U_j = I(list(U_j)),
            Q_j = I(list(candidates)),
            CCS = I(list(ccs)),
            CCS_full = I(list(ccs_full)),
            unresolved = I(list(unresolved)),
            tests = I(list(tests))
        )
    })

    # --------------------------------------------------
    # 11. Combine results
    # --------------------------------------------------
    result <- do.call(rbind, out)

    if (!is.null(result)) {
        rownames(result) <- NULL
    }

    return(result)
}