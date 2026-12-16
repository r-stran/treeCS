cfcs <- function(df, response, tree_fit, sigma,
                    alpha = 0.05,
                    B = 10000,
                    d = 1,
                    ESS_min = 2000,
                    max_steps = 10000,
                    n_compete = 5,
                    seed = 123,
                    target_node = NULL,
                    predictors = NULL) {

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

    # Primary splits
    prim_row <- splits[splits$type == "primary",,drop = FALSE]
    if (!is.null(target_node)) prim_row <- prim_row[prim_row$node %in% target_node, , drop = FALSE]
    # Competing splits
    comp_row <- splits[splits$type == "competitor",,drop = FALSE]

    # --------------------------------------------------
    # 3. Iterate over internal nodes
    # --------------------------------------------------
    out <- lapply(seq_len(nrow(prim_row)), function(i) {
        primary <- prim_row[i, , drop = FALSE]
        node <- as.numeric(primary$node[1])
        prim_var <- as.character(primary$var[1])
        prim_split <- primary$split[1]
        
        # Data at current node
        node_df <- get_node_data(node, base_d, splits, csplit)
        competitors <- comp_row[comp_row$node == node,,drop = FALSE]
        competitors <- head(competitors, n_compete)

        # --------------------------------------------------
        # 5. Initialize CS
        # --------------------------------------------------
        node_results <- list(data.frame(
            node = node,
            split_type = "primary",
            var = prim_var,
            split = prim_split,
            p_value = NA_real_,
            ESS = NA_real_,
            included = TRUE
        )
                            )

        # --------------------------------------------------
        # 6. Compare primary against each competitor
        # --------------------------------------------------
        for (j in seq_len(nrow(competitors))) {
            competitor <- competitors[j, , drop = FALSE]
            fit_pair <- algorithm_pair_2(y = y,
                                         df = base_d,
                                         node_df = node_df,
                                         csplit = csplit,
                                         splits = splits,
                                         target_node = node,
                                         primary_row = primary,
                                         competitor_row = competitor,
                                         sigma = sigma,
                                         B = B,
                                         d = d,
                                         ESS_min = ESS_min,
                                         max_steps = max_steps,
                                         predictors = predictors,
                                         seed = seed + i * 100 + j
                                        )

            p_val <- fit_pair$p_value
            included <- if (!is.na(p_val)) p_val >= alpha / nrow(competitors) else NA
            node_results[[j + 1]] <- data.frame(node = node,
                                                split_type = "competitor",
                                                var = as.character(competitor$var[1]),
                                                split = competitor$split[1],
                                                p_value = p_val,
                                                ESS = fit_pair$ESS,
                                                included = included)
            }
        do.call(rbind, node_results)
    })

    # --------------------------------------------------
    # 7. Combine results
    # --------------------------------------------------
    result <- do.call(rbind, out)
    rownames(result) <- NULL
    return(result)
}