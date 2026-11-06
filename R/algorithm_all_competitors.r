# ============================================================
# ALGORITHM FOR ALL PAIRS PRIM. VS. COMP.
# ============================================================

algorithm_all_competitors <- function(y, df, node_df, csplit, splits, target_node,
                                      primary_row, competitor_rows, sigma, 
                                      t_grid = seq(-1000, 1000, length.out = 500),
                                      B = 10000, predictors = NULL, seed = 123, tol = 1e-10,
                                      n_comp = NULL) {

    set.seed(seed)
    if (!is.null(n_comp)){K <- min(nrow(competitor_rows),n_comp)}
        else{K <- nrow(competitor_rows)}
    results <- vector("list", K)
    summary_list <- vector("list", K)

    # Construct argument list
    args <- list(
        y = y,
        df = df,
        node_df = node_df,
        csplit = csplit,
        splits = splits,
        target_node = target_node,
        primary_row = primary_row,
        competitor_row = NULL,
        sigma = sigma,
        t_grid = t_grid,
        B = B,
        predictors = predictors,
        seed = seed,
        tol = tol
    )

    for (k in seq_len(K)) {

        cat("\nCompetitor:", k, "\n")
        print(competitor_rows[k, , drop = FALSE])

        args$competitor_row <- competitor_rows[k, , drop = FALSE]
        args$seed <- seed

        timing <- system.time({
            res <- do.call(algorithm_pair_1, args)
        })

        print(timing)

        cat("P-value:", res$p_value, "\n")
        cat("Survival rate:", res$survival_rate, "\n")

        flush.console()

        results[[k]] <- res

        summary_list[[k]] <- data.frame(
            competitor_id = k,
            competitor_var = as.character(args$competitor_row$var[1]),
            competitor_split = as.character(args$competitor_row$split[1]),
            competitor_ncat = args$competitor_row$ncat[1],
            delta_obs = res$delta_obs,
            p_value = res$p_value,
            eta_LF_1 = res$eta_LF[1],
            eta_LF_2 = res$eta_LF[2],
            t_LF = res$t_LF,
            direction = res$direction,
            n_surv = res$n_surv,
            survival_rate = res$survival_rate,
            mc_se = res$mc_se
        )
    }

    valid <- !vapply(summary_list, is.null, logical(1))
    summary_df <- do.call(rbind, summary_list[valid])
    rownames(summary_df) <- NULL
    summary_df <- summary_df[order(summary_df$p_value, na.last = TRUE),, drop = FALSE]
    list(
        summary = summary_df,
        results = results,
        primary_row = primary_row,
        competitor_rows = competitor_rows,
        target_node = target_node
    )
}