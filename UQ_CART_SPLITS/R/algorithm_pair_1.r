# ============================================================
# ALGORITHM 1: BOUNDARY SEARCH FOR ONE PAIR
# ============================================================

algorithm_pair_1 <- function(y, df, node_df, csplit, splits, 
                             target_node, primary_row, competitor_row, sigma, 
                             B = 10000, eps = 0.01, d = 1, max_steps = 10000,
                             predictors = NULL, seed = 123, tol = 1e-10) {
    
    set.seed(seed)
    # ----------------------------------------------------------
    # 0. Input validation
    # ----------------------------------------------------------
    stopifnot(B > 0,
              eps > 0,
              d > 0,
              sigma > 0,
              max_steps >= 1
             )

    # Minimum required survival rate
    delta <- 1 / (4 * B * eps^2)
    
    # ----------------------------------------------------------
    # 1. Split contrast vectors
    # ----------------------------------------------------------
    a_primary <- make_a(df, node_df, csplit,
                        primary_row$var[1],
                        primary_row$split[1],
                        primary_row$ncat[1])
    
    a_competitor <- make_a(df, node_df, csplit,
                           competitor_row$var[1],
                           competitor_row$split[1],
                           competitor_row$ncat[1])
    
    # ----------------------------------------------------------
    # 2. 2D representation
    # ----------------------------------------------------------
    rep <- make_pair_representation(y, a_primary, a_competitor)
    A <- rep$A
    y0 <- rep$y0
    c_primary <- rep$c_primary
    c_competitor <- rep$c_competitor
    U_obs <- as.vector(crossprod(A, y))
    delta_obs <- sum(a_primary * y)^2 - sum(a_competitor * y)^2
    
    # ----------------------------------------------------------
    # 3. Selection region
    # ----------------------------------------------------------
    gamma <- build_gamma(target_node = target_node,
                         df = df,
                         splits = splits,
                         csplit = csplit,
                         A = A,
                         y0 = y0,
                         predictors = predictors)
    
    # ----------------------------------------------------------
    # 4. Null boundary directions
    # ----------------------------------------------------------
    v_plus <- as.vector(boundary_direction(c_competitor + c_primary))
    v_minus <- as.vector(boundary_direction(c_competitor - c_primary))
    
    v_plus <- v_plus / sqrt(sum(v_plus^2))
    v_minus <- v_minus / sqrt(sum(v_minus^2))
    
    # ----------------------------------------------------------
    # 5. Common Gaussian draws
    # ----------------------------------------------------------
    # Reuse the same standard Gaussian draws 
    Z <- matrix(rnorm(2 * B),ncol = 2)
    sigma_Z <- sigma * Z

    # ----------------------------------------------------------
    # 6. Helper: direct conditional Monte Carlo
    # ----------------------------------------------------------
    simulate_null <- function(eta) {
        # U ~ N(eta, sigma^2 I_2)
        U <- sweep(sigma_Z,2,eta,"+")
        keep <- in_gamma(U,gamma,tol = tol)
        keep <- as.logical(keep)
        n_surv <- sum(keep)
        survival_rate <- n_surv / B
    
        if (n_surv == 0) {
          return(list(p_value = NA_real_,
                      n_surv = 0L,
                      survival_rate = 0,
                      mc_se = NA_real_)
                )
        }
        U_keep <- U[keep, , drop = FALSE]
        delta_U <- as.vector(U_keep %*% c_primary)^2 - as.vector(U_keep %*% c_competitor)^2
        R <- as.numeric(delta_U >= delta_obs)
        p_value <- mean(R)
        mc_se <- sqrt(p_value * (1 - p_value) / n_surv)
        list(p_value = p_value,
             n_surv = n_surv,
             survival_rate = survival_rate,
             mc_se = mc_se)
    }

    # ----------------------------------------------------------
    # 7. Adaptive search over both boundary lines
    # ----------------------------------------------------------
    # Evaluate t = 0 once
    out_zero <- simulate_null(c(0, 0))
    zero_result <- data.frame(direction = "+", ray = "origin",
                              k = 0L, t = 0, eta_1 = 0, eta_2 = 0,
                              p_value = out_zero$p_value, 
                              n_surv = out_zero$n_surv,
                              survival_rate = out_zero$survival_rate,
                              mc_se = out_zero$mc_se,
                              admissible = out_zero$survival_rate >= delta)

    # Search positive and negative rays
    # starting at k = 1 to avoid repeating the origin
    search_ray_nonzero <- function(v, sign_t, direction) {
        results <- vector("list", max_steps)
        n_eval <- 0L
        for (k in seq_len(max_steps)) {
            t <- sign_t * k * d
            eta <- t * v
            out <- simulate_null(eta)
            n_eval <- n_eval + 1L
            admissible <- out$survival_rate >= delta
            results[[n_eval]] <- data.frame(direction = direction,
                                            ray = if (sign_t == 1) "positive" else "negative",
                                            k = k, t = t, eta_1 = eta[1], eta_2 = eta[2],
                                            p_value = out$p_value, n_surv = out$n_surv, 
                                            survival_rate = out$survival_rate, mc_se = out$mc_se,
                                            admissible = admissible)

            if (!admissible) break}
        do.call(rbind, results[seq_len(n_eval)])
    }

    # Plus boundary
    plus_positive <- search_ray_nonzero(v_plus, 1, "+")
    plus_negative <- search_ray_nonzero(v_plus, -1, "+")

    # Minus boundary
    minus_positive <- search_ray_nonzero(v_minus, 1, "-")
    minus_negative <- search_ray_nonzero(v_minus, -1, "-")

    # ----------------------------------------------------------
    # 8. Combine search results
    # ----------------------------------------------------------
    search_results <- rbind(zero_result,
                            plus_positive,plus_negative,
                            minus_positive,minus_negative)
    rownames(search_results) <- NULL

    # ----------------------------------------------------------
    # 9. Least favorable null
    # ----------------------------------------------------------
    # Only use grid points meeting MC precision requirement

    valid_results <- search_results[search_results$admissible & is.finite(search_results$p_value),,
                                    drop = FALSE]

    if (nrow(valid_results) == 0) {
        warning("No null parameter satisfies the ", "minimum survival-rate requirement.")
        return(list(p_value = NA_real_, eta_LF = c(NA_real_, NA_real_), t_LF = NA_real_,
                    direction = NA_character_, n_surv = NA_integer_, survival_rate = NA_real_,
                    mc_se = NA_real_, delta = delta, search_results = search_results, 
                    n_sim = B, n_sim_total = B * nrow(search_results),
                    A = A, y0 = y0, gamma = gamma, 
                    c_primary = c_primary, c_competitor = c_competitor, 
                    v_plus = v_plus, v_minus = v_minus)
              )
    }

    i_max <- which.max(valid_results$p_value)
    LF <- valid_results[i_max, ]
    p_value <- LF$p_value
    eta_LF <- c(LF$eta_1,LF$eta_2)
    t_LF <- LF$t
    direction <- LF$direction
    n_surv_LF <- LF$n_surv
    survival_rate_LF <- LF$survival_rate
    mc_se_LF <- LF$mc_se

    # ----------------------------------------------------------
    # 10. Return
    # ----------------------------------------------------------

    list(p_value = p_value, eta_LF = eta_LF, t_LF = t_LF, direction = direction,
         n_surv = n_surv_LF, survival_rate = survival_rate_LF, mc_se = mc_se_LF,
         delta_obs = delta_obs, U_obs = U_obs, A = A, y0 = y0, gamma = gamma,
         c_primary = c_primary, c_competitor = c_competitor,
         v_plus = v_plus, v_minus = v_minus,
         search_results = search_results)

}



