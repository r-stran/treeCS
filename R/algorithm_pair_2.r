# ============================================================
# ALGORITHM 2: TWO-REFERENCE IMPORTANCE-WEIGHTED BOUNDARY SEARCH
# ============================================================

logsumexp <- function(x) {
    m <- max(x)
    m + log(sum(exp(x - m)))
}

# ============================================================
# Weighted tail probability
# ============================================================

weighted_p <- function(R, e) {
    if (length(e) == 0) return(NA_real_)
    if (!any(R == 1)) return(0)
    if (all(R == 1)) return(1)
    exp(logsumexp(e[R == 1]) - logsumexp(e))
}

# ============================================================
# ALGORITHM FOR ONE PAIR
# ============================================================

algorithm_pair_2 <- function(y, df, node_df, csplit, splits, target_node,
                             primary_row, competitor_row, sigma,
                             B = 10000,
                             d = 1,
                             ESS_min = 2000,
                             max_steps = 10000,
                             predictors = NULL,
                             seed = 123,
                             tol = 1e-10) {
    if (!is.null(seed)) set.seed(seed)
    stopifnot(B >= 1, d > 0, sigma > 0, ESS_min >= 1, max_steps >= 1)
    if (ESS_min > B) stop("ESS_min cannot exceed B.")
    sigma2 <- sigma^2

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
    V <- cbind(v_plus, v_minus)

    # ----------------------------------------------------------
    # 5. Project U_obs onto BOTH null boundary lines
    # ----------------------------------------------------------

    # Projection coefficients
    t0_plus <- sum(U_obs * v_plus)
    t0_minus <- sum(U_obs * v_minus)

    # Two reference null parameters
    eta0_plus <- t0_plus * v_plus
    eta0_minus <- t0_minus * v_minus

    # Squared distances
    d_plus <- sum((U_obs - eta0_plus)^2)
    d_minus <- sum((U_obs - eta0_minus)^2)

    # ----------------------------------------------------------
    # 6. Generate reference samples for each boundary
    # ----------------------------------------------------------
    # Common standard Gaussian draws
    Z <- matrix(rnorm(2 * B), ncol = 2)
    sigma_Z <- sigma * Z

    # ---------------------------
    # Plus reference
    # ---------------------------
    U_plus <- sweep(sigma_Z, 2, eta0_plus, "+")
    keep_plus <- as.logical(in_gamma(U_plus, gamma, tol = tol))
    U_keep_plus <- U_plus[keep_plus, , drop = FALSE]
    n_surv_plus <- nrow(U_keep_plus)
    survival_rate_plus <- n_surv_plus / B

    # ---------------------------
    # Minus reference
    # ---------------------------
    U_minus <- sweep(sigma_Z, 2, eta0_minus, "+")
    keep_minus <- as.logical(in_gamma(U_minus, gamma, tol = tol))
    U_keep_minus <- U_minus[keep_minus, , drop = FALSE]
    n_surv_minus <- nrow(U_keep_minus)
    survival_rate_minus <- n_surv_minus / B

    # ----------------------------------------------------------
    # 7. Tail indicators for each reference
    # ----------------------------------------------------------
    # Plus reference
    delta_U_plus <- numeric(0)
    R_plus <- numeric(0)
    if (n_surv_plus > 0) {
        delta_U_plus <- 
            as.vector(U_keep_plus %*% c_primary)^2 - 
            as.vector(U_keep_plus %*% c_competitor)^2
        R_plus <- as.numeric(delta_U_plus >= delta_obs)
    }

    # Minus reference
    delta_U_minus <- numeric(0)
    R_minus <- numeric(0)
    if (n_surv_minus > 0) {
        delta_U_minus <-
            as.vector(U_keep_minus %*% c_primary)^2 -
            as.vector(U_keep_minus %*% c_competitor)^2
        R_minus <- as.numeric(delta_U_minus >= delta_obs)
    }

    # ----------------------------------------------------------
    # 8. Helper: importance-weighted adaptive search
    # ----------------------------------------------------------
    search_boundary <- function(v, eta0, t0, U_keep, R, direction) {

        n_surv <- nrow(U_keep)
        # No admissible search if reference ESS is too small
        if (n_surv < ESS_min) {
            return(data.frame(
                direction = direction,
                ray = "reference",
                k = 0L,
                t = t0,
                eta_1 = eta0[1],
                eta_2 = eta0[2],
                p_value = if (n_surv > 0) mean(R) else NA_real_,
                ESS = n_surv,
                relative_ESS = if (n_surv > 0) 1 else NA_real_,
                admissible = FALSE
            ))
        }

        # -----------------------------------------------
        # Helper: evaluate one null parameter
        # -----------------------------------------------
        evaluate_null <- function(t, k, ray) {
            eta <- t * v
            # Log importance weights
            e <- as.vector(U_keep %*% (eta - eta0)) / sigma2
            # Weighted conditional tail probability
            p_value <- weighted_p(R, e)
            # Normalized importance weights
            w <- exp(e - max(e))
            w <- w / sum(w)
            # Effective sample size
            ESS <- 1 / sum(w^2)
            # Relative effective sample size
            relative_ESS <- ESS / n_surv
            # ESS stopping criterion
            admissible <- ESS >= ESS_min
            data.frame(
                direction = direction,
                ray = ray,
                k = k,
                t = t,
                eta_1 = eta[1],
                eta_2 = eta[2],
                p_value = p_value,
                ESS = ESS,
                relative_ESS = relative_ESS,
                admissible = admissible
            )
        }

        # -----------------------------------------------
        # Evaluate reference point
        # -----------------------------------------------
        reference_result <- evaluate_null(t = t0,k = 0, ray = "reference")

        # -----------------------------------------------
        # Helper: search one direction
        # -----------------------------------------------

        search_ray <- function(sign_t) {
            results <- vector("list", max_steps)
            n_eval <- 0L
            for (k in seq_len(max_steps)) {
                # Search relative to reference point
                t <- t0 + sign_t * k * d
                out <- evaluate_null(
                    t = t,
                    k = k,
                    ray = if (sign_t == 1) {
                        "right"
                    } else {
                        "left"
                    }
                )
                n_eval <- n_eval + 1L
                results[[n_eval]] <- out
                # Stop when ESS < ESS_min
                if (!out$admissible) {
                    break
                }
            }

            do.call(rbind, results[seq_len(n_eval)])
        }

        # -----------------------------------------------
        # Search right and left
        # -----------------------------------------------
        right_results <- search_ray(1)
        left_results <- search_ray(-1)

        # -----------------------------------------------
        # Combine results
        # -----------------------------------------------
        out <- rbind(reference_result, right_results, left_results)
        rownames(out) <- NULL
        out
    }

    # ----------------------------------------------------------
    # 9. Search both null boundary lines
    # ----------------------------------------------------------

    # Plus boundary
    # Reference: eta0_plus
    plus_results <- search_boundary(
        v = v_plus,
        eta0 = eta0_plus,
        t0 = t0_plus,
        U_keep = U_keep_plus,
        R = R_plus,
        direction = "+"
    )

    # Minus boundary
    # Reference: eta0_minus
    minus_results <- search_boundary(
        v = v_minus,
        eta0 = eta0_minus,
        t0 = t0_minus,
        U_keep = U_keep_minus,
        R = R_minus,
        direction = "-"
    )

    # ----------------------------------------------------------
    # 10. Combine search results
    # ----------------------------------------------------------
    search_results <- rbind(
        plus_results,
        minus_results
    )
    rownames(search_results) <- NULL
    # ----------------------------------------------------------
    # 11. Least favorable null
    # ----------------------------------------------------------
    # Only consider points satisfying ESS >= ESS_min
    valid_results <- search_results[
        search_results$admissible &
        is.finite(search_results$p_value),
        ,
        drop = FALSE
    ]
    if (nrow(valid_results) == 0) {
        warning("No null parameter satisfies ESS_min.")
        return(list(
            p_value = NA_real_,
            eta_LF = c(NA_real_, NA_real_),
            t_LF = NA_real_,
            direction = NA_character_,
            ESS = NA_real_,
            relative_ESS = NA_real_,
            w_LF = numeric(0),

            delta_obs = delta_obs,
            U_obs = U_obs,

            eta0_plus = eta0_plus,
            eta0_minus = eta0_minus,
            t0_plus = t0_plus,
            t0_minus = t0_minus,

            n_sim = B,
            n_surv_plus = n_surv_plus,
            n_surv_minus = n_surv_minus,

            survival_rate_plus = survival_rate_plus,
            survival_rate_minus = survival_rate_minus,

            ESS_min = ESS_min,
            d = d,
            max_steps = max_steps,

            search_results = search_results,

            A = A,
            y0 = y0,
            gamma = gamma,

            c_primary = c_primary,
            c_competitor = c_competitor,

            v_plus = v_plus,
            v_minus = v_minus
        ))
    }

    i_max <- which.max(valid_results$p_value)
    LF <- valid_results[i_max, ]
    p_value <- LF$p_value
    eta_LF <- c(
        LF$eta_1,
        LF$eta_2
    )
    t_LF <- LF$t
    direction <- LF$direction
    ESS <- LF$ESS
    relative_ESS <- LF$relative_ESS

    # ----------------------------------------------------------
    # 12. Reference distribution at least favorable null
    # ----------------------------------------------------------
    if (direction == "+") {
        eta0 <- eta0_plus
        U_keep <- U_keep_plus
        R <- R_plus
        n_surv <- n_surv_plus
        survival_rate <- survival_rate_plus
    } else {
        eta0 <- eta0_minus
        U_keep <- U_keep_minus
        R <- R_minus
        n_surv <- n_surv_minus
        survival_rate <- survival_rate_minus
    }

    # Importance weights at least favorable null
    e_LF <- as.vector(
        U_keep %*% (eta_LF - eta0)
    ) / sigma2
    w_LF <- exp(e_LF - max(e_LF))
    w_LF <- w_LF / sum(w_LF)

    # ----------------------------------------------------------
    # 13. Separate boundary results
    # ----------------------------------------------------------
    plus_results <- plus_results[
        order(plus_results$t),
        ,
        drop = FALSE
    ]
    minus_results <- minus_results[
        order(minus_results$t),
        ,
        drop = FALSE
    ]

    # ----------------------------------------------------------
    # 14. Return
    # ----------------------------------------------------------
    list(
        # Selective inference results
        p_value = p_value,
        eta_LF = eta_LF,
        t_LF = t_LF,
        direction = direction,

        # Effective sample size
        ESS = ESS,
        relative_ESS = relative_ESS,
        w_LF = w_LF,

        # Observed quantities
        delta_obs = delta_obs,
        U_obs = U_obs,

        # Two reference null parameters
        eta0_plus = eta0_plus,
        eta0_minus = eta0_minus,

        t0_plus = t0_plus,
        t0_minus = t0_minus,

        # Reference actually selected
        eta0 = eta0,

        # Monte Carlo diagnostics
        n_sim = B,
        n_sim_total = 2 * B,

        n_surv = n_surv,
        survival_rate = survival_rate,

        n_surv_plus = n_surv_plus,
        n_surv_minus = n_surv_minus,

        survival_rate_plus = survival_rate_plus,
        survival_rate_minus = survival_rate_minus,

        # Adaptive search settings
        ESS_min = ESS_min,
        d = d,
        max_steps = max_steps,

        # Full adaptive search
        search_results = search_results,

        # Plus boundary
        t_plus = plus_results$t,
        p_plus = plus_results$p_value,
        ESS_plus = plus_results$ESS,
        relative_ESS_plus = plus_results$relative_ESS,

        # Minus boundary
        t_minus = minus_results$t,
        p_minus = minus_results$p_value,
        ESS_minus = minus_results$ESS,
        relative_ESS_minus = minus_results$relative_ESS,

        # Representation and selection region
        A = A,
        y0 = y0,
        gamma = gamma,

        # Contrast coordinates
        c_primary = c_primary,
        c_competitor = c_competitor,

        # Boundary directions
        v_plus = v_plus,
        v_minus = v_minus,

        # Surviving samples at selected reference
        U_surv = U_keep,
        R = R
    )
}