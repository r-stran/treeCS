# ============================================================
# ALGORITHM: TWO-REFERENCE IMPORTANCE-WEIGHTED BOUNDARY SEARCH
#
# Importance-weighted selective probability
# Plug-in Monte Carlo standard error
# Admissibility: relative_ESS >= tau and MCSE <= epsilon
# ============================================================

# ============================================================
# 1. Importance-weighted estimator and MCSE
# ============================================================
iw_evaluate <- function(U_keep, R, eta, eta0, sigma2, B, tau, epsilon) {
    n_surv <- nrow(U_keep)

    # Handle an empty set of selection-preserving samples
    if (n_surv == 0L)
        return(list(p_value = NA_real_, ESS = 0, relative_ESS = 0,
                    MCSE = NA_real_, admissible = FALSE))

    # Compute log importance weights
    log_w <- as.vector(U_keep %*% (eta - eta0)) / sigma2
    log_w <- log_w - max(log_w)
    w <- exp(log_w)
    w_norm <- w / sum(w)

    # Selective probability estimator
    p_hat <- sum(w_norm * R)

    # ESS and relative ESS normalized by all B reference draws
    ESS <- 1 / sum(w_norm^2)
    relative_ESS <- ESS / B

    # Plug-in MCSE
    MCSE <- sqrt(sum(w_norm^2 * (R - p_hat)^2))

    # Numerical admissibility
    admissible <- (is.finite(p_hat) && is.finite(relative_ESS) &&
                   is.finite(MCSE) && relative_ESS >= tau && MCSE <= epsilon)

    list(p_value = p_hat, ESS = ESS, relative_ESS = relative_ESS,
         MCSE = MCSE, admissible = admissible)
}


# ============================================================
# 2. Boundary search for one split pair
# ============================================================
algorithm_pair_2 <- function(
    y, df, node_df, csplit, splits, target_node,
    primary_row, competitor_row, sigma,
    B = 10000, d = 1, tau = 0.2, epsilon = 0.01,
    max_steps = 10000, predictors = NULL, seed = 123, tol = 1e-10
) {
    if (!is.null(seed)) set.seed(seed)
    stopifnot(B >= 1, d > 0, sigma > 0, tau > 0,
              tau <= 1, epsilon > 0, max_steps >= 1)

    sigma2 <- sigma^2

    # --------------------------------------------------------
    # 1. Construct split contrast vectors
    # --------------------------------------------------------
    a_primary <- make_a(df, node_df, csplit,
                        primary_row$var[1], primary_row$split[1],
                        primary_row$ncat[1])

    a_competitor <- make_a(df, node_df, csplit,
                           competitor_row$var[1], competitor_row$split[1],
                           competitor_row$ncat[1])

    # --------------------------------------------------------
    # 2. Construct the two-dimensional representation
    # --------------------------------------------------------
    rep <- make_pair_representation(y, a_primary, a_competitor)

    A <- rep$A
    y0 <- rep$y0
    c_primary <- rep$c_primary
    c_competitor <- rep$c_competitor

    U_obs <- as.vector(crossprod(A, y))
    delta_obs <- sum(a_primary * y)^2 - sum(a_competitor * y)^2

    # --------------------------------------------------------
    # 3. Construct the selection region
    # --------------------------------------------------------
    gamma <- build_gamma(target_node = target_node, df = df,
                         splits = splits, csplit = csplit,
                         A = A, y0 = y0, predictors = predictors)

    # --------------------------------------------------------
    # 4. Determine the two null boundary directions
    # --------------------------------------------------------
    v_plus <- as.vector(boundary_direction(c_competitor + c_primary))
    v_minus <- as.vector(boundary_direction(c_competitor - c_primary))

    v_plus <- v_plus / sqrt(sum(v_plus^2))
    v_minus <- v_minus / sqrt(sum(v_minus^2))

    # --------------------------------------------------------
    # 5. Construct the reference null parameters
    # --------------------------------------------------------
    t0_plus <- sum(U_obs * v_plus)
    t0_minus <- sum(U_obs * v_minus)

    eta0_plus <- t0_plus * v_plus
    eta0_minus <- t0_minus * v_minus

    # --------------------------------------------------------
    # 6. Generate samples from the reference distributions
    # --------------------------------------------------------

    # Common random numbers for the two references
    Z <- matrix(rnorm(2 * B), ncol = 2)
    sigma_Z <- sigma * Z

    generate_reference <- function(eta0) {
        U <- sweep(sigma_Z, 2, eta0, "+")
        keep <- as.logical(in_gamma(U, gamma, tol = tol))
        U_keep <- U[keep, , drop = FALSE]
        n_surv <- nrow(U_keep)

        # Compute the tail indicators
        delta_U <- as.vector(U_keep %*% c_primary)^2 -
                   as.vector(U_keep %*% c_competitor)^2
        R <- as.numeric(delta_U >= delta_obs)

        list(U_keep = U_keep, R = R, n_surv = n_surv,
             survival_rate = n_surv / B)
    }

    ref_plus <- generate_reference(eta0_plus)
    ref_minus <- generate_reference(eta0_minus)

    # --------------------------------------------------------
    # 7. Adaptive search along one null boundary
    # --------------------------------------------------------
    search_boundary <- function(v, eta0, t0, reference, direction) {

        # Evaluate a candidate null parameter
        evaluate_null <- function(t, k, ray) {
            eta <- t * v

            est <- iw_evaluate(
                U_keep = reference$U_keep, R = reference$R,
                eta = eta, eta0 = eta0, sigma2 = sigma2,
                B = B, tau = tau, epsilon = epsilon
            )

            data.frame(
                direction = direction, ray = ray, k = k, t = t,
                eta_1 = eta[1], eta_2 = eta[2],
                p_value = est$p_value, ESS = est$ESS,
                relative_ESS = est$relative_ESS, MCSE = est$MCSE,
                admissible = est$admissible
            )
        }

        # Evaluate the reference parameter
        reference_result <- evaluate_null(t = t0, k = 0L, ray = "reference")

        # Search along one ray
        search_ray <- function(sign_t) {
            results <- vector("list", max_steps)
            ray <- if (sign_t == 1) "right" else "left"
            n_eval <- 0L

            for (k in seq_len(max_steps)) {
                t <- t0 + sign_t * k * d
                out <- evaluate_null(t = t, k = k, ray = ray)

                n_eval <- n_eval + 1L
                results[[n_eval]] <- out

                # Terminate when relative ESS falls below tau.
                # MCSE is an admissibility criterion only.
                if (!is.finite(out$relative_ESS) || out$relative_ESS < tau)
                    break
            }

            do.call(rbind, results[seq_len(n_eval)])
        }

        # Search both rays
        out <- rbind(reference_result, search_ray(1), search_ray(-1))
        out <- out[order(out$t), , drop = FALSE]
        rownames(out) <- NULL

        out
    }

    # --------------------------------------------------------
    # 8. Search both null boundary lines
    # --------------------------------------------------------
    plus_results <- search_boundary(
        v = v_plus, eta0 = eta0_plus, t0 = t0_plus,
        reference = ref_plus, direction = "+"
    )

    minus_results <- search_boundary(
        v = v_minus, eta0 = eta0_minus, t0 = t0_minus,
        reference = ref_minus, direction = "-"
    )

    search_results <- rbind(plus_results, minus_results)
    rownames(search_results) <- NULL

    # --------------------------------------------------------
    # 9. Identify numerically admissible parameters
    # --------------------------------------------------------
    valid_results <- search_results[
        !is.na(search_results$admissible) &
        search_results$admissible &
        is.finite(search_results$p_value), , drop = FALSE
    ]

    # --------------------------------------------------------
    # 10. Construct common output and diagnostics
    # --------------------------------------------------------
    diagnostics <- list(

        # Observed quantities
        delta_obs = delta_obs, U_obs = U_obs,

        # Reference parameters
        eta0_plus = eta0_plus, eta0_minus = eta0_minus,
        t0_plus = t0_plus, t0_minus = t0_minus,

        # Monte Carlo diagnostics
        n_sim = B, n_sim_total = 2 * B,
        n_surv_plus = ref_plus$n_surv, n_surv_minus = ref_minus$n_surv,
        survival_rate_plus = ref_plus$survival_rate,
        survival_rate_minus = ref_minus$survival_rate,

        # Search settings
        tau = tau, epsilon = epsilon, d = d, max_steps = max_steps,

        # Complete search diagnostics
        search_results = search_results, valid_results = valid_results,

        # Plus boundary
        t_plus = plus_results$t, p_plus = plus_results$p_value,
        ESS_plus = plus_results$ESS,
        relative_ESS_plus = plus_results$relative_ESS,
        MCSE_plus = plus_results$MCSE,

        # Minus boundary
        t_minus = minus_results$t, p_minus = minus_results$p_value,
        ESS_minus = minus_results$ESS,
        relative_ESS_minus = minus_results$relative_ESS,
        MCSE_minus = minus_results$MCSE,

        # Representation and selection region
        A = A, y0 = y0, gamma = gamma,

        # Contrast coordinates
        c_primary = c_primary, c_competitor = c_competitor,

        # Boundary directions
        v_plus = v_plus, v_minus = v_minus
    )

    # --------------------------------------------------------
    # 11. Handle an empty admissible set
    # --------------------------------------------------------
    if (nrow(valid_results) == 0L) {
        warning("No null parameter satisfies ",
                "rESS >= tau and MCSE <= epsilon.")

        return(c(
            list(
                p_value = NA_real_, eta_LF = c(NA_real_, NA_real_),
                t_LF = NA_real_, direction = NA_character_,
                ESS = NA_real_, relative_ESS = NA_real_,
                MCSE = NA_real_, w_LF = numeric(0)
            ),
            diagnostics
        ))
    }

    # --------------------------------------------------------
    # 12. Estimate the least-favorable null parameter
    # --------------------------------------------------------
    LF <- valid_results[which.max(valid_results$p_value), , drop = FALSE]
    eta_LF <- c(LF$eta_1, LF$eta_2)

    # --------------------------------------------------------
    # 13. Identify the corresponding reference distribution
    # --------------------------------------------------------
    if (LF$direction == "+") {
        eta0 <- eta0_plus
        reference <- ref_plus
    } else {
        eta0 <- eta0_minus
        reference <- ref_minus
    }

    # --------------------------------------------------------
    # 14. Compute normalized importance weights at eta_LF
    # --------------------------------------------------------
    log_w_LF <- as.vector(reference$U_keep %*% (eta_LF - eta0)) / sigma2
    log_w_LF <- log_w_LF - max(log_w_LF)
    w_LF <- exp(log_w_LF)
    w_LF <- w_LF / sum(w_LF)

    # --------------------------------------------------------
    # 15. Return inference results and diagnostics
    # --------------------------------------------------------
    c(
        list(
            # Selective inference
            p_value = LF$p_value, eta_LF = eta_LF,
            t_LF = LF$t, direction = LF$direction,

            # Importance sampling diagnostics
            ESS = LF$ESS, relative_ESS = LF$relative_ESS,
            MCSE = LF$MCSE, w_LF = w_LF,

            # Corresponding reference distribution
            eta0 = eta0, n_surv = reference$n_surv,
            survival_rate = reference$survival_rate,

            # Selection-preserving samples
            U_surv = reference$U_keep, R = reference$R
        ),
        diagnostics
    )
}