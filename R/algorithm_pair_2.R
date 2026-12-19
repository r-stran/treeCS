# ======== ALGORITHM 2: SELF-NORMALIZED IMPORTANCE SAMPLING ======== #

# Importance-weighted estimator and MCSE
iw_evaluate <- function(U_keep, R, eta, eta0, sigma2, B, tau, epsilon) {

    n_surv <- nrow(U_keep)

    if (n_surv == 0L)
        return(list(p_value = NA_real_, ESS = 0, relative_ESS = 0,
                    MCSE = NA_real_, admissible = FALSE))

    # Normalized importance weights
    log_w <- as.vector(U_keep %*% (eta - eta0)) / sigma2
    w <- exp(log_w - max(log_w))
    w_norm <- w / sum(w)

    # Selective probability, relative ESS, and MCSE
    p_hat <- sum(w_norm * R)
    ESS <- 1 / sum(w_norm^2)
    relative_ESS <- ESS / B
    MCSE <- sqrt(sum(w_norm^2 * (R - p_hat)^2))

    # Numerical admissibility
    admissible <- is.finite(p_hat) && is.finite(relative_ESS) &&
                  is.finite(MCSE) && relative_ESS >= tau && MCSE <= epsilon

    list(p_value = p_hat, ESS = ESS, relative_ESS = relative_ESS,
         MCSE = MCSE, admissible = admissible)
}


# ======== BOUNDARY SEARCH FOR ONE SPLIT PAIR ======== #

algorithm_pair_2 <- function(
    y, df, node_df, csplit, splits, target_node,
    primary_row, competitor_row, sigma,
    B = 10000, d = 1, tau = 0.2, epsilon = 0.01,
    max_steps = 10000, predictors = NULL, seed = 123, tol = 1e-10
) {
    if (!is.null(seed)) set.seed(seed)
    stopifnot(B >= 1, d > 0, sigma > 0, tau > 0, tau <= 1,
              epsilon > 0, max_steps >= 1)

    sigma2 <- sigma^2

    # 1. Split contrast vectors
    a_primary <- make_a(df, node_df, csplit, primary_row$var[1],
                        primary_row$split[1], primary_row$ncat[1])

    a_competitor <- make_a(df, node_df, csplit, competitor_row$var[1],
                           competitor_row$split[1], competitor_row$ncat[1])

    # 2. Two-dimensional representation
    rep <- make_pair_representation(y, a_primary, a_competitor)
    A <- rep$A
    y0 <- rep$y0
    c_primary <- rep$c_primary
    c_competitor <- rep$c_competitor

    U_obs <- as.vector(crossprod(A, y))
    delta_obs <- sum(a_primary * y)^2 - sum(a_competitor * y)^2

    # 3. Selection region
    gamma <- build_gamma(
        target_node = target_node, df = df, splits = splits, csplit = csplit,
        A = A, y0 = y0, predictors = predictors
    )

    # 4. Null boundary directions
    v_plus <- as.vector(boundary_direction(c_competitor + c_primary))
    v_minus <- as.vector(boundary_direction(c_competitor - c_primary))

    v_plus <- v_plus / sqrt(sum(v_plus^2))
    v_minus <- v_minus / sqrt(sum(v_minus^2))

    # 5. Reference null parameters
    t0_plus <- sum(U_obs * v_plus)
    t0_minus <- sum(U_obs * v_minus)

    eta0_plus <- t0_plus * v_plus
    eta0_minus <- t0_minus * v_minus

    # 6. Reference samples using common Gaussian draws
    sigma_Z <- sigma * matrix(rnorm(2 * B), ncol = 2)

    generate_reference <- function(eta0) {
        U <- sweep(sigma_Z, 2, eta0, "+")
        keep <- as.logical(in_gamma(U, gamma, tol = tol))
        U_keep <- U[keep, , drop = FALSE]
        n_surv <- nrow(U_keep)

        delta_U <- as.vector(U_keep %*% c_primary)^2 -
                   as.vector(U_keep %*% c_competitor)^2
        R <- as.numeric(delta_U >= delta_obs)

        list(U_keep = U_keep, R = R, n_surv = n_surv, survival_rate = n_surv / B)
    }

    ref_plus <- generate_reference(eta0_plus)
    ref_minus <- generate_reference(eta0_minus)

    # 7. Adaptive search along one null boundary
    search_boundary <- function(v, eta0, t0, reference, direction) {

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

        reference_result <- evaluate_null(t = t0, k = 0L, ray = "reference")

        search_ray <- function(sign_t) {
            results <- vector("list", max_steps)
            ray <- if (sign_t == 1) "right" else "left"
            n_eval <- 0L

            for (k in seq_len(max_steps)) {
                t <- t0 + sign_t * k * d
                out <- evaluate_null(t = t, k = k, ray = ray)

                n_eval <- n_eval + 1L
                results[[n_eval]] <- out

                # Stop when relative ESS falls below tau
                if (!is.finite(out$relative_ESS) || out$relative_ESS < tau) break
            }

            do.call(rbind, results[seq_len(n_eval)])
        }

        out <- rbind(reference_result, search_ray(1), search_ray(-1))
        out <- out[order(out$t), , drop = FALSE]
        rownames(out) <- NULL

        out
    }

    # 8. Search both null boundary lines
    plus_results <- search_boundary(v_plus, eta0_plus, t0_plus, ref_plus, "+")
    minus_results <- search_boundary(v_minus, eta0_minus, t0_minus, ref_minus, "-")

    search_results <- rbind(plus_results, minus_results)
    rownames(search_results) <- NULL

    # 9. Numerically admissible parameters
    valid_results <- search_results[
        !is.na(search_results$admissible) & search_results$admissible &
        is.finite(search_results$p_value), , drop = FALSE
    ]

    # 10. Common diagnostics
    diagnostics <- list(
        delta_obs = delta_obs, U_obs = U_obs,

        eta0_plus = eta0_plus, eta0_minus = eta0_minus,
        t0_plus = t0_plus, t0_minus = t0_minus,

        n_sim = B, n_sim_total = 2 * B,
        n_surv_plus = ref_plus$n_surv, n_surv_minus = ref_minus$n_surv,
        survival_rate_plus = ref_plus$survival_rate,
        survival_rate_minus = ref_minus$survival_rate,

        tau = tau, epsilon = epsilon, d = d, max_steps = max_steps,
        search_results = search_results, valid_results = valid_results,

        t_plus = plus_results$t, p_plus = plus_results$p_value,
        ESS_plus = plus_results$ESS, relative_ESS_plus = plus_results$relative_ESS,
        MCSE_plus = plus_results$MCSE,

        t_minus = minus_results$t, p_minus = minus_results$p_value,
        ESS_minus = minus_results$ESS, relative_ESS_minus = minus_results$relative_ESS,
        MCSE_minus = minus_results$MCSE,

        A = A, y0 = y0, gamma = gamma,
        c_primary = c_primary, c_competitor = c_competitor,
        v_plus = v_plus, v_minus = v_minus
    )

    # 11. Handle an empty admissible set
    if (nrow(valid_results) == 0L) {
        warning("No null parameter satisfies rESS >= tau and MCSE <= epsilon.")

        return(c(
            list(
                p_value = NA_real_, eta_LF = c(NA_real_, NA_real_),
                t_LF = NA_real_, direction = NA_character_,
                ESS = NA_real_, relative_ESS = NA_real_, MCSE = NA_real_,
                w_LF = numeric(0),
                eta0 = c(NA_real_, NA_real_), n_surv = NA_integer_,
                survival_rate = NA_real_,
                U_surv = matrix(numeric(0), ncol = 2), R = numeric(0)
            ),
            diagnostics
        ))
    }

    # 12. Least favorable null
    LF <- valid_results[which.max(valid_results$p_value), , drop = FALSE]
    eta_LF <- c(LF$eta_1, LF$eta_2)

    # 13. Corresponding reference distribution
    eta0 <- if (LF$direction == "+") eta0_plus else eta0_minus
    reference <- if (LF$direction == "+") ref_plus else ref_minus

    # 14. Normalized importance weights at eta_LF
    log_w_LF <- as.vector(reference$U_keep %*% (eta_LF - eta0)) / sigma2
    w_LF <- exp(log_w_LF - max(log_w_LF))
    w_LF <- w_LF / sum(w_LF)

    # 15. Return
    c(
        list(
            p_value = LF$p_value, eta_LF = eta_LF,
            t_LF = LF$t, direction = LF$direction,
            ESS = LF$ESS, relative_ESS = LF$relative_ESS,
            MCSE = LF$MCSE, w_LF = w_LF,
            eta0 = eta0, n_surv = reference$n_surv,
            survival_rate = reference$survival_rate,
            U_surv = reference$U_keep, R = reference$R
        ),
        diagnostics
    )
}