# ============================================================
# ALGORITHM FOR ONE PAIR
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

old_algorithm_pair_2 <- function(
    y, df, node_df, csplit, splits, target_node,
    primary_row, competitor_row, sigma, t_grid, B,
    predictors = NULL, seed = 123, tol = 1e-10, param = NULL
) {
    if (!is.null(seed)) set.seed(seed)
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
    # 2. Two-dimensional representation
    # ----------------------------------------------------------
    rep <- make_pair_representation(y, a_primary, a_competitor)
    A <- rep$A
    y0 <- rep$y0
    c_primary <- rep$c_primary
    c_competitor <- rep$c_competitor
    U_obs <- as.vector(crossprod(A, y))
    delta_obs <- -sum(a_competitor * y)^2 + sum(a_primary * y)^2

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
    # 4. Reference samples: N(eta0, sigma^2 I_2)
    # ----------------------------------------------------------
    if (is.null(param)) eta0 <- U_obs else eta0 <- as.vector(crossprod(A, param))
    U <- matrix(rnorm(2 * B, sd = sigma),ncol = 2)
    U <- sweep(U, 2, eta0, "+")

    # Retain samples inside Gamma
    keep <- in_gamma(U, gamma, tol = tol)
    U_keep <- U[keep, , drop = FALSE]
    n_surv <- nrow(U_keep)
    survival_rate <- n_surv / B
  
    # ----------------------------------------------------------
    # 5. Tail indicators
    # ----------------------------------------------------------
    delta_U <- -as.vector(U_keep %*% c_competitor)^2 + as.vector(U_keep %*% c_primary)^2
    R <- as.numeric(delta_U >= delta_obs)

    # ----------------------------------------------------------
    # 6. Null boundary directions
    # ----------------------------------------------------------
    v_plus <- boundary_direction(c_competitor + c_primary)
    v_minus <- boundary_direction(c_competitor - c_primary)

    # Precompute projections
    z_plus <- as.vector(U_keep %*% v_plus)
    z_minus <- as.vector(U_keep %*% v_minus)
    z0 <- as.vector(U_keep %*% eta0)

    # ----------------------------------------------------------
    # 7. Importance sampling over the null
    # ----------------------------------------------------------
    p_plus <- numeric(length(t_grid))
    p_minus <- numeric(length(t_grid))

    for (m in seq_along(t_grid)) {
        t <- t_grid[m]

        # Log importance weights
        e_plus <- (t * z_plus - z0) / sigma2
        e_minus <- (t * z_minus - z0) / sigma2
        
        # Weighted conditional tail probabilities
        p_plus[m] <- weighted_p(R = R,e = e_plus)
        p_minus[m] <- weighted_p(R = R,e = e_minus)}

    # ----------------------------------------------------------
    # 8. Least favorable null
    # ----------------------------------------------------------
    if (max(p_plus) >= max(p_minus)) {
        i <- which.max(p_plus)
        p_value <- p_plus[i]
        t_LF <- t_grid[i]
        eta_LF <- t_LF * v_plus
        direction <- "+"
    } else {
        i <- which.max(p_minus)
        p_value <- p_minus[i]
        t_LF <- t_grid[i]
        eta_LF <- t_LF * v_minus
        direction <- "-"
    }
    
    # ----------------------------------------------------------
    # 9. Effective Sample Size (ESS)
    #    at the least favorable null
    # ----------------------------------------------------------
    # Log importance weights at eta_LF
    e_LF <- as.vector(U_keep %*% (eta_LF - eta0)) / sigma2
    w_LF <- exp(e_LF - max(e_LF))
    
    # Normalize weights
    w_LF <- w_LF / sum(w_LF)
    
    # Effective Sample Size
    ESS <- 1 / sum(w_LF^2)
    
    # Relative ESS among surviving samples
    relative_ESS <- ESS / n_surv

  # ----------------------------------------------------------
  # 10. Return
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
        eta0 = eta0,
        
        # Monte Carlo diagnostics
        n_sim = B,
        n_surv = n_surv,
        survival_rate = survival_rate,
        
        # Null parameter grid
        t_grid = t_grid,
        p_plus = p_plus,
        p_minus = p_minus,
        
        # Representation and selection region
        A = A,
        y0 = y0,
        gamma = gamma,
        
        # Contrast coordinates
        c_primary = c_primary,
        c_competitor = c_competitor,
        
        # Surviving Monte Carlo samples
        U_surv = U_keep,
        R = R
    )
}