# ============================================================
# ALGORITHM FOR ONE PAIR
# ============================================================
# REVISE INTERSECTION PART  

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

bdd_algorithm_pair_2 <- function(
    y, df, node_df, csplit, splits, target_node,
    primary_row, competitor_row, sigma, t_grid, B,
    predictors = NULL, seed = 123, tol = 1e-10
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
    # 4. Null boundary directions
    # ----------------------------------------------------------
    v_plus <- boundary_direction(c_competitor + c_primary)
    v_minus <- boundary_direction(c_competitor - c_primary)
    V <- cbind(v_plus,v_minus)
    
    # ----------------------------------------------------------
    # 5. Project U_obs onto closest null boundary line
    # ----------------------------------------------------------
    
    # Projection coefficients
    t_plus <- sum(U_obs * v_plus) / sum(v_plus^2)
    t_minus <- sum(U_obs * v_minus) / sum(v_minus^2)
    
    # Orthogonal projections
    eta_plus <- t_plus * v_plus
    eta_minus <- t_minus * v_minus
    
    # Squared distances
    d_plus <- sum((U_obs - eta_plus)^2)
    d_minus <- sum((U_obs - eta_minus)^2)
    
    # Choose closest null boundary
    if (d_plus <= d_minus) {
        eta0 <- eta_plus
        reference_direction <- "+"
    } else {
        eta0 <- eta_minus
        reference_direction <- "-"
    }
    cat("\n===== REFERENCE DISTRIBUTION =====\n")
    cat("U_obs:", U_obs, "\n")
    cat("eta0:", eta0, "\n")
    cat("v_plus:", v_plus, "\n")
    cat("v_minus:", v_minus, "\n")

    stopifnot(
        all(is.finite(U_obs)),
        all(is.finite(eta0)),
        all(is.finite(v_plus)),
        all(is.finite(v_minus))
    )
    # ----------------------------------------------------------
    # Reference samples: N(eta0, sigma^2 I_2)
    # ----------------------------------------------------------
    U <- matrix(rnorm(2 * B, sd = sigma),ncol = 2)
    U <- sweep(U, 2, eta0, "+")
    
    # Retain samples inside Gamma
    keep <- in_gamma(U, gamma, tol = tol)
    U_keep <- U[keep, , drop = FALSE]
    n_surv <- nrow(U_keep)
    survival_rate <- n_surv / B
    if (n_surv == 0) {
        stop("No Monte Carlo samples survived Gamma.")
    }
  
    # ----------------------------------------------------------
    # 6. Tail indicators
    # ----------------------------------------------------------
    delta_U <- -as.vector(U_keep %*% c_competitor)^2 + as.vector(U_keep %*% c_primary)^2
    R <- as.numeric(delta_U >= delta_obs)

    # Precompute projections
    z_plus <- as.vector(U_keep %*% v_plus)
    z_minus <- as.vector(U_keep %*% v_minus)
    z0 <- as.vector(U_keep %*% eta0)

    # ----------------------------------------------------------
    # 7. Importance sampling over the null
    # ----------------------------------------------------------
    
    p_plus <- numeric(length(t_grid))
    p_minus <- numeric(length(t_grid))
    
    ESS_plus <- numeric(length(t_grid))
    ESS_minus <- numeric(length(t_grid))
    
    relative_ESS_plus <- numeric(length(t_grid))
    relative_ESS_minus <- numeric(length(t_grid))
    
    for (m in seq_along(t_grid)) {
    
        t <- t_grid[m]
    
        # Null parameters
        eta_plus <- t * v_plus
        eta_minus <- t * v_minus
    
        # Log importance weights
        e_plus <- as.vector(
            U_keep %*% (eta_plus - eta0)
        ) / sigma2
    
        e_minus <- as.vector(
            U_keep %*% (eta_minus - eta0)
        ) / sigma2
    
        # Weighted conditional tail probabilities
        p_plus[m] <- weighted_p(R, e_plus)
        p_minus[m] <- weighted_p(R, e_minus)
    
        # ----------------------------------
        # ESS for plus direction
        # ----------------------------------
    
        w_plus <- exp(e_plus - max(e_plus))
        w_plus <- w_plus / sum(w_plus)
    
        ESS_plus[m] <- 1 / sum(w_plus^2)
    
        relative_ESS_plus[m] <- ESS_plus[m] / n_surv
    
        # ----------------------------------
        # ESS for minus direction
        # ----------------------------------
    
        w_minus <- exp(e_minus - max(e_minus))
        w_minus <- w_minus / sum(w_minus)
    
        ESS_minus[m] <- 1 / sum(w_minus^2)
    
        relative_ESS_minus[m] <- ESS_minus[m] / n_surv
    }
        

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
    
    e_LF <- as.vector(U_keep %*% (eta_LF - eta0)) / sigma2
    w_LF <- exp(e_LF - max(e_LF))
    w_LF <- w_LF / sum(w_LF)
    ESS <- 1 / sum(w_LF^2)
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
        ESS_minus = ESS_minus,
        ESS_plus = ESS_plus,
        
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