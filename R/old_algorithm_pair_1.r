# ============================================================
# ALGORITHM FOR ONE PAIR
# ============================================================

old_algorithm_pair_1 <- function(y, df, node_df, csplit, splits, target_node,
                             primary_row, competitor_row, sigma, 
                             t_grid = seq(-1000, 1000, length.out = 500), 
                             B = 10000, predictors = NULL, seed = 123, tol = 1e-10) {
    
    set.seed(seed)

    # ----------------------------------------------------------
    # 1. Split contrast vectors
    # ----------------------------------------------------------
    a_primary <- make_a(
    df, node_df, csplit,
    primary_row$var[1],
    primary_row$split[1],
    primary_row$ncat[1]
    )
    
    a_competitor <- make_a(
    df, node_df, csplit,
    competitor_row$var[1],
    competitor_row$split[1],
    competitor_row$ncat[1]
    )
    
    # ----------------------------------------------------------
    # 2. Two-dimensional representation
    # ----------------------------------------------------------
    rep <- make_pair_representation(
    y, a_primary, a_competitor
    )
    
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
        # Generate from N(eta, sigma^2 I_2)
        U <- sweep(sigma_Z,2,eta,"+")
        
        # Check selection event
        keep <- in_gamma(U,gamma,tol = tol)
        keep <- as.logical(keep)
        
        # Number satisfying selection
        n_surv <- sum(keep)
        survival_rate <- n_surv / B
        
        # No surviving samples
        if (n_surv == 0) {
          return(
            list(
              p_value = NA_real_,
              n_surv = 0L,
              survival_rate = 0,
              mc_se = NA_real_
            )
          )
        }
    
        # Retain samples in Gamma
        U_keep <- U[keep, , drop = FALSE]
        
        # Compute statistic
        delta_U <- as.vector(U_keep %*% c_primary)^2 - as.vector(U_keep %*% c_competitor)^2
        
        # Tail indicators
        R <- as.numeric(delta_U >= delta_obs)
        
        # Direct conditional Monte Carlo estimate
        p_value <- mean(R)
        
        # Binomial Monte Carlo standard error,
        # conditional on the number of survivors
        mc_se <- sqrt(p_value * (1 - p_value) / n_surv)
        
        list(p_value = p_value,
             n_surv = n_surv,
             survival_rate = survival_rate,
             mc_se = mc_se)
    }
    
    # ----------------------------------------------------------
    # 7. Simulate every null parameter
    # ----------------------------------------------------------
    # Init
    M <- length(t_grid)
    p_plus <- rep(NA_real_, M)
    p_minus <- rep(NA_real_, M)
    n_surv_plus <- integer(M)
    n_surv_minus <- integer(M)
    survival_rate_plus <- numeric(M)
    survival_rate_minus <- numeric(M)
    mc_se_plus <- rep(NA_real_, M)
    mc_se_minus <- rep(NA_real_, M)
    
    for (m in seq_along(t_grid)) {
        t <- t_grid[m]
        
        # --------------------------------------------------------
        # Plus null boundary
        # --------------------------------------------------------
        
        eta_plus <- t * v_plus
        out_plus <- simulate_null(eta = eta_plus)
        
        p_plus[m] <- out_plus$p_value
        n_surv_plus[m] <- out_plus$n_surv
        survival_rate_plus[m] <- out_plus$survival_rate
        mc_se_plus[m] <- out_plus$mc_se
        
        # --------------------------------------------------------
        # Minus null boundary
        # --------------------------------------------------------
        eta_minus <- t * v_minus
        out_minus <- simulate_null(eta = eta_minus)
        
        p_minus[m] <- out_minus$p_value
        n_surv_minus[m] <- out_minus$n_surv
        survival_rate_minus[m] <- out_minus$survival_rate
        mc_se_minus[m] <- out_minus$mc_se
    }
    
    # ----------------------------------------------------------
    # 8. Least favorable null among estimable grid points
    # ----------------------------------------------------------
    p_all <- c(p_plus, p_minus)
    i_max <- which.max(p_all)
    if (i_max <= M) {

        # Plus direction
        i <- i_max
        p_value <- p_plus[i]
        t_LF <- t_grid[i]
        eta_LF <- t_LF * v_plus
        direction <- "+"
        n_surv_LF <- n_surv_plus[i]
        survival_rate_LF <- survival_rate_plus[i]
        mc_se_LF <- mc_se_plus[i]
    
    } else {
        
        # Minus direction
        i <- i_max - M
        p_value <- p_minus[i]
        t_LF <- t_grid[i]
        eta_LF <- t_LF * v_minus
        direction <- "-"
        n_surv_LF <- n_surv_minus[i]
        survival_rate_LF <- survival_rate_minus[i]
        mc_se_LF <- mc_se_minus[i]
    }
    
    # ----------------------------------------------------------
    # 9. Return
    # ----------------------------------------------------------
    
    list(
        p_value = p_value,
        eta_LF = eta_LF,
        t_LF = t_LF,
        direction = direction,
        
        # MC diagnostics at selected null
        n_surv = n_surv_LF,
        survival_rate = survival_rate_LF,
        mc_se = mc_se_LF,
        
        #Full grid
        t_grid = t_grid,
        p_plus = p_plus,
        p_minus = p_minus,
        
        n_surv_plus = n_surv_plus,
        n_surv_minus = n_surv_minus,
        
        survival_rate_plus = survival_rate_plus,
        survival_rate_minus = survival_rate_minus,
        
        mc_se_plus = mc_se_plus,
        mc_se_minus = mc_se_minus,

        # Observed quantities
        delta_obs = delta_obs,
        U_obs = U_obs,

        # Monte Carlo settings
        n_sim = B,
        n_sim_total = 2 * B * M,

        # Representation
        A = A,
        y0 = y0,
        gamma = gamma,

        # Contrast coordinates
        c_primary = c_primary,
        c_competitor = c_competitor,
        
        # Null boundary directions
        v_plus = v_plus,
        v_minus = v_minus 
    )
}