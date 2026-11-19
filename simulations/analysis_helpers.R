estimate <- function(
    n_sims = 500,
    frr = 1e-10,
    n_bootstrap = 100,
    beta_studies,
    omega_studies
) {
  
  #############################################################################
  ## True beta values
  #############################################################################
  
  beta_1 <- rep(0.7, n_sims)
  beta_0 <- rep(-3, n_sims)
  beta_2 <- rep(0.3, n_sims)
  
  #############################################################################
  ## MLE storage
  ## Currently left as NA because the MLE block is still commented out below.
  #############################################################################
  
  beta_mle_0 <- rep(NA, n_sims)
  beta_mle_1 <- rep(NA, n_sims)
  beta_mle_2 <- rep(NA, n_sims)
  
  se_mle_0 <- rep(NA, n_sims)
  se_mle_1 <- rep(NA, n_sims)
  se_mle_2 <- rep(NA, n_sims)
  
  converged <- rep(NA, n_sims)
  
  #############################################################################
  ## Logistic-regression estimator storage
  #############################################################################
  
  beta_D <- rep(NA, n_sims)
  se_D <- rep(NA, n_sims)
  
  beta_RD <- rep(NA, n_sims)
  se_RD <- rep(NA, n_sims)
  
  beta_DRD <- rep(NA, n_sims)
  se_DRD <- rep(NA, n_sims)
  
  beta_2D <- rep(NA, n_sims)
  se_2D <- rep(NA, n_sims)
  
  beta_2RD <- rep(NA, n_sims)
  se_2RD <- rep(NA, n_sims)
  
  beta_2DRD <- rep(NA, n_sims)
  se_2DRD <- rep(NA, n_sims)
  
  #############################################################################
  ## Two-step estimator storage: log-MSE loss
  #############################################################################
  
  beta_2step_logmse_1 <- rep(NA, n_sims)
  beta_2step_logmse_2 <- rep(NA, n_sims)
  
  se_2step_logmse_1 <- rep(NA, n_sims)
  se_2step_logmse_2 <- rep(NA, n_sims)
  
  boot_attempts_2step_logmse <- rep(NA, n_sims)
  
  #############################################################################
  ## Main loop over simulation replications
  #############################################################################
  
  for (i in 1:n_sims) {
    
    if (n_sims / i == 2) {
      cat("\nHalf Way \n")
    }
    
    df <- data_clean[sim == i]
    
    X <- df$X
    Z <- df$Z
    
    DM <- as.matrix(cbind(X, Z))
    pos <- as.numeric(df$pos)
    rpos <- as.numeric(df$rpos)
    
    ###########################################################################
    ## Estimate FRR from external beta study
    ###########################################################################
    
    beta_study <- beta_studies[[i]]
    beta_est <- sum(beta_study$recent) / nrow(beta_study)
    # Variance of estimated FRR from the simulated beta study
    frr_var <- beta_est * (1 - beta_est) / nrow(beta_study)
    
    ###########################################################################
    ## Estimate MDRI from external omega study
    ###########################################################################
    
    # omega study 
    omega_study <- omega_studies[[i]]
    setnames(omega_study, c("id", "ui", "ri"))
    omega_study[omega_study$ui == 0, "ui"] = 0.01
    omega_study = omega_study[which(omega_study$ui <= 2), ]
    
    suppressWarnings(invisible(capture.output(omega_fit <- estimate.phi(
      phidat = omega_study,
      maxT = bigT_screen,
      bigT = bigT_screen,
      min_dt = TRUE,
      formula = "ri ~ poly(log(ui), raw = TRUE, degree = 4)",
      family = binomial(link = "logit"),
      use_geese = TRUE,
      plot_phi = FALSE
    )
    )))
    
    omega_est <- as.numeric(omega_fit$omega)
    omega_var <- as.numeric(omega_fit$omega_var)
    ############################################################################
    # MLE Approach
    
    # Prevalence model for gamma initial value
    lrP <- glm(pos ~ X + Z, data = df, family = "binomial")
    
    gamma_init <- as.numeric(coef(lrP))
    
    # Recent-vs-negative model for beta initial value
    fit_base <- glm(YD ~ X + Z, data = df, family = "binomial")
    
    beta_init <- as.numeric(coef(fit_base))
    
    # Newton-Raphson MLE
    fit <- newton_raphson(
      beta_init = beta_init,
      gamma_init = gamma_init,
      X = DM,
      D = pos,
      R = rpos,
      Omega = omega_est,
      frr = beta_est,
      Tstar = 2
    )
    
    converged[i] <- fit$converged
    
    if (isTRUE(fit$converged)) {
      
      beta_mle_0[i] <- fit$theta[1]
      beta_mle_1[i] <- fit$theta[2]
      beta_mle_2[i] <- fit$theta[3]
      
      gamma_mle_0 <- fit$theta[4]
      gamma_mle_1 <- fit$theta[5]
      gamma_mle_2 <- fit$theta[6]
      
      # Analytical variance
      cov_mle <- tryCatch(
        get_cov_beta_gamma(
          beta = fit$theta[1:3],
          gamma = fit$theta[4:6],
          X = DM,
          D = pos,
          R = rpos,
          Omega = omega_est,
          frr = beta_est,
          Tstar = 2,
          Omega_var = omega_var,
          frr_var = frr_var
        ),
        error = function(e) NULL
      )
      
      if (!is.null(cov_mle) && all(is.finite(cov_mle))) {
        se_mle_0[i] <- sqrt(cov_mle[1, 1])
        se_mle_1[i] <- sqrt(cov_mle[2, 2])
        se_mle_2[i] <- sqrt(cov_mle[3, 3])
      }
    }
    ###########################################################################
    ## Logistic Regression Approach
    ###########################################################################
    
    ## LR1: reference group is HIV-negative
    lrD <- glm(YD ~ X + Z, data = df, family = "binomial")
    
    beta_D[i] <- lrD$coefficients[2]
    se_D[i] <- summary(lrD)$coefficients[2, 2]
    
    beta_2D[i] <- lrD$coefficients[3]
    se_2D[i] <- summary(lrD)$coefficients[3, 2]
    
    ## LR2: reference group is long-term HIV infection
    lrRD <- glm(YRD ~ X + Z, data = df, family = "binomial")
    
    beta_RD[i] <- lrRD$coefficients[2]
    se_RD[i] <- summary(lrRD)$coefficients[2, 2]
    
    beta_2RD[i] <- lrRD$coefficients[3]
    se_2RD[i] <- summary(lrRD)$coefficients[3, 2]
    
    ## LR3: reference group is HIV-negative plus long-term HIV infection
    lrDRD <- glm(YDRD ~ X + Z, data = df, family = "binomial")
    
    beta_DRD[i] <- lrDRD$coefficients[2]
    se_DRD[i] <- summary(lrDRD)$coefficients[2, 2]
    
    beta_2DRD[i] <- lrDRD$coefficients[3]
    se_2DRD[i] <- summary(lrDRD)$coefficients[3, 2]
    
    ###########################################################################
    ## Two-Step Approach: log-MSE loss
    ###########################################################################
    
    out_logmse <- two_step(
      df = df,
      est_frr = beta_est,
      covars = c("X", "Z"),
      loss = "log_mse"
    )
    
    beta_2step_logmse_1[i] <- out_logmse["X"]
    beta_2step_logmse_2[i] <- out_logmse["Z"]
    
    boot_res_logmse <- bootstrap_success_2step(
      df = df,
      beta_study = beta_study,
      covars = c("X", "Z"),
      loss = "log_mse",
      B = n_bootstrap,
      max_attempts = 5 * n_bootstrap
    )
    
    boot_attempts_2step_logmse[i] <- boot_res_logmse$n_attempts
    se_2step_logmse_1[i] <- boot_res_logmse$se["X"]
    se_2step_logmse_2[i] <- boot_res_logmse$se["Z"]
  }
  
  #############################################################################
  ## Return estimates
  #############################################################################
  
  df_est <- data.frame(
    beta_0 = beta_0,
    beta_1 = beta_1,
    beta_2 = beta_2,
    
    beta_mle_0 = beta_mle_0,
    beta_mle_1 = beta_mle_1,
    beta_mle_2 = beta_mle_2,
    
    se_mle_0 = se_mle_0,
    se_mle_1 = se_mle_1,
    se_mle_2 = se_mle_2,
    
    beta_2step_logmse_1 = beta_2step_logmse_1,
    beta_2step_logmse_2 = beta_2step_logmse_2,
    se_2step_logmse_1 = se_2step_logmse_1,
    se_2step_logmse_2 = se_2step_logmse_2,
    boot_attempts_2step_logmse = boot_attempts_2step_logmse,
    
    beta_D = beta_D,
    beta_RD = beta_RD,
    beta_DRD = beta_DRD,
    
    se_D = se_D,
    se_RD = se_RD,
    se_DRD = se_DRD,
    
    beta_2D = beta_2D,
    beta_2RD = beta_2RD,
    beta_2DRD = beta_2DRD,
    
    se_2D = se_2D,
    se_2RD = se_2RD,
    se_2DRD = se_2DRD,
    
    converged = converged
  )
  
  return(df_est)
}

###############################################################################
## Mean-based summary helper
###############################################################################

coverage_percent <- function(est, se, truth) {
  valid <- is.finite(est) & is.finite(se) & se >= 0 & is.finite(truth)
  if (!any(valid)) return(NA_real_)
  covered <- est - qnorm(0.975) * se <= truth &
    est + qnorm(0.975) * se >= truth
  mean(covered[valid]) * 100
}

summarize_method <- function(est, se, truth) {
  finite_est <- is.finite(est)
  valid_bias <- finite_est & is.finite(truth)
  valid_se <- is.finite(se) & se >= 0
  valid_pair <- valid_bias & valid_se
  data.frame(
    Bias = if (any(valid_bias)) mean((est - truth)[valid_bias]) else NA_real_,
    SE = if (sum(finite_est) >= 2) sd(est[finite_est]) else NA_real_,
    SEE = if (any(valid_pair)) mean(se[valid_pair]) else NA_real_,
    COV = coverage_percent(est, se, truth)
  )
}

get_summary <- function(results = px_bt0) {
  methods <- c("MLE", "Two-step log-MSE", "LR1", "LR2", "LR3")
  rows <- list()
  for (k in 1:2) {
    estimate_columns <- c(paste0("beta_mle_", k), paste0("beta_2step_logmse_", k),
                          paste0("beta_", if (k == 1) "" else "2", c("D", "RD", "DRD")))
    se_columns <- sub("^beta_", "se_", estimate_columns)
    for (j in seq_along(methods)) {
      rows[[length(rows) + 1L]] <- cbind(
        data.frame(Coefficient = paste0("X", k), Method = methods[j]),
        summarize_method(results[[estimate_columns[j]]], results[[se_columns[j]]],
                         results[[paste0("beta_", k)]])
      )
    }
  }
  summary_table <- do.call(rbind, rows)
  cat("\nBias: mean bias; SE: empirical SD; SEE: mean SE among valid pairs; COV: conditional 95% coverage (%).\n")
  print(summary_table[, c("Coefficient", "Method", "Bias", "SE", "SEE", "COV")], row.names = FALSE)
  invisible(summary_table)
}