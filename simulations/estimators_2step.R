get_lambda_2step <- function(
    df,
    est_frr,
    covars = c("X", "Z"),
    recent_vs_neg_var = "YD",
    pos_var = "pos"
){
  ###########################################################################
  # 1. Build formulas
  ###########################################################################
  
  rhs <- paste(covars, collapse = " + ")
  
  formula_recent_vs_neg <- as.formula(
    paste(recent_vs_neg_var, "~", rhs)
  )
  
  formula_prevalence <- as.formula(
    paste(pos_var, "~", rhs)
  )
  
  ###########################################################################
  # 2. Fit first-stage recent-vs-negative model and prevalence model
  ###########################################################################
  
  fit_recent_vs_neg <- glm(
    formula_recent_vs_neg,
    data = df,
    family = "binomial"
  )
  
  fit_prevalence <- glm(
    formula_prevalence,
    data = df,
    family = "binomial"
  )
  
  ###########################################################################
  # 3. Restrict to rows used in recent-vs-negative regression
  ###########################################################################
  
  idx_recent <- as.integer(rownames(model.frame(fit_recent_vs_neg)))
  df_recent <- df[idx_recent, ]
  
  Xmat <- model.matrix(
    as.formula(paste("~", rhs)),
    data = df_recent
  )
  
  ###########################################################################
  # 4. Fitted odds from the two logistic regressions
  ###########################################################################
  
  eta_alpha <- as.numeric(
    predict(fit_recent_vs_neg, newdata = df_recent, type = "link")
  )
  
  eta_gamma <- as.numeric(
    predict(fit_prevalence, newdata = df_recent, type = "link")
  )
  
  ###########################################################################
  # 5. Recovered incidence numerator
  ###########################################################################
  
  lambda_num <- exp(eta_alpha) - est_frr * exp(eta_gamma)
  
  return(list(
    lambda_num = lambda_num,
    Xmat = Xmat,
    df_recent = df_recent,
    fit_recent_vs_neg = fit_recent_vs_neg,
    fit_prevalence = fit_prevalence,
    covars = covars
  ))
}

two_step <- function(
    df,
    est_frr,
    covars = c("X", "Z"),
    loss = c("log_mse", "gradient"),
    recent_vs_neg_var = "YD",
    pos_var = "pos"
){
  loss <- match.arg(loss)
  
  lambda_res <- get_lambda_2step(
    df = df,
    est_frr = est_frr,
    covars = covars,
    recent_vs_neg_var = recent_vs_neg_var,
    pos_var = pos_var
  )
  
  lambda_num <- lambda_res$lambda_num
  Xmat <- lambda_res$Xmat
  df_recent <- lambda_res$df_recent
  fit_recent_vs_neg <- lambda_res$fit_recent_vs_neg
  fit_prevalence <- lambda_res$fit_prevalence
  
  ###########################################################################
  # Loss 1: log-incidence mean squared error
  ###########################################################################
  
  if(loss == "log_mse"){
    
    keep <- is.finite(lambda_num) & lambda_num > 0 & complete.cases(Xmat)
    
    if(sum(keep) <= ncol(Xmat)){
      return(setNames(rep(NA, length(covars)), covars))
    }
    
    X_keep <- Xmat[keep, , drop = FALSE]
    
    if(qr(X_keep)$rank < ncol(X_keep)){
      return(setNames(rep(NA, length(covars)), covars))
    }
    
    y <- log(lambda_num[keep])
    
    fit_proj <- lm.fit(x = X_keep, y = y)
    beta_hat <- coef(fit_proj)
    names(beta_hat) <- colnames(X_keep)
    
    return(beta_hat[names(beta_hat) != "(Intercept)"])
  }
  
  ###########################################################################
  # Loss 2: gradient-based loss
  ###########################################################################
  
  if(loss == "gradient"){
    
    alpha_hat <- coef(fit_recent_vs_neg)
    gamma_hat <- coef(fit_prevalence)
    
    eta_alpha <- as.numeric(
      predict(fit_recent_vs_neg, newdata = df_recent, type = "link")
    )
    
    eta_gamma <- as.numeric(
      predict(fit_prevalence, newdata = df_recent, type = "link")
    )
    
    exp_alpha <- exp(eta_alpha)
    frr_exp_gamma <- est_frr * exp(eta_gamma)
    
    denom <- exp_alpha - frr_exp_gamma
    
    keep <- is.finite(denom) & denom > 0
    
    if(sum(keep) == 0){
      return(setNames(rep(NA, length(covars)), covars))
    }
    
    beta_grad <- sapply(covars, function(v){
      if(!(v %in% names(alpha_hat)) || !(v %in% names(gamma_hat))){
        return(NA_real_)
      }
      
      d_log_lambda <- (
        exp_alpha[keep] * alpha_hat[v] -
          frr_exp_gamma[keep] * gamma_hat[v]
      ) / denom[keep]
      
      mean(d_log_lambda)
    })
    
    return(beta_grad)
  }
}

bootstrap_success_2step <- function(
    df,
    beta_study,
    covars = c("X", "Z"),
    loss = c("log_mse", "gradient"),
    recent_vs_neg_var = "YD",
    pos_var = "pos",
    B = 100,
    max_attempts = 500
){
  loss <- match.arg(loss)
  
  boot_vals <- NULL
  n_success <- 0
  n_attempts <- 0
  
  while (n_success < B && n_attempts < max_attempts) {
    n_attempts <- n_attempts + 1
    
    out <- bootstrap_once_2step(
      df = df,
      beta_study = beta_study,
      covars = covars,
      loss = loss,
      recent_vs_neg_var = recent_vs_neg_var,
      pos_var = pos_var
    )
    
    if (all(is.finite(out))) {
      if (is.null(boot_vals)) {
        boot_vals <- matrix(NA, nrow = length(out), ncol = B)
        rownames(boot_vals) <- names(out)
      }
      n_success <- n_success + 1
      boot_vals[, n_success] <- out
    }
  }
  
  if (n_success < B) {
    warning("Not enough valid bootstrap replicates.")
    return(list(
      boot_vals = boot_vals[, seq_len(n_success), drop = FALSE],
      se = setNames(rep(NA, length(out)), names(out)),
      n_success = n_success,
      n_attempts = n_attempts
    ))
  }
  
  return(list(
    boot_vals = boot_vals,
    se = apply(boot_vals, 1, sd),
    n_success = n_success,
    n_attempts = n_attempts
  ))
}
bootstrap_once_2step <- function(
    df,
    beta_study,
    covars = c("X", "Z"),
    loss = c("log_mse", "gradient"),
    recent_vs_neg_var = "YD",
    pos_var = "pos"
){
  loss <- match.arg(loss)
  
  idx_beta <- sample(seq_len(nrow(beta_study)), size = nrow(beta_study), replace = TRUE)
  beta_study <- beta_study[idx_beta, ]
  beta_est <- sum(beta_study$recent) / nrow(beta_study)
  
  idx <- sample(seq_len(nrow(df)), size = nrow(df), replace = TRUE)
  df_boot <- df[idx, ]
  
  two_step(
    df = df_boot,
    est_frr = beta_est,
    covars = covars,
    loss = loss,
    recent_vs_neg_var = recent_vs_neg_var,
    pos_var = pos_var
  )
}