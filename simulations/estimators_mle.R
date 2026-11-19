#' Calculate the joint gradient of betas and gammas
#' @beta, a (p + 1) vector contains betas 
#' @gamma, a (p + 1) vector contains gammas
#' @X, the (n * p) design matrix 
#' @D, a length n vector, indicators of HIV-positive
#' @R, a length n vector, indicators of HIV recent infection
#' @f, a length n vector, estimated value of prevalence
#' @Omega, a number, 
#' @frr, a number, false recency rate
#' @Tstar, threshold of being recent
#' @return_g, if TRUE, return both gradient and hessian, if FALSE, return hessian
gradient_hessian_log_likelihood_joint <- function(beta, gamma, X, D, R, Omega, frr, Tstar, return_g = TRUE){
  X <- as.matrix(X)
  # n x (p+1) design matrix, including intercept
  Z <- cbind(1, X)
  
  # Get all components
  A <- Omega - frr * Tstar
  
  # n x 1 vectors
  e_beta  <- exp(as.vector(Z %*% beta))
  e_gamma <- exp(as.vector(Z %*% gamma))
  f <- e_gamma / (1 + e_gamma)
  a <- A * (1 - f)
  b <- f * frr
  c <- a * e_beta
  
  idx0  <- D == 0
  idx11 <- (D == 1 & R == 1)
  idx01 <- (D == 1 & R == 0)
  
  # Common terms
  d1 <- c + b
  d0 <- f - c - b
  v  <- A * e_beta * (1 / e_gamma)
  
  # --------------------
  # Hessian
  # --------------------
  
  # Hessian betas
  w <- numeric(nrow(Z))
  w[idx11] <-  b[idx11] * c[idx11] / (d1[idx11]^2)
  w[idx01] <- -(f[idx01] - b[idx01]) * c[idx01] / (d0[idx01]^2)
  H_b <- crossprod(Z, Z * w)
  
  # Hessian gammas
  e <- numeric(nrow(Z))
  e[idx0]  <- (-e_gamma / (1 + e_gamma)^2)[idx0]
  e[idx11] <- ((v * frr / (v + frr)^2) + (-e_gamma / (1 + e_gamma)^2))[idx11]
  e[idx01] <- (((-v * (1 - frr)) / ((1 - frr) - v)^2) + (-e_gamma / (1 + e_gamma)^2))[idx01]
  H_g <- crossprod(Z, Z * e)
  
  # Hessian beta-gamma
  h <- numeric(nrow(Z))
  h[idx11] <- ((-v * frr) / (v + frr)^2)[idx11]
  h[idx01] <- ((v * (1 - frr)) / (1 - frr - v)^2)[idx01]
  H_bg <- crossprod(Z, Z * h)
  
  H_gb <- t(H_bg)
  
  H <- rbind(
    cbind(H_b,  H_bg),
    cbind(H_gb, H_g)
  )
  
  # Return both gradient and Hessian
  if (return_g) {
    # gradient betas
    s <- numeric(nrow(Z))
    s[idx11] <-  c[idx11] / d1[idx11]
    s[idx01] <- -c[idx01] / d0[idx01]
    grad_betas <- as.vector(crossprod(Z, s))
    
    # gradient gammas 
    u <- numeric(nrow(Z))
    u[idx0]  <- (-e_gamma / (1 + e_gamma))[idx0]
    u[idx11] <- (((-v) / (frr + v)) + (1 / (1 + e_gamma)))[idx11]
    u[idx01] <- ((v / (1 - frr - v)) + (1 / (1 + e_gamma)))[idx01]
    grad_gammas <- as.vector(crossprod(Z, u))
    
    grad <- c(grad_betas, grad_gammas)
    
    return(list(grad = grad, H = H))
  }
  
  return(H)
}

newton_raphson <- function(beta_init, gamma_init, X, D, R, Omega, frr, Tstar,
                           tol = 1e-8, max_iter = 100, max_step = 5) {
  theta <- as.numeric(c(beta_init, gamma_init))
  beta_len <- length(beta_init)
  gamma_len <- length(gamma_init)
  for (iter in 1:max_iter) {
    out <- gradient_hessian_log_likelihood_joint(theta[1:beta_len], theta[(beta_len + 1):(beta_len + gamma_len)], X, D, R, Omega, frr, Tstar, return_g = TRUE)
    g <- out$grad
    H <- out$H
    
    if (any(!is.finite(g)) || any(!is.finite(H))) {
      return(list(theta = theta, iter = iter, converged = FALSE,
                  reason = "non-finite gradient or Hessian"))
    }
    # convergence check
    if (sqrt(sum(g^2)) < tol) {
      return(list(theta = theta, iter = iter, converged = TRUE,
                  reason = "gradient small"))
    }
    # solve H * step = g
    step <- tryCatch(
      as.numeric(solve(H, g)),
      error = function(e) NULL
    )
    if (is.null(step) || any(!is.finite(step))) {
      return(list(theta = theta, iter = iter, converged = FALSE,
                  reason = "Hessian singular or step not finite"))
    }
    step_norm <- sqrt(sum(step^2))
    if (step_norm > max_step) {
      step <- step * (max_step / step_norm)
    }
    theta_new <- theta - 0.5 * step
    if (any(!is.finite(theta_new))) {
      return(list(theta = theta, iter = iter, converged = FALSE,
                  reason = "theta update became non-finite"))
    }
    theta <- theta_new
  }
  list(theta = theta, iter = max_iter, converged = FALSE,
       reason = "max_iter reached")
}

bootstrap_once_mle <- function(
    df,
    beta_study = NULL,
    omega_study = NULL,
    mdri_df = NULL,
    covars,
    Tstar = 2,
    est_frr = NULL,
    omega_fixed = 214 / 365.25,
    bigT_screen = 2
){
  ###########################################################################
  # 1. Bootstrap FRR estimate
  ###########################################################################
  
  if(!is.null(beta_study)){
    idx_beta <- sample(seq_len(nrow(beta_study)),
                       size = nrow(beta_study),
                       replace = TRUE)
    beta_study_boot <- beta_study[idx_beta, ]
    frr_est <- sum(beta_study_boot$recent) / nrow(beta_study_boot)
  } else {
    frr_est <- est_frr
  }
  
  if(is.null(frr_est)){
    stop("Either beta_study or est_frr must be supplied.")
  }
  
  ###########################################################################
  # 2. Bootstrap MDRI estimate
  ###########################################################################
  
  if(!is.null(omega_study)){
    idx_omega <- sample(seq_len(nrow(omega_study)),
                        size = nrow(omega_study),
                        replace = TRUE)
    omega_study_boot <- omega_study[idx_omega, ]
    
    setnames(omega_study_boot, c("id", "ui", "ri"))
    omega_study_boot[omega_study_boot$ui == 0, "ui"] <- 0.01
    omega_study_boot <- omega_study_boot[which(omega_study_boot$ui <= 2), ]
    
    suppressWarnings(invisible(capture.output(
      omega_fit <- estimate.phi(
        phidat = omega_study_boot,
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
  } else if(!is.null(mdri_df)){
    omega_est <- bootstrap_mdri_once(mdri_df) / 365.25
  } else {
    omega_est <- omega_fixed
  }
  
  ###########################################################################
  # 3. Bootstrap main cross-sectional data
  ###########################################################################
  
  idx <- sample(seq_len(nrow(df)), size = nrow(df), replace = TRUE)
  df_boot <- df[idx, ]
  
  pos <- as.numeric(df_boot$pos)
  rpos <- as.numeric(df_boot$recent_vs_nonrecent)
  
  ###########################################################################
  # 4. Construct design matrix
  ###########################################################################
  
  DM <- model.matrix(
    as.formula(
      paste("pos ~", paste(covars, collapse = " + "))
    ),
    data = df_boot
  )[, -1, drop = FALSE]
  
  ###########################################################################
  # 5. Fit starting models
  ###########################################################################
  
  lrP <- glm(
    as.formula(
      paste("pos ~", paste(covars, collapse = " + "))
    ),
    data = df_boot,
    family = "binomial"
  )
  
  fit_base <- glm(
    as.formula(
      paste("recent_vs_neg ~", paste(covars, collapse = " + "))
    ),
    data = df_boot,
    family = "binomial"
  )
  
  beta_init <- as.numeric(coef(fit_base))
  gamma_init <- as.numeric(coef(lrP))
  
  ###########################################################################
  # 6. Newton-Raphson MLE
  ###########################################################################
  
  fit_mle <- newton_raphson(
    beta_init = beta_init,
    gamma_init = gamma_init,
    X = DM,
    D = pos,
    R = rpos,
    Omega = omega_est,
    frr = frr_est,
    Tstar = Tstar
  )
  
  ###########################################################################
  # 7. Return incidence coefficients only
  ###########################################################################
  
  beta_hat <- fit_mle$theta[1:length(beta_init)]
  names(beta_hat) <- names(coef(fit_base))
  
  return(beta_hat)
}

d2loglik_dalpha_dtheta <- function(beta, gamma, X, D, R, Omega, frr, Tstar){
  X <- as.matrix(X)
  # n x (p+1) design matrix, including intercept
  Z <- cbind(1, X)
  
  # Get all components
  A <- Omega - frr * Tstar
  
  # n x 1 vectors
  e_beta  <- exp(as.vector(Z %*% beta))
  e_gamma <- exp(as.vector(Z %*% gamma))
  v <- e_beta * (1 / e_gamma)
  
  idx11 <- (D == 1 & R == 1)
  idx01 <- (D == 1 & R == 0)
  
  # Common terms
  d1 <- (A * v + frr)^2
  d0 <- (1 - frr - A * v)^2
  c0 <- (1 - frr) * v
  c1 <- frr * v
  e1 <- Omega * v
  e0 <- (Omega - Tstar) * v
  
  # dgamma, domega
  s <- numeric(nrow(Z))
  s[idx11] <- -c1[idx11] / d1[idx11]
  s[idx01] <-  c0[idx01] / d0[idx01]
  b11 <- as.vector(crossprod(Z, s))
  
  # dgamma, dfrr
  u <- numeric(nrow(Z))
  u[idx11] <- e1[idx11] / d1[idx11]
  u[idx01] <- e0[idx01] / d0[idx01]
  b12 <- as.vector(crossprod(Z, u))
  
  B <- rbind(
    cbind(-b11, -b12),
    cbind(b11, b12)
  )
  
  return(B)
}

cov_omega_frr <- function(Omega_var, frr_var){
  c <- rbind(
    cbind(Omega_var, 0),
    cbind(0, frr_var)
  )
  return(c)
}

get_cov_beta_gamma <- function(beta, gamma, X, D, R, Omega, frr, Tstar,Omega_var, frr_var){
  H <- gradient_hessian_log_likelihood_joint(beta, gamma, X, D, R, Omega, frr, Tstar, return_g = FALSE)
  I_inv <- solve(-H)
  B <- d2loglik_dalpha_dtheta(beta, gamma, X, D, R, Omega, frr, Tstar)
  D <- I_inv %*% B
  A <- cov_omega_frr(Omega_var, frr_var)
  return(I_inv + D %*% A %*% t(D))
}