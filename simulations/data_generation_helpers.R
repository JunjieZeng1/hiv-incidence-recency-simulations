get.phi.function = function(window.period, shadow.period, phi_tfrr = NULL, 
                            phi_frr = NULL, phi_norm_mu = NULL, phi_norm_sd = NULL, 
                            phi_norm_div = NULL, phi_pnorm_mu = NULL, phi_pnorm_sd = NULL, 
                            phi_pnorm_div = NULL){
  # Get the gamma parameters and baseline phi function
  params = get.gamma.params(window=window.period/YEAR2DAY, shadow=shadow.period/YEAR2DAY)
  # Set up each type of phi function, will be overwritten
  phi.none = function(t) 1-pgamma(t, shape = params[1], rate = params[2])
  phi.const = function(t) 1-pgamma(t, shape = params[1], rate = params[2])
  phi.norm = function(t) 1-pgamma(t, shape = params[1], rate = params[2])
  phit.pnorm = function(t) 1-pgamma(t, shape = params[1], rate = params[2])
  
  phi.func = phi.none
  
  # Get the phi function with constant FRR either past a certain time
  # or fixed after it hits some value.
  if(!is.null(phi_tfrr) | !is.null(phi_frr)){
    if(!is.null(phi_tfrr)){
      ttime = phi_tfrr
      tval = phi.none(ttime)
    }
    if(!is.null(phi_frr)){
      tau = 12
      tval = phi_frr
      ttime = uniroot(function(t) phi.none(t) - tval, interval=c(0, tau))$root
      cat(ttime)
    }
    phi.const = function(t, ...) phi.none(t)*(t <= ttime) + tval*(t > ttime)
    phi.func = phi.const
  }
  if(!is.null(phi_norm_mu)){
    phi.norm = function(t) phi.const(t) + dnorm(t-phi_norm_mu, mean=0, sd=phi_norm_sd) / phi_norm_div
    phi.func = phi.norm
  }
  if(!is.null(phi_pnorm_mu)){
    phi.pnorm = function(t) phi.const(t) + pnorm(t-phi_pnorm_mu, mean=0, sd=phi_pnorm_sd) / phi_pnorm_div
    phi.func = phi.pnorm
  }
  return(phi.func)
}

simulate_beta_study = function(n_long_infect, phi.func, minT, maxT){
  N = n_long_infect
  inf_times = runif(n=N, min=minT, max=maxT)
  recent = rbinom(n=N, size=1, p=phi.func(inf_times))
  beta_study = data.frame(inf_times=inf_times, recent=recent)
  return(beta_study)
}

simulate_beta_studies = function(nsims, n_long_infect, phi.func, minT, maxT){
  beta_studies = replicate(nsims, simulate_beta_study(n_long_infect, phi.func, minT, maxT),
                           simplify = FALSE)
  
  return(beta_studies)
}

get_panel_data = function(n_sims, sample_size_screen, 
                          infection.function, phi.func, bigT_screen,p=0){
  beta_t_0 <- -3
  beta_t_1 <- 0.7
  beta_t_2 <- 0.3
  
  group_panel_datalist = vector("list", length = n_sims)
  for(i in 1:n_sims){
    if(i %% 200 == 0){
      cat("Generating", i, "th replication\n")
    }
    
    X <- runif(sample_size_screen, min=0, max=1)
    Z <- rbinom(sample_size_screen, size = 1, prob = 0.3)
    incid <- exp(beta_t_0 + X * beta_t_1 + Z * beta_t_2)
    if(p == 0){
      prev <- rep(0.2, length(X))
    }
    if(p == 1){
      prev <- 1 / (1 + exp(-(-2 + X + Z)))
    }
    if(p == 2){
      prev <- 1 / (1 + exp(-(-2 + X + X*Z + Z)))
    }
    if(p == 3){
      prev <- 1 / (1 + exp(-(-2 + X + X^2 + Z)))
    }
    datalist = vector("list", length = length(X))
    for(j in 1:length(X)){
      tmp = generate.data(1, 1, infection.function = infection.function, 
                          baseline_incidence = incid[j], prevalence = prev[j], 
                          rho = NA, phi.func = phi.func, times = 0, 
                          summarize = FALSE)[, c("pos", "rpos")]
      tmp$X = X[j]
      tmp$Z = Z[j]
      tmp$incid = incid[j]
      tmp$prev = prev[j]
      datalist[[j]] <- tmp
    }
    group_panel_data = data.table::rbindlist(datalist)
    group_panel_data$sim = i
    group_panel_datalist[[i]] = group_panel_data
    if(i %% 200 == 0){
      cat("\n")
    }
  }
  group_panel_nsims = data.table::rbindlist(group_panel_datalist)
  return(list(panel_data = group_panel_nsims))
}


