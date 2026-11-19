## This is a working script for general continuous covariates simulations.
## It runs simulation scenarios for:
##   FRR = 0 and FRR = 0.026
##   prevalence scenarios p = 0, 1, 2
##   sample sizes 5000 and 2500

set.seed(1024)

#setwd("/Users/junjiezeng/Desktop/HIV/Logistic Regression/HIV-incidence-recency-heterogeneity")
#setwd("/Users/junji/OneDrive/Desktop/HIV/R_mean_fixed_20261018_165928")

## Use the filenames that actually exist in your folder.
## Your uploaded files are named estimators_mle.R and estimators_2step.R.
source("estimators_mle.R")
source("estimators_2step.R")
source("data_generation_helpers.R")
source("analysis_helpers.R")
source("simulation_validity_diagnostics.R")

if (!require(XSRecency)) {
  devtools::install(
    "/Users/junjiezeng/Desktop/HIV/Logistic Regression/HIV-incidence-recency-heterogeneity/XSRecency-pt-functions"
  )
}

library(data.table)
library(XSRecency)
library(geepack)
library(dplyr)
library(readr)

###############################################################################
## Global simulation settings
###############################################################################

#n_sims <- 500
n_sims <- 1000
n_bootstrap <- 100

tomega_days <- 176
YEAR2DAY <- 365.25

true_frr_vec <- c(1e-10, 0.026)
#true_frr_vec <- c(1e-10)

## p = 0: constant prevalence p(x) = 0.2
## p = 1: correctly specified logistic prevalence
## p = 2: misspecified prevalence model with X^2 in the true DGP
pre_vec <- c(0, 1, 2, 3)
#pre_vec <- c(3)

size_vec <- c("largeSize", "smallSize")
#size_vec <- c("smallSize")

###############################################################################
## Main simulation loop
###############################################################################

for (tfrr in true_frr_vec) {
  
  cat("\n============================================================")
  cat("\ntfrr:", tfrr)
  cat("\n============================================================\n")
  
  t0 <- Sys.time()
  
  phi.func <- get.phi.function(
    tomega_days,
    95.72,
    phi_frr = tfrr
  )
  
  bigT_screen <- 2
  infection.function <- infections.con
  
  for (pre in pre_vec) {
    
    cat("\n------------------------------------------------------------")
    cat("\npre:", pre)
    
    if (pre == 0) {
      cat("  [p(x) = 0.2]")
    } else if (pre == 1) {
      cat("  [logit p(x) = -2 + X + Z]")
    } else if (pre == 2) {
      cat("  [logit p(x) = -2 + X + X*Z + Z; fitted model omits X*Z]")
    }
    
    cat("\n------------------------------------------------------------\n")
    
    for (size in size_vec) {
      
      if (size == "largeSize") {
        cat("\nLargeSize:\n")
        sample_size_screen <- 5000
      } else {
        cat("\nSmallSize:\n")
        sample_size_screen <- 2500
      }
      
      #########################################################################
      ## Generate external FRR studies
      #########################################################################
      
      set.seed(123)
      
      n_long_infect <- 1500
      
      beta_studies <- simulate_beta_studies(
        nsims = n_sims,
        n_long_infect = n_long_infect,
        phi.func = phi.func,
        minT = bigT_screen,
        maxT = 12
      )
      
      set.seed(234)
      omega_studies = simulate_studies(n_sims, phi.func)
      
      #########################################################################
      ## Generate main cross-sectional data
      #########################################################################
      
      set.seed(456)
      
      panel_data_res <- get_panel_data(
        n_sims = n_sims,
        sample_size_screen = sample_size_screen,
        infection.function = infection.function,
        phi.func = phi.func,
        bigT_screen = bigT_screen,
        p = pre
      )
      
      panel_data <- panel_data_res$panel_data
      
      #########################################################################
      ## Clean outcomes for logistic-regression estimators
      #########################################################################
      
      data_clean <- panel_data %>%
        mutate(
          YD = ifelse(pos == 1, ifelse(rpos == 1, 1, NA), 0),
          YRD = ifelse(pos == 1, rpos, NA),
          YDRD = ifelse(!is.na(rpos) & rpos == 1, 1, 0)
        )
      
      #########################################################################
      ## Estimate all estimators
      #########################################################################
      
      set.seed(789)
      
      df_est <- estimate(
        n_sims = n_sims,
        frr = tfrr,
        n_bootstrap = n_bootstrap,
        beta_studies = beta_studies,
        omega_studies = omega_studies
      )
      
      validity <- check_simulation_validity(
        df_est,
        scenario = sprintf(
          "FRR=%g, prevalence=%d, n=%d",
          tfrr, pre, sample_size_screen
        ),
        output_dir = "simulation_validity_reports",
        file_tag = sprintf(
          "frr_%g_pre_%d_n_%d",
          tfrr, pre, sample_size_screen
        )
      )

      cat("\nAll Newton MLE simulations converged: ", isTRUE(all(df_est$converged)))
      
      cat(
        "\nAnyNA two-step log-MSE: ",
        any(is.na(df_est$beta_2step_logmse_1) | is.na(df_est$beta_2step_logmse_2))
      )
      
      t1 <- Sys.time()
      cat("\nTime spent:", t1 - t0, "\n")
      
      #########################################################################
      ## Add bias columns and print summary
      #########################################################################
      
      px_bt0 <- df_est %>%
        mutate(
          bs_mle_0 = beta_mle_0 - beta_0,
          bs_mle_1 = beta_mle_1 - beta_1,
          bs_mle_2 = beta_mle_2 - beta_2,
          
          bs_2step_logmse_1 = beta_2step_logmse_1 - beta_1,
          bs_2step_logmse_2 = beta_2step_logmse_2 - beta_2,
          
          bs_D = beta_D - beta_1,
          bs_2D = beta_2D - beta_2,
          
          bs_RD = beta_RD - beta_1,
          bs_2RD = beta_2RD - beta_2,
          
          bs_DRD = beta_DRD - beta_1,
          bs_2DRD = beta_2DRD - beta_2
        )
      
      get_summary()
    }
  }
}
