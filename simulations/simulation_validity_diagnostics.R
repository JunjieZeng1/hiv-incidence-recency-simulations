# Simulation validity diagnostics for the HIV incidence study.
# Diagnostic only: does not change the estimators, random seeds, or summaries.
# N_used_* columns reproduce the inclusion rules of the current summary;
# N_valid_pair uses the stricter positive-SE rule and may differ if SE == 0.
# The five reported methods are MLE, Two-step (log-MSE), LR1, LR2, LR3.
# No gradient-loss two-step estimates are included.

simulation_validity_mapping <- function() {
  data.frame(
    method = rep(c("MLE", "Two-step", "LR1", "LR2", "LR3"), each = 2),
    coefficient = rep(c("X1", "X2"), times = 5),
    est_col = c(
      "beta_mle_1", "beta_mle_2",
      "beta_2step_logmse_1", "beta_2step_logmse_2",
      "beta_D", "beta_2D",
      "beta_RD", "beta_2RD",
      "beta_DRD", "beta_2DRD"
    ),
    se_col = c(
      "se_mle_1", "se_mle_2",
      "se_2step_logmse_1", "se_2step_logmse_2",
      "se_D", "se_2D",
      "se_RD", "se_2RD",
      "se_DRD", "se_2DRD"
    ),
    stringsAsFactors = FALSE
  )
}

simulation_value_issue <- function(x, is_se = FALSE) {
  issue <- rep("", length(x))
  issue[is.na(x) & !is.nan(x)] <- "NA"
  issue[is.nan(x)] <- "NaN"
  issue[is.infinite(x)] <- "Inf"
  if (is_se) issue[is.finite(x) & x <= 0] <- "SE<=0"
  issue
}

check_simulation_validity <- function(df_est, scenario = "", output_dir = NULL,
                                      file_tag = NULL, save_estimates = TRUE) {
  df_est <- as.data.frame(df_est)
  n <- nrow(df_est)
  if (n < 1L) stop("df_est must have at least one simulation replicate")

  mapping <- simulation_validity_mapping()
  missing <- setdiff(unique(c(mapping$est_col, mapping$se_col, "beta_1", "beta_2")), names(df_est))
  if (length(missing) > 0L) {
    stop("Missing required columns in df_est: ", paste(missing, collapse = ", "),
         ". Check the current estimator output names before running the diagnostic.")
  }

  summary_rows <- vector("list", nrow(mapping))
  bad_rows <- list()
  j <- 0L
  valid_pairs <- list()

  for (k in seq_len(nrow(mapping))) {
    m <- mapping[k, ]
    est <- df_est[[m$est_col]]
    se  <- df_est[[m$se_col]]
    truth_col <- if (m$coefficient == "X1") "beta_1" else "beta_2"
    truth <- df_est[[truth_col]]
    if (!is.numeric(est) || !is.numeric(se) || !is.numeric(truth)) {
      stop("Estimates, SE, and true parameter columns must be numeric: ",
           m$est_col, ", ", m$se_col, ", ", truth_col)
    }

    est_finite <- is.finite(est)
    se_valid <- is.finite(se) & se > 0       # Strictly valid standard errors
    se_summary <- is.finite(se) & se >= 0    # Mirrors analysis_helpers.R
    valid_bias <- est_finite & is.finite(truth)
    summary_pair <- valid_bias & se_summary
    paired <- est_finite & se_valid
    valid_pairs[[paste(m$method, m$coefficient, sep = "_")]] <- paired

    summary_rows[[k]] <- data.frame(
      Method = m$method, Coefficient = m$coefficient,
      N_total = n,
      N_valid_est = sum(est_finite),
      N_valid_SE = sum(se_valid),
      N_valid_pair = sum(paired),
      N_used_Bias = sum(valid_bias),
      N_used_SD = sum(est_finite),
      N_used_SEE = sum(summary_pair),
      N_used_COV = sum(summary_pair),
      N_zero_SE = sum(is.finite(se) & se == 0),
      N_invalid_est = sum(!est_finite),
      N_invalid_SE = sum(!se_valid),
      N_invalid_pair = sum(!paired),
      N_NA_est = sum(is.na(est) & !is.nan(est)),
      N_NaN_est = sum(is.nan(est)),
      N_Inf_est = sum(is.infinite(est)),
      N_NA_SE = sum(is.na(se) & !is.nan(se)),
      N_NaN_SE = sum(is.nan(se)),
      N_Inf_SE = sum(is.infinite(se)),
      N_nonpositive_SE = sum(is.finite(se) & se <= 0),
      stringsAsFactors = FALSE
    )

    failed <- which(!paired)
    if (length(failed) > 0L) {
      j <- j + 1L
      bad_rows[[j]] <- data.frame(
        Replication = failed,
        Method = m$method,
        Coefficient = m$coefficient,
        Estimate = est[failed],
        Estimated_SE = se[failed],
        Estimate_issue = simulation_value_issue(est[failed]),
        SE_issue = simulation_value_issue(se[failed], is_se = TRUE),
        stringsAsFactors = FALSE
      )
    }
  }

  summary <- do.call(rbind, summary_rows)
  failures <- if (length(bad_rows)) do.call(rbind, bad_rows) else {
    data.frame(Replication = integer(), Method = character(),
               Coefficient = character(), Estimate = numeric(),
               Estimated_SE = numeric(), Estimate_issue = character(),
               SE_issue = character(), stringsAsFactors = FALSE)
  }

  # Both coefficients and both SEs must be valid for a method-level replicate.
  by_method <- do.call(rbind, lapply(unique(mapping$method), function(method) {
    both <- valid_pairs[[paste(method, "X1", sep = "_")]] &
            valid_pairs[[paste(method, "X2", sep = "_")]]
    data.frame(Method = method, N_total = n, N_valid_both_X1_X2 = sum(both),
               N_invalid_either_coefficient = sum(!both))
  }))
  rownames(by_method) <- NULL

  cat("\n================ SIMULATION VALIDITY AUDIT ================\n")
  if (nzchar(scenario)) cat("Setting: ", scenario, "\n", sep = "")
  cat("Total replicates: ", n, "\n", sep = "")
  cat("\nCounts by estimator and coefficient:\n")
  print(summary[, c("Method", "Coefficient", "N_total", "N_valid_est",
                    "N_valid_SE", "N_valid_pair", "N_invalid_est",
                    "N_invalid_SE")], row.names = FALSE)
  cat("\nReplications used in the CURRENT mean-based summary:\n")
  print(summary[, c("Method", "Coefficient", "N_used_Bias", "N_used_SD",
                    "N_used_SEE", "N_used_COV", "N_zero_SE")],
        row.names = FALSE)
  if (any(summary$N_zero_SE > 0L)) {
    cat("WARNING: Zero estimated SEs are INCLUDED by the existing summary ",
        "(SE >= 0), but FAIL the strict-positive diagnostic (SE > 0).\n", sep = "")
  }
  cat("\nBoth coefficients valid (point estimate + positive finite SE):\n")
  print(by_method, row.names = FALSE)
  if ("converged" %in% names(df_est)) {
    converged <- df_est$converged
    cat("\nMLE convergence flag: ",
        sum(!is.na(converged) & converged == TRUE), " TRUE, ",
        sum(!is.na(converged) & converged == FALSE), " FALSE, ",
        sum(is.na(converged)), " NA\n", sep = "")
  }
  if (nrow(failures) == 0L) {
    cat("\nRESULT: All recorded estimates and SEs are valid across all five methods.\n")
  } else {
    cat("\nRESULT: ", nrow(failures),
        " invalid method-by-coefficient-by-replicate record(s).\n", sep = "")
    cat("First invalid records:\n")
    print(utils::head(failures, 15L), row.names = FALSE)
  }
  cat("===========================================================\n\n")

  if (!is.null(output_dir)) {
    if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
    if (is.null(file_tag)) file_tag <- if (nzchar(scenario)) scenario else "simulation"
    file_tag <- gsub("[^A-Za-z0-9._-]+", "_", file_tag)
    utils::write.csv(summary, file.path(output_dir, paste0(file_tag, "_validity_summary.csv")),
                     row.names = FALSE, na = "NA")
    utils::write.csv(by_method, file.path(output_dir, paste0(file_tag, "_method_success.csv")),
                     row.names = FALSE, na = "NA")
    utils::write.csv(failures, file.path(output_dir, paste0(file_tag, "_invalid_replicates.csv")),
                     row.names = FALSE, na = "NA")
    if (isTRUE(save_estimates)) {
      saveRDS(df_est, file.path(output_dir, paste0(file_tag, "_df_est.rds")))
    }
  }

  invisible(list(summary = summary, method_success = by_method, failures = failures))
}
