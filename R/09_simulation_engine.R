
# =========================================================
# ODAT-R
# Module 09: Simulation Engine
# Function: odat_simulate_detection_once()
# =========================================================

#' Run One Simulation Replication and Evaluate Detection Methods
#'
#' Generates a contaminated multivariate dataset, applies
#' multiple outlier detection methods, and evaluates their
#' performance against the known outlier labels.
#'
#' @param n Integer specifying the number of observations.
#'   Defaults to 200.
#' @param p Integer specifying the number of numerical variables.
#'   Defaults to 3.
#' @param contamination Proportion of observations to contaminate.
#'   Must be in [0, 1). Defaults to 0.05.
#' @param rho Common pairwise correlation between variables.
#'   Must satisfy the constraints of
#'   \code{odat_simulate_multivariate()}. Defaults to 0.5.
#' @param shift Positive mean shift applied to contaminated
#'   observations. Defaults to 4.
#' @param alpha Significance level passed to the detection
#'   methods. Defaults to 0.05.
#' @param seed Optional non-negative integer used to control
#'   simulation reproducibility. Defaults to NULL.
#'
#' @return An object of class \code{odat_simulation_result},
#'   containing:
#'   \itemize{
#'     \item \code{simulation_summary}: Summary of simulation settings.
#'     \item \code{true_outliers}: Observation indices of the
#'       simulated outliers.
#'     \item \code{performance}: Data frame containing the
#'       performance measures and execution status for each
#'       detection method.
#'     \item \code{simulated_data}: Generated contaminated dataset.
#'     \item \code{labels}: Observation-level true-outlier labels.
#'   }
#'
#' @details
#' The function first generates data using
#' \code{odat_simulate_multivariate()}.
#'
#' Five detection methods are evaluated independently:
#' classical Mahalanobis distance, robust Mahalanobis distance,
#' PCA score distance, PCA orthogonal distance, and combined
#' PCA detection.
#'
#' Performance measures are calculated by comparing detected
#' observation indices with the known simulated outlier indices.
#'
#' Errors encountered by individual detection methods are
#' captured and reported in the performance table without
#' interrupting the remaining evaluations.
#'
#' @examples
#' result <- odat_simulate_detection_once(
#'   n = 200,
#'   p = 3,
#'   contamination = 0.05,
#'   rho = 0.5,
#'   shift = 4,
#'   alpha = 0.05,
#'   seed = 123
#' )
#'
#' result$performance
#' result$simulation_summary
#'
#' @seealso \code{\link{odat_simulate_multivariate}},
#'   \code{\link{odat_run_clean_baseline}}
#'
#' @export

odat_simulate_detection_once <- function(
    n = 200,
    p = 3,
    contamination = 0.05,
    rho = 0.50,
    shift = 4,
    alpha = 0.05,
    seed = NULL
) {
  
  # -------------------------------------------------------
  # 1. Generate simulation data
  # -------------------------------------------------------
  
  sim <- odat_simulate_multivariate(
    n = n,
    p = p,
    contamination = contamination,
    rho = rho,
    shift = shift,
    seed = seed
  )
  
  data <- sim$data
  variables <- names(data)
  
  true_outliers <- which(sim$labels$True_Outlier)
  true_n <- length(true_outliers)
  
  # -------------------------------------------------------
  # 2. Define detection methods
  # -------------------------------------------------------
  
  methods <- list(
    
    Classical_Mahalanobis = function() {
      odat_detect_mahalanobis(
        data = data,
        variables = variables,
        alpha = alpha
      )
    },
    
    Robust_Mahalanobis = function() {
      odat_detect_robust_mahalanobis(
        data = data,
        variables = variables,
        alpha = alpha
      )
    },
    
    PCA_Score = function() {
      odat_detect_pca_score(
        data = data,
        variables = variables,
        alpha = alpha,
        scale_data = TRUE
      )
    },
    
    PCA_Orthogonal = function() {
      odat_detect_pca_orthogonal(
        data = data,
        variables = variables,
        alpha = alpha,
        scale_data = TRUE
      )
    },
    
    PCA_Combined = function() {
      odat_detect_pca_combined(
        data = data,
        variables = variables,
        alpha = alpha,
        scale_data = TRUE
      )
    }
  )
  
  # -------------------------------------------------------
  # 3. Execute each method and calculate performance
  # -------------------------------------------------------
  
  evaluate_method <- function(method_name, method_function) {
    
    tryCatch({
      
      detection <- method_function()
      
      if (is.null(detection$outliers) ||
          !"Observation" %in% names(detection$outliers)) {
        stop("Detection output does not contain Observation.")
      }
      
      detected <- unique(
        as.integer(detection$outliers$Observation)
      )
      
      if (anyNA(detected) ||
          any(detected < 1 | detected > n)) {
        stop("Invalid detected observation indices.")
      }
      
      TP <- sum(detected %in% true_outliers)
      FP <- length(detected) - TP
      FN <- true_n - TP
      TN <- n - TP - FP - FN
      
      sensitivity <- if ((TP + FN) > 0) {
        TP / (TP + FN)
      } else {
        NA_real_
      }
      
      specificity <- if ((TN + FP) > 0) {
        TN / (TN + FP)
      } else {
        NA_real_
      }
      
      precision <- if ((TP + FP) > 0) {
        TP / (TP + FP)
      } else {
        NA_real_
      }
      
      fpr <- if ((FP + TN) > 0) {
        FP / (FP + TN)
      } else {
        NA_real_
      }
      
      accuracy <- (TP + TN) / n
      
      f1 <- if (!is.na(precision) &&
                !is.na(sensitivity) &&
                (precision + sensitivity) > 0) {
        2 * precision * sensitivity /
          (precision + sensitivity)
      } else {
        NA_real_
      }
      
      data.frame(
        Method = method_name,
        Status = "Successful",
        TP = TP,
        FP = FP,
        FN = FN,
        TN = TN,
        Sensitivity = sensitivity,
        Specificity = specificity,
        FPR = fpr,
        Precision = precision,
        Accuracy = accuracy,
        F1 = f1,
        Error = NA_character_
      )
      
    }, error = function(e) {
      
      data.frame(
        Method = method_name,
        Status = "Failed",
        TP = NA_integer_,
        FP = NA_integer_,
        FN = NA_integer_,
        TN = NA_integer_,
        Sensitivity = NA_real_,
        Specificity = NA_real_,
        FPR = NA_real_,
        Precision = NA_real_,
        Accuracy = NA_real_,
        F1 = NA_real_,
        Error = conditionMessage(e)
      )
    })
  }
  
  # -------------------------------------------------------
  # 4. Run all methods
  # -------------------------------------------------------
  
  performance <- do.call(
    rbind,
    lapply(names(methods), function(method_name) {
      
      evaluate_method(
        method_name,
        methods[[method_name]]
      )
    })
  )
  
  rownames(performance) <- NULL
  
  # -------------------------------------------------------
  # 5. Return results
  # -------------------------------------------------------
  
  result <- list(
    simulation_summary = sim$summary,
    true_outliers = true_outliers,
    performance = performance,
    simulated_data = data,
    labels = sim$labels
  )
  
  class(result) <- "odat_simulation_result"
  
  cat("ODAT-R: Single-replication evaluation completed.\n")
  
  return(result)
}


# =========================================================
# ODAT-R
# Repeated Clean-Data Baseline Simulation
# =========================================================

#' Evaluate Detection Methods Using Clean-Data Baseline Simulations
#'
#' Runs repeated multivariate simulations without contamination
#' to evaluate the false-positive behaviour of outlier detection
#' methods under clean-data conditions.
#'
#' @param B Integer specifying the number of simulation
#'   replications. Must be at least 2. Defaults to 1000.
#' @param n Integer specifying the sample size for each
#'   replication. Defaults to 200.
#' @param p Integer specifying the number of numerical
#'   variables. Defaults to 3.
#' @param rho Common pairwise correlation between variables.
#'   Defaults to 0.5.
#' @param alpha Significance level passed to the detection
#'   methods. Defaults to 0.05.
#' @param shift Positive mean shift parameter passed to the
#'   simulation engine. Defaults to 4. Although contamination
#'   is fixed at zero in this function, the parameter is
#'   retained in the simulation call.
#' @param seed Non-negative integer specifying the starting
#'   random seed. Each replication uses an incremented seed.
#'   Defaults to 3000.
#'
#' @return An object of class \code{odat_clean_baseline},
#'   containing:
#'   \itemize{
#'     \item \code{settings}: Data frame containing the
#'       simulation settings, including zero contamination.
#'     \item \code{summary}: Method-level summary containing
#'       successful and failed replications, mean FPR,
#'       standard deviation of FPR, Monte Carlo standard error,
#'       and mean false positives.
#'     \item \code{replication_results}: Combined performance
#'       results for individual methods across replications.
#'   }
#'
#' @details
#' Each replication calls \code{odat_simulate_detection_once()}
#' with contamination fixed at zero.
#'
#' The random seed for replication \code{b} is
#' \code{seed + b - 1}.
#'
#' Results from all detection methods are collected and
#' summarized separately. Failed method executions are
#' counted but excluded from the mean FPR and mean false-positive
#' calculations.
#'
#' Progress is reported after every ten replications.
#'
#' @examples
#' baseline <- odat_run_clean_baseline(
#'   B = 20,
#'   n = 100,
#'   p = 3,
#'   rho = 0.5,
#'   alpha = 0.05,
#'   seed = 3000
#' )
#'
#' baseline$summary
#'
#' @seealso \code{\link{odat_simulate_detection_once}},
#'   \code{\link{odat_simulate_multivariate}}
#'
#' @export

odat_run_clean_baseline <- function(
    B = 1000,
    n = 200,
    p = 3,
    rho = 0.50,
    alpha = 0.05,
    shift = 4,
    seed = 3000
) {
  
  # Input validation
  if (length(B) != 1 || !is.numeric(B) ||
      is.na(B) || !is.finite(B) ||
      B < 2 || B != as.integer(B)) {
    stop("'B' must be an integer greater than or equal to 2.")
  }
  
  if (length(seed) != 1 || !is.numeric(seed) ||
      is.na(seed) || !is.finite(seed) ||
      seed < 0 || seed != as.integer(seed)) {
    stop("'seed' must be a non-negative integer.")
  }
  
  all_results <- vector("list", B)
  
  # Repeated simulation
  for (b in seq_len(B)) {
    
    sim_result <- NULL
    
    # Suppress repeated console messages
    invisible(capture.output({
      
      sim_result <- odat_simulate_detection_once(
        n = n,
        p = p,
        contamination = 0,
        rho = rho,
        shift = shift,
        alpha = alpha,
        seed = seed + b - 1
      )
      
    }))
    
    temp <- sim_result$performance
    temp$Replication <- b
    
    all_results[[b]] <- temp
    
    if (b %% 10 == 0) {
      cat("Completed replication:", b, "of", B, "\n")
    }
  }
  
  # Combine all replication results
  results <- do.call(rbind, all_results)
  rownames(results) <- NULL
  
  # Calculate method-wise baseline performance
  method_groups <- split(results, results$Method)
  
  summary_result <- do.call(
    rbind,
    lapply(method_groups, function(x) {
      
      successful <- x$Status == "Successful"
      
      fpr <- x$FPR[successful]
      fp <- x$FP[successful]
      
      data.frame(
        Method = x$Method[1],
        Successful_Replications = sum(successful),
        Failed_Replications = sum(!successful),
        Mean_FPR = mean(fpr),
        SD_FPR = if (length(fpr) > 1) sd(fpr) else NA_real_,
        Monte_Carlo_SE =
          if (length(fpr) > 1) sd(fpr) / sqrt(length(fpr))
        else NA_real_,
        Mean_False_Positives = mean(fp)
      )
    })
  )
  
  rownames(summary_result) <- NULL
  
  # Return results
  output <- list(
    settings = data.frame(
      Replications = B,
      Sample_Size = n,
      Variables = p,
      Contamination = 0,
      Correlation = rho,
      Alpha = alpha
    ),
    summary = summary_result,
    replication_results = results
  )
  
  class(output) <- "odat_clean_baseline"
  
  cat("ODAT-R: Clean-data baseline simulation completed.\n")
  
  return(output)
}

