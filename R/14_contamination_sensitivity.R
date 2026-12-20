
# ============================================================
# ODAT-R
# Module 14: Contamination Sensitivity Analysis
# Step 1: Single-replication analysis
# ============================================================

#' Perform Contamination Shift Sensitivity Analysis
#'
#' Evaluates the performance of multivariate outlier-detection
#' methods across a specified sequence of contamination shift
#' magnitudes.
#'
#' For each shift value, the function calls
#' [odat_compare_multivariate_methods()] using independently
#' generated reference, calibration, and test datasets.
#' The resulting performance tables are combined into a
#' single data frame for comparison across shift magnitudes.
#'
#' @param shifts Numeric vector of positive, finite contamination
#'   shift magnitudes. Defaults to \code{c(2, 3, 4, 6, 8)}.
#' @param n_reference Number of observations in each reference
#'   dataset. Defaults to 1000.
#' @param n_calibration Number of observations in each calibration
#'   dataset. Defaults to 1000.
#' @param n_test Number of observations in each test dataset.
#'   Defaults to 200.
#' @param p Number of numerical variables. Defaults to 3.
#' @param rho Pairwise correlation used to construct the
#'   equicorrelation covariance matrix. Defaults to 0.5.
#' @param contamination Proportion of test observations to
#'   contaminate. Defaults to 0.05.
#' @param alpha Significance level used by the detection
#'   procedures. Defaults to 0.05.
#' @param variance_threshold Cumulative variance threshold
#'   used for PCA component selection. Defaults to 0.8.
#' @param seed Initial random-number seed. Each shift uses
#'   \code{seed + i}, where \code{i} is its position in the
#'   supplied shift vector. Defaults to 8001.
#'
#' @return An object of class \code{odat_contamination_sensitivity},
#'   containing:
#'   \item{settings}{The tested shift values and simulation
#'   settings, including sample sizes, number of variables,
#'   correlation, contamination proportion, and significance level.}
#'   \item{results}{A combined data frame containing the
#'   performance measures for each detection method at each
#'   contamination shift.}
#'
#' @details
#' The function stops if \code{shifts} is empty, non-numeric,
#' non-finite, or contains non-positive values. Each shift
#' value is evaluated using a separate call to the comparative
#' evaluation function.
#'
#' @examples
#' \dontrun{
#' result <- odat_contamination_sensitivity_once(
#'   shifts = c(2, 4, 6),
#'   n_reference = 100,
#'   n_calibration = 100,
#'   n_test = 50,
#'   p = 3,
#'   seed = 8001
#' )
#' result$results
#' }
#'
#' @export

odat_contamination_sensitivity_once <- function(
    shifts = c(2, 3, 4, 6, 8),
    n_reference = 1000,
    n_calibration = 1000,
    n_test = 200,
    p = 3,
    rho = 0.50,
    contamination = 0.05,
    alpha = 0.05,
    variance_threshold = 0.80,
    seed = 8001
) {
  
  if (!is.numeric(shifts) || length(shifts) == 0 ||
      any(!is.finite(shifts)) || any(shifts <= 0)) {
    stop("Shifts must be positive finite numeric values.")
  }
  
  results <- vector("list", length(shifts))
  
  for (i in seq_along(shifts)) {
    
    cat("\nTesting contamination shift:", shifts[i], "\n")
    
    result <- odat_compare_multivariate_methods(
      n_reference = n_reference,
      n_calibration = n_calibration,
      n_test = n_test,
      p = p,
      rho = rho,
      contamination = contamination,
      shift = shifts[i],
      alpha = alpha,
      variance_threshold = variance_threshold,
      seed = seed + i
    )
    
    performance <- result$performance
    
    performance$Shift <- shifts[i]
    
    results[[i]] <- performance
  }
  
  combined_results <- do.call(rbind, results)
  
  rownames(combined_results) <- NULL
  
  combined_results <- combined_results[
    ,
    c(
      "Shift",
      "Method",
      "Total_Observations",
      "True_Outliers",
      "Detected_Outliers",
      "TP",
      "FP",
      "FN",
      "TN",
      "Sensitivity",
      "Specificity",
      "False_Positive_Rate",
      "Precision",
      "Accuracy",
      "F1_Score"
    )
  ]
  
  output <- list(
    settings = list(
      Shifts = shifts,
      Reference_Size = n_reference,
      Calibration_Size = n_calibration,
      Test_Size = n_test,
      Variables = p,
      Correlation = rho,
      Contamination = contamination,
      Alpha = alpha
    ),
    results = combined_results
  )
  
  class(output) <- "odat_contamination_sensitivity"
  
  cat("\nODAT-R: Contamination sensitivity analysis completed.\n")
  
  return(output)
}


# Module 14: Paired contamination sensitivity analysis

#' Perform Paired Contamination Shift Sensitivity Analysis
#'
#' Evaluates multivariate outlier-detection methods across
#' multiple contamination shift magnitudes using a paired
#' simulation design.
#'
#' A single clean reference dataset is used to construct the
#' PCA reference model, and a separate clean calibration
#' dataset is used to calibrate the PCA orthogonal-distance
#' threshold. One clean test dataset and one set of contaminated
#' observation indices are reused across all shift magnitudes.
#'
#' Contamination is introduced along the first discarded
#' principal component. Five detection methods are evaluated
#' at each shift magnitude.
#'
#' @param shifts Numeric vector of positive, finite contamination
#'   shift magnitudes. Defaults to \code{c(2, 3, 4, 6, 8)}.
#' @param n_reference Number of observations in the reference
#'   dataset. Defaults to 1000.
#' @param n_calibration Number of observations in the calibration
#'   dataset. Defaults to 1000.
#' @param n_test Number of observations in the test dataset.
#'   Defaults to 200.
#' @param p Number of numerical variables. Must be at least 2.
#'   Defaults to 3.
#' @param rho Pairwise correlation used to construct the
#'   equicorrelation covariance matrix. Defaults to 0.5.
#' @param contamination Proportion of test observations to
#'   contaminate. Must be strictly between 0 and 1.
#'   Defaults to 0.05.
#' @param alpha Significance level used by the detection and
#'   calibration procedures. Defaults to 0.05.
#' @param variance_threshold Cumulative variance threshold
#'   used for PCA component selection. Defaults to 0.8.
#' @param seed Random-number seed controlling dataset generation
#'   and selection of contaminated observations. Defaults to 8001.
#'
#' @return A list containing:
#'   \item{settings}{The simulation settings, including shift
#'   values, sample sizes, number of variables, correlation,
#'   contamination proportion, significance level, variance
#'   threshold, and seed.}
#'   \item{reference_model}{The fitted PCA reference model.}
#'   \item{calibration_model}{The calibrated PCA orthogonal-distance
#'   threshold model.}
#'   \item{clean_test_data}{The original uncontaminated test dataset.}
#'   \item{contaminated_indices}{Indices of the test observations
#'   selected for contamination.}
#'   \item{results}{A data frame containing confusion-matrix
#'   counts and performance metrics for each method and shift.}
#'   \item{details}{A list containing the contaminated test data
#'   and detection results for each shift magnitude.}
#'
#' @details
#' The same contaminated observations are used at every shift
#' magnitude, and the reference and calibration models remain
#' unchanged throughout the analysis. At least one test
#' observation is selected for contamination.
#'
#' The function stops if any shift is non-finite or non-positive,
#' if the number of variables or test observations is less than
#' two, if the contamination proportion is not strictly between
#' zero and one, or if the PCA reference model retains all
#' components.
#'
#' @examples
#' \dontrun{
#' result <- odat_contamination_sensitivity_paired_once(
#'   shifts = c(2, 4, 6),
#'   n_reference = 100,
#'   n_calibration = 100,
#'   n_test = 50,
#'   p = 3,
#'   seed = 8001
#' )
#' result$results
#' }
#'
#' @export

odat_contamination_sensitivity_paired_once <- function(
    shifts = c(2, 3, 4, 6, 8),
    n_reference = 1000,
    n_calibration = 1000,
    n_test = 200,
    p = 3,
    rho = 0.50,
    contamination = 0.05,
    alpha = 0.05,
    variance_threshold = 0.80,
    seed = 8001
) {
  
  # 1. Validate inputs
  if (any(!is.finite(shifts)) || any(shifts <= 0)) {
    stop("All shifts must be positive and finite.")
  }
  
  if (p < 2 || n_test < 2 || contamination <= 0 ||
      contamination >= 1) {
    stop("Invalid simulation settings.")
  }
  
  variables <- paste0("X", seq_len(p))
  
  # 2. Generate one clean reference dataset
  reference_sim <- odat_simulate_multivariate(
    n = n_reference,
    p = p,
    contamination = 0,
    rho = rho,
    seed = seed
  )
  
  reference_model <- odat_pca_reference_model(
    data = reference_sim$data,
    variables = variables,
    variance_threshold = variance_threshold,
    scale_data = TRUE
  )
  
  k <- reference_model$components_retained
  
  if (k >= p) {
    stop("At least one PCA component must be excluded.")
  }
  
  # 3. Generate one independent calibration dataset
  calibration_sim <- odat_simulate_multivariate(
    n = n_calibration,
    p = p,
    contamination = 0,
    rho = rho,
    seed = seed + 1
  )
  
  calibration_model <- odat_pca_calibrate_orthogonal(
    reference_model = reference_model,
    calibration_data = calibration_sim$data,
    alpha = alpha
  )
  
  # 4. Generate one clean test dataset
  test_sim <- odat_simulate_multivariate(
    n = n_test,
    p = p,
    contamination = 0,
    rho = rho,
    seed = seed + 2
  )
  
  clean_test_data <- test_sim$data
  
  # 5. Select the same contaminated observations for every shift
  set.seed(seed + 3)
  
  n_contaminated <- max(
    1,
    floor(n_test * contamination + 0.5)
  )
  
  true_outliers <- sample(
    seq_len(n_test),
    size = n_contaminated,
    replace = FALSE
  )
  
  # 6. Obtain the same discarded PCA direction for every shift
  direction <- reference_model$pca_model$rotation[, k + 1]
  
  direction <- direction * reference_model$pca_model$scale
  
  # 7. Store results
  all_results <- list()
  all_details <- list()
  
  for (i in seq_along(shifts)) {
    
    current_shift <- shifts[i]
    
    # Copy the same clean test data
    test_data <- clean_test_data
    
    # Change only the contamination magnitude
    test_data[true_outliers, ] <-
      test_data[true_outliers, ] +
      matrix(
        rep(current_shift * direction, n_contaminated),
        nrow = n_contaminated,
        byrow = TRUE
      )
    
    # 8. Apply all five detection methods
    detection_results <- list(
      
      Classical_MD = odat_detect_mahalanobis(
        data = test_data,
        variables = variables,
        alpha = alpha
      ),
      
      Robust_MCD = odat_detect_robust_mahalanobis(
        data = test_data,
        variables = variables,
        alpha = alpha
      ),
      
      PCA_Score = odat_detect_pca_score(
        data = test_data,
        variables = variables,
        variance_threshold = variance_threshold,
        alpha = alpha,
        scale_data = TRUE
      ),
      
      PCA_OD_Original = odat_detect_pca_orthogonal(
        data = test_data,
        variables = variables,
        variance_threshold = variance_threshold,
        alpha = alpha,
        scale_data = TRUE
      ),
      
      PCA_OD_Calibrated = odat_detect_pca_orthogonal_calibrated(
        data = test_data,
        reference_model = reference_model,
        calibration_model = calibration_model
      )
    )
    
    # 9. Calculate performance measures
    truth <- seq_len(n_test) %in% true_outliers
    
    for (method in names(detection_results)) {
      
      detected <- detection_results[[method]]$results$Outlier
      
      TP <- sum(detected & truth, na.rm = TRUE)
      FP <- sum(detected & !truth, na.rm = TRUE)
      FN <- sum(!detected & truth, na.rm = TRUE)
      TN <- sum(!detected & !truth, na.rm = TRUE)
      
      sensitivity <- if (TP + FN > 0) {
        TP / (TP + FN)
      } else {
        NA_real_
      }
      
      specificity <- if (TN + FP > 0) {
        TN / (TN + FP)
      } else {
        NA_real_
      }
      
      precision <- if (TP + FP > 0) {
        TP / (TP + FP)
      } else {
        NA_real_
      }
      
      accuracy <- (TP + TN) / n_test
      
      F1 <- if (2 * TP + FP + FN > 0) {
        2 * TP / (2 * TP + FP + FN)
      } else {
        NA_real_
      }
      
      all_results[[length(all_results) + 1]] <- data.frame(
        Shift = current_shift,
        Method = method,
        TP = TP,
        FP = FP,
        FN = FN,
        TN = TN,
        Sensitivity = sensitivity,
        Specificity = specificity,
        FPR = 1 - specificity,
        Precision = precision,
        Accuracy = accuracy,
        F1 = F1
      )
    }
    
    # 10. Preserve replication details
    all_details[[i]] <- list(
      shift = current_shift,
      test_data = test_data,
      true_outliers = true_outliers,
      detection_results = detection_results
    )
  }
  
  # 11. Combine results
  results_table <- do.call(rbind, all_results)
  rownames(results_table) <- NULL
  
  return(list(
    settings = list(
      shifts = shifts,
      n_reference = n_reference,
      n_calibration = n_calibration,
      n_test = n_test,
      p = p,
      rho = rho,
      contamination = contamination,
      alpha = alpha,
      variance_threshold = variance_threshold,
      seed = seed
    ),
    reference_model = reference_model,
    calibration_model = calibration_model,
    clean_test_data = clean_test_data,
    contaminated_indices = true_outliers,
    results = results_table,
    details = all_details
  ))
}


# Repeated paired contamination sensitivity analysis

#' Run Repeated Paired Contamination Sensitivity Simulations
#'
#' Performs repeated paired contamination sensitivity analyses
#' across multiple contamination shift magnitudes.
#'
#' Each replication calls
#' [odat_contamination_sensitivity_paired_once()] using a
#' replication-specific seed. The results from successful
#' replications are combined and summarized by contamination
#' shift and detection method.
#'
#' Failed replications are recorded separately with their
#' corresponding error messages.
#'
#' @param B Number of simulation replications. Must be a
#'   positive integer. Defaults to 1000.
#' @param shifts Numeric vector of positive, finite contamination
#'   shift magnitudes. Defaults to \code{c(2, 3, 4, 6, 8)}.
#' @param n_reference Number of observations in each reference
#'   dataset. Defaults to 1000.
#' @param n_calibration Number of observations in each calibration
#'   dataset. Defaults to 1000.
#' @param n_test Number of observations in each test dataset.
#'   Defaults to 200.
#' @param p Number of numerical variables. Defaults to 3.
#' @param rho Pairwise correlation used to construct the
#'   equicorrelation covariance matrix. Defaults to 0.5.
#' @param contamination Proportion of test observations to
#'   contaminate. Defaults to 0.05.
#' @param alpha Significance level used by the detection and
#'   calibration procedures. Defaults to 0.05.
#' @param variance_threshold Cumulative variance threshold
#'   used for PCA component selection. Defaults to 0.8.
#' @param seed Initial random-number seed. Replication \code{b}
#'   uses \code{seed + b}. Defaults to 9000.
#'
#' @return A list containing:
#'   \item{settings}{The simulation settings, including the
#'   number of replications, shift values, sample sizes,
#'   number of variables, correlation, contamination proportion,
#'   significance level, variance threshold, and seed.}
#'   \item{summary}{A data frame containing the mean, standard
#'   deviation, MCSE, and number of valid replications for each
#'   performance metric, shift, and detection method.}
#'   \item{replication_results}{Combined performance results
#'   from all successful replications.}
#'   \item{failures}{A data frame containing failed replication
#'   numbers and corresponding error messages.}
#'   \item{successful_replications}{Number of successful
#'   simulation replications.}
#'
#' @details
#' The function stops if all simulation replications fail.
#' Progress messages are displayed after every 100 replications.
#'
#' The summarized metrics are sensitivity, specificity,
#' false-positive rate, precision, accuracy, and F1 score.
#' MCSE is calculated as the sample standard deviation divided
#' by the square root of the number of valid replications,
#' when at least two valid values are available.
#'
#' @examples
#' \dontrun{
#' result <- odat_run_paired_contamination_sensitivity(
#'   B = 5,
#'   shifts = c(2, 4, 6),
#'   n_reference = 100,
#'   n_calibration = 100,
#'   n_test = 50,
#'   p = 3,
#'   seed = 9000
#' )
#' result$summary
#' }
#'
#' @export

odat_run_paired_contamination_sensitivity <- function(
    B = 1000,
    shifts = c(2, 3, 4, 6, 8),
    n_reference = 1000,
    n_calibration = 1000,
    n_test = 200,
    p = 3,
    rho = 0.50,
    contamination = 0.05,
    alpha = 0.05,
    variance_threshold = 0.80,
    seed = 9000
) {
  
  if (B < 1 || B != as.integer(B)) {
    stop("B must be a positive integer.")
  }
  
  replication_results <- list()
  failures <- list()
  
  for (b in seq_len(B)) {
    
    result <- tryCatch({
      
      simulation <- odat_contamination_sensitivity_paired_once(
        shifts = shifts,
        n_reference = n_reference,
        n_calibration = n_calibration,
        n_test = n_test,
        p = p,
        rho = rho,
        contamination = contamination,
        alpha = alpha,
        variance_threshold = variance_threshold,
        seed = seed + b
      )
      
      current_results <- simulation$results
      current_results$Replication <- b
      
      current_results
      
    }, error = function(e) {
      
      failures[[length(failures) + 1]] <<- data.frame(
        Replication = b,
        Error = conditionMessage(e)
      )
      
      NULL
    })
    
    if (!is.null(result)) {
      replication_results[[length(replication_results) + 1]] <- result
    }
    
    if (b %% 100 == 0) {
      message("Completed replication: ", b, " / ", B)
    }
  }
  
  if (length(replication_results) == 0) {
    stop("All simulation replications failed.")
  }
  
  combined_results <- do.call(rbind, replication_results)
  
  metric_names <- c(
    "Sensitivity",
    "Specificity",
    "FPR",
    "Precision",
    "Accuracy",
    "F1"
  )
  
  summary_list <- list()
  
  groups <- split(
    combined_results,
    interaction(
      combined_results$Shift,
      combined_results$Method,
      drop = TRUE
    )
  )
  
  for (group in groups) {
    
    for (metric in metric_names) {
      
      values <- group[[metric]]
      values <- values[is.finite(values)]
      
      summary_list[[length(summary_list) + 1]] <- data.frame(
        Shift = group$Shift[1],
        Method = group$Method[1],
        Metric = metric,
        Mean = mean(values),
        SD = if (length(values) > 1) sd(values) else NA_real_,
        MCSE = if (length(values) > 1) {
          sd(values) / sqrt(length(values))
        } else {
          NA_real_
        },
        Valid_Replications = length(values)
      )
    }
  }
  
  summary_results <- do.call(rbind, summary_list)
  rownames(summary_results) <- NULL
  
  failure_results <- if (length(failures) > 0) {
    do.call(rbind, failures)
  } else {
    data.frame(
      Replication = integer(0),
      Error = character(0)
    )
  }
  
  return(list(
    settings = list(
      B = B,
      shifts = shifts,
      n_reference = n_reference,
      n_calibration = n_calibration,
      n_test = n_test,
      p = p,
      rho = rho,
      contamination = contamination,
      alpha = alpha,
      variance_threshold = variance_threshold,
      seed = seed
    ),
    summary = summary_results,
    replication_results = combined_results,
    failures = failure_results,
    successful_replications = length(replication_results)
  ))
}

