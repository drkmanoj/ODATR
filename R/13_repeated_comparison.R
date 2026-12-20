
# ============================================================
# ODAT-R
# Module 13: Repeated Comparative Simulation
# Step 1: Single replication wrapper
# ============================================================

#' Perform One Replication of Comparative Evaluation
#'
#' Executes a single comparative evaluation of multivariate
#' outlier-detection methods using independently generated
#' reference, calibration, and test datasets.
#'
#' This function calls [odat_compare_multivariate_methods()]
#' to perform the detection and performance evaluation. It
#' adds a replication identifier to the performance table
#' and arranges the performance measures in a standard order.
#'
#' @param n_reference Number of observations in the reference
#'   dataset. Defaults to 1000.
#' @param n_calibration Number of observations in the calibration
#'   dataset. Defaults to 1000.
#' @param n_test Number of observations in the test dataset.
#'   Defaults to 200.
#' @param p Number of numerical variables. Defaults to 3.
#' @param rho Pairwise correlation used to construct the
#'   equicorrelation covariance matrix. Defaults to 0.5.
#' @param contamination Proportion of test observations to
#'   contaminate. Defaults to 0.05.
#' @param shift Magnitude of the displacement applied to
#'   contaminated observations. Defaults to 8.
#' @param alpha Significance level used by the detection
#'   procedures. Defaults to 0.05.
#' @param variance_threshold Cumulative variance threshold
#'   used for PCA component selection. Defaults to 0.8.
#' @param seed Random-number seed for reproducibility.
#'   Defaults to 7001.
#'
#' @return A list containing:
#'   \item{performance}{A data frame containing the performance
#'   measures for each method, with a replication identifier
#'   equal to 1.}
#'   \item{comparison}{The complete result returned by
#'   [odat_compare_multivariate_methods()]}
#'
#' @examples
#' \dontrun{
#' result <- odat_compare_methods_once(
#'   n_reference = 100,
#'   n_calibration = 100,
#'   n_test = 50,
#'   p = 3,
#'   seed = 7001
#' )
#' result$performance
#' }
#'
#' @export

odat_compare_methods_once <- function(
    n_reference = 1000,
    n_calibration = 1000,
    n_test = 200,
    p = 3,
    rho = 0.50,
    contamination = 0.05,
    shift = 8,
    alpha = 0.05,
    variance_threshold = 0.80,
    seed = 7001
) {
  
  # Run Module 12 comparison
  result <- odat_compare_multivariate_methods(
    n_reference = n_reference,
    n_calibration = n_calibration,
    n_test = n_test,
    p = p,
    rho = rho,
    contamination = contamination,
    shift = shift,
    alpha = alpha,
    variance_threshold = variance_threshold,
    seed = seed
  )
  
  # Extract performance table
  performance <- result$performance
  
  # Attach replication identifier
  performance$Replication <- 1
  
  # Arrange columns
  performance <- performance[
    ,
    c(
      "Replication",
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
  
  return(
    list(
      performance = performance,
      comparison = result
    )
  )
}


# ============================================================
# Step 2: Repeated comparative simulation
# ============================================================

#' Run Repeated Comparative Outlier Detection Simulations
#'
#' Performs repeated comparative evaluations of multivariate
#' outlier-detection methods using independently generated
#' reference, calibration, and test datasets.
#'
#' Each replication calls [odat_compare_methods_once()].
#' Successful performance results are combined, while errors
#' are recorded separately. The function calculates the mean,
#' standard deviation, and Monte Carlo standard error (MCSE)
#' for each performance metric and detection method.
#'
#' @param B Number of simulation replications. Must be a
#'   positive integer. Defaults to 20.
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
#' @param shift Magnitude of the displacement applied to
#'   contaminated observations. Defaults to 8.
#' @param alpha Significance level used by the detection
#'   procedures. Defaults to 0.05.
#' @param variance_threshold Cumulative variance threshold
#'   used for PCA component selection. Defaults to 0.8.
#' @param seed Random-number seed used to initialize the
#'   simulation process. Defaults to 7000.
#'
#' @return An object of class \code{odat_repeated_comparison},
#'   containing:
#'   \item{settings}{Simulation settings, including the requested
#'   number of replications, successful and failed replication
#'   counts, sample sizes, number of variables, correlation,
#'   contamination proportion, shift, and significance level.}
#'   \item{replication_results}{Combined performance results
#'   from successful replications, including replication
#'   identifiers and detection-method metrics.}
#'   \item{summary}{A data frame containing the number of valid
#'   replications, mean, standard deviation, and MCSE for each
#'   performance metric and method.}
#'   \item{failures}{A data frame recording failed replication
#'   numbers and corresponding error messages.}
#'
#' @details
#' The function reports progress after every five replications.
#' It stops if all replications fail. The MCSE is calculated
#' as the sample standard deviation divided by the square root
#' of the number of valid replications, when at least two
#' finite values are available.
#'
#' The summarized performance metrics are sensitivity,
#' specificity, false-positive rate, precision, accuracy,
#' and F1 score.
#'
#' @examples
#' \dontrun{
#' result <- odat_run_repeated_comparison(
#'   B = 5,
#'   n_reference = 100,
#'   n_calibration = 100,
#'   n_test = 50,
#'   p = 3,
#'   seed = 7000
#' )
#' result$summary
#' }
#'
#' @export

odat_run_repeated_comparison <- function(
    B = 20,
    n_reference = 1000,
    n_calibration = 1000,
    n_test = 200,
    p = 3,
    rho = 0.50,
    contamination = 0.05,
    shift = 8,
    alpha = 0.05,
    variance_threshold = 0.80,
    seed = 7000
) {
  
  if (B < 1 || B != as.integer(B)) {
    stop("B must be a positive integer.")
  }
  
  set.seed(seed)
  
  results <- vector("list", B)
  failures <- vector("list", B)
  
  for (b in seq_len(B)) {
    
    tryCatch({
      
      one_result <- odat_compare_methods_once(
        n_reference = n_reference,
        n_calibration = n_calibration,
        n_test = n_test,
        p = p,
        rho = rho,
        contamination = contamination,
        shift = shift,
        alpha = alpha,
        variance_threshold = variance_threshold,
        seed = sample.int(10000000, 1)
      )
      
      results[[b]] <- one_result$performance
      results[[b]]$Replication <- b
      
    }, error = function(e) {
      
      failures[[b]] <<- data.frame(
        Replication = b,
        Error = conditionMessage(e)
      )
      
    })
    
    if (b %% 5 == 0) {
      cat("Completed replication:", b, "of", B, "\n")
    }
  }
  
  successful_results <- Filter(Negate(is.null), results)
  
  if (length(successful_results) == 0) {
    stop("All replications failed.")
  }
  
  replication_results <- do.call(
    rbind,
    successful_results
  )
  
  rownames(replication_results) <- NULL
  
  failed_results <- Filter(Negate(is.null), failures)
  
  if (length(failed_results) > 0) {
    failure_table <- do.call(rbind, failed_results)
  } else {
    failure_table <- data.frame(
      Replication = integer(0),
      Error = character(0)
    )
  }
  
  metrics <- c(
    "Sensitivity",
    "Specificity",
    "False_Positive_Rate",
    "Precision",
    "Accuracy",
    "F1_Score"
  )
  
  methods <- unique(replication_results$Method)
  
  summary_list <- list()
  counter <- 1
  
  for (method in methods) {
    
    method_data <- replication_results[
      replication_results$Method == method,
    ]
    
    for (metric in metrics) {
      
      values <- method_data[[metric]]
      values <- values[is.finite(values)]
      
      summary_list[[counter]] <- data.frame(
        Method = method,
        Metric = metric,
        Valid_Replications = length(values),
        Mean = if (length(values) > 0) mean(values) else NA_real_,
        SD = if (length(values) > 1) sd(values) else NA_real_,
        MCSE = if (length(values) > 1) {
          sd(values) / sqrt(length(values))
        } else {
          NA_real_
        }
      )
      
      counter <- counter + 1
    }
  }
  
  summary_table <- do.call(rbind, summary_list)
  rownames(summary_table) <- NULL
  
  output <- list(
    settings = list(
      Replications = B,
      Successful_Replications = nrow(
        replication_results
      ) / length(methods),
      Failed_Replications = nrow(failure_table),
      Reference_Size = n_reference,
      Calibration_Size = n_calibration,
      Test_Size = n_test,
      Variables = p,
      Correlation = rho,
      Contamination = contamination,
      Shift = shift,
      Alpha = alpha
    ),
    replication_results = replication_results,
    summary = summary_table,
    failures = failure_table
  )
  
  class(output) <- "odat_repeated_comparison"
  
  cat("\nODAT-R: Repeated comparative simulation completed.\n")
  
  return(output)
}
