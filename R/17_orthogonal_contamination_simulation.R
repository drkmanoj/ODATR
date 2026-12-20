

#' Perform One Orthogonal Contamination Comparative Simulation
#'
#' Generates reference, calibration, and test datasets and
#' compares five multivariate outlier-detection methods under
#' orthogonal contamination.
#'
#' Artificial outliers are introduced along a discarded
#' principal component direction using
#' [odat_simulate_orthogonal_contamination()].
#'
#' Classical Mahalanobis Distance, Robust MCD, PCA Score
#' Distance, and Original PCA Orthogonal Distance use common
#' reference models. Calibrated PCA Orthogonal Distance uses
#' a separate PCA reference model and calibration dataset.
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
#' @param orthogonal_shift Magnitude of the displacement applied
#'   along the discarded PCA component direction. Defaults to 4.
#' @param alpha Significance level used by the detection and
#'   calibration procedures. Defaults to 0.05.
#' @param variance_threshold Cumulative variance threshold
#'   used for PCA component selection. Defaults to 0.8.
#' @param mcd_alpha Coverage proportion used in robust MCD
#'   estimation. Defaults to 0.5.
#' @param seed Optional random-number seed. If supplied,
#'   related seed values are used for generating the reference,
#'   calibration, and test datasets. Defaults to NULL.
#'
#' @return A list containing:
#'   \item{performance}{A data frame containing confusion-matrix
#'   counts and performance metrics for each detection method,
#'   including sensitivity, specificity, precision,
#'   false-positive rate, accuracy, and F1 score.}
#'   \item{true_outlier_count}{Number of actual outliers in
#'   the simulated test dataset.}
#'   \item{detection_counts}{Named vector containing the number
#'   of observations detected as outliers by each method.}
#'   \item{status}{Character value indicating successful
#'   completion of the comparison.}
#'
#' @details
#' The reference and calibration datasets are generated
#' without contamination. The test dataset is generated
#' using the specified contamination proportion and
#' orthogonal shift magnitude.
#'
#' All five detection methods are evaluated on the same
#' test dataset using the known simulated outlier labels.
#'
#' @examples
#' \dontrun{
#' result <- odat_orthogonal_comparison_once(
#'   n_reference = 100,
#'   n_calibration = 100,
#'   n_test = 50,
#'   p = 3,
#'   seed = 17001
#' )
#' result$performance
#' }
#'
#' @export

odat_orthogonal_comparison_once <- function(
    n_reference = 1000,
    n_calibration = 1000,
    n_test = 200,
    p = 3,
    rho = 0.50,
    contamination = 0.05,
    orthogonal_shift = 4,
    alpha = 0.05,
    variance_threshold = 0.80,
    mcd_alpha = 0.50,
    seed = NULL
) {
  
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  # 1. Generate independent clean reference data
  reference_data <- odat_simulate_multivariate(
    n = n_reference,
    p = p,
    contamination = 0,
    rho = rho,
    seed = if (!is.null(seed)) seed + 1 else NULL
  )
  
  variables <- paste0("X", seq_len(p))
  
  # 2. Fit PCA reference model
  pca_reference <- odat_pca_reference_model(
    data = reference_data$data,
    variables = variables,
    variance_threshold = variance_threshold,
    scale_data = TRUE
  )
  
  # 3. Fit common reference models
  common_model <- odat_fit_common_reference_models(
    reference_data = reference_data$data,
    variables = variables,
    variance_threshold = variance_threshold,
    alpha = alpha,
    mcd_alpha = mcd_alpha,
    scale_data = TRUE
  )
  
  # 4. Generate independent clean calibration data
  calibration_data <- odat_simulate_multivariate(
    n = n_calibration,
    p = p,
    contamination = 0,
    rho = rho,
    seed = if (!is.null(seed)) seed + 2 else NULL
  )
  
  # 5. Calibrate PCA Orthogonal Distance
  calibration_model <- odat_pca_calibrate_orthogonal(
    reference_model = pca_reference,
    calibration_data = calibration_data$data,
    alpha = alpha
  )
  
  # 6. Generate orthogonally contaminated test data
  test_data <- odat_simulate_orthogonal_contamination(
    reference_model = pca_reference,
    n = n_test,
    contamination = contamination,
    orthogonal_shift = orthogonal_shift,
    seed = if (!is.null(seed)) seed + 3 else NULL
  )
  
  # 7. Apply five detection methods
  detection_results <- list(
    "Classical MD" = odat_detect_md_reference(
      test_data$data, common_model
    ),
    "Robust MCD" = odat_detect_mcd_reference(
      test_data$data, common_model
    ),
    "PCA Score" = odat_detect_pca_score_reference(
      test_data$data, common_model
    ),
    "Original PCA OD" = odat_detect_pca_od_reference(
      test_data$data, common_model
    ),
    "Calibrated PCA OD" = odat_detect_pca_orthogonal_calibrated(
      data = test_data$data,
      reference_model = pca_reference,
      calibration_model = calibration_model
    )
  )
  
  # 8. Evaluate performance
  true_outliers <- test_data$labels$True_Outlier
  
  evaluate_one <- function(result, method) {
    
    predicted <- as.logical(result$results$Outlier)
    
    TP <- sum(predicted & true_outliers)
    FP <- sum(predicted & !true_outliers)
    FN <- sum(!predicted & true_outliers)
    TN <- sum(!predicted & !true_outliers)
    
    data.frame(
      Method = method,
      TP = TP,
      FP = FP,
      FN = FN,
      TN = TN,
      Sensitivity = ifelse(TP + FN > 0, TP/(TP + FN), NA),
      Specificity = ifelse(TN + FP > 0, TN/(TN + FP), NA),
      Precision = ifelse(TP + FP > 0, TP/(TP + FP), NA),
      FPR = ifelse(TN + FP > 0, FP/(TN + FP), NA),
      Accuracy = (TP + TN)/length(true_outliers),
      F1_Score = ifelse(
        2 * TP + FP + FN > 0,
        2 * TP/(2 * TP + FP + FN),
        NA
      )
    )
  }
  
  performance <- do.call(
    rbind,
    Map(evaluate_one, detection_results, names(detection_results))
  )
  
  rownames(performance) <- NULL
  
  return(list(
    performance = performance,
    true_outlier_count = sum(true_outliers),
    detection_counts = sapply(
      detection_results,
      function(x) sum(x$results$Outlier)
    ),
    status = "Success"
  ))
}



#' Run Repeated Orthogonal Contamination Simulations
#'
#' Performs repeated comparative simulations to evaluate
#' multivariate outlier-detection methods under orthogonal
#' contamination.
#'
#' Each replication calls [odat_orthogonal_comparison_once()]
#' using a replication-specific random-number seed. Successful
#' results are retained, while errors are recorded internally
#' as failed replications.
#'
#' The function calculates mean sensitivity, specificity,
#' precision, false-positive rate, accuracy, and F1 score
#' for each detection method across successful replications.
#'
#' @param B Number of simulation replications. Defaults to 100.
#' @param seed Initial random-number seed. Replication
#'   \code{b} uses \code{seed + b}. Defaults to 18000.
#' @param ... Additional arguments passed to
#'   [odat_orthogonal_comparison_once()], including reference,
#'   calibration, and test sample sizes, number of variables,
#'   correlation, contamination proportion, orthogonal shift,
#'   significance level, variance threshold, and MCD coverage.
#'
#' @return A list containing:
#'   \item{summary}{A data frame containing the mean sensitivity,
#'   specificity, precision, false-positive rate, accuracy,
#'   and F1 score for each detection method.}
#'   \item{replications}{A combined data frame containing
#'   performance results from successful replications,
#'   including replication identifiers.}
#'   \item{total_replications}{Total number of requested
#'   simulation replications.}
#'   \item{successful_replications}{Number of successful
#'   simulation replications.}
#'   \item{failed_replications}{Number of failed simulation
#'   replications.}
#'
#' @details
#' Errors occurring during individual replications are caught
#' and marked with status \code{"Failed"}. Only successful
#' replications are included in the combined performance
#' results and summary table.
#'
#' The summary statistics are arithmetic means calculated
#' across successful replications for each detection method.
#'
#' @examples
#' \dontrun{
#' result <- odat_run_repeated_orthogonal(
#'   B = 5,
#'   seed = 18000,
#'   n_reference = 100,
#'   n_calibration = 100,
#'   n_test = 50,
#'   p = 3
#' )
#' result$summary
#' }
#'
#' @export


odat_run_repeated_orthogonal <- function(
    B = 100,
    seed = 18000,
    ...
) {
  
  results <- vector("list", B)
  
  for (b in seq_len(B)) {
    
    results[[b]] <- tryCatch({
      
      odat_orthogonal_comparison_once(
        ...,
        seed = seed + b
      )
      
    }, error = function(e) {
      
      list(
        status = "Failed",
        error = conditionMessage(e)
      )
      
    })
    
  }
  
  successful <- vapply(
    results,
    function(x) identical(x$status, "Success"),
    logical(1)
  )
  
  performance <- do.call(
    rbind,
    lapply(which(successful), function(i) {
      
      x <- results[[i]]$performance
      x$Replication <- i
      x
      
    })
  )
  
  summary_table <- aggregate(
    cbind(
      Sensitivity, Specificity, Precision,
      FPR, Accuracy, F1_Score
    ) ~ Method,
    data = performance,
    FUN = mean
  )
  
  return(list(
    summary = summary_table,
    replications = performance,
    total_replications = B,
    successful_replications = sum(successful),
    failed_replications = sum(!successful)
  ))
}
