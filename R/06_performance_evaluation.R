
# ============================================================
# ODAT-R: Performance Evaluation
# ============================================================

#' Evaluate Outlier Detection Performance
#'
#' Evaluates the performance of an outlier detection method
#' by comparing detected outlier indices with the known
#' true outlier indices.
#'
#' @param detected Integer vector containing the observation
#'   indices identified as outliers by a detection method.
#' @param true_outliers Integer vector containing the known
#'   true outlier observation indices.
#' @param n Positive integer specifying the total number of
#'   observations in the dataset.
#'
#' @return A data frame of class \code{odat_performance}
#'   containing:
#'   \itemize{
#'     \item \code{Total_Observations}: Total observations.
#'     \item \code{True_Outliers}: Number of actual outliers.
#'     \item \code{Detected_Outliers}: Number of detected outliers.
#'     \item \code{TP}: True positives.
#'     \item \code{FP}: False positives.
#'     \item \code{FN}: False negatives.
#'     \item \code{TN}: True negatives.
#'     \item \code{Sensitivity}: Proportion of actual outliers detected.
#'     \item \code{Specificity}: Proportion of actual inliers correctly identified.
#'     \item \code{False_Positive_Rate}: Proportion of actual inliers incorrectly identified.
#'     \item \code{Precision}: Proportion of detected outliers that are true outliers.
#'     \item \code{Accuracy}: Overall proportion of correct classifications.
#'     \item \code{F1_Score}: Harmonic mean of precision and sensitivity.
#'   }
#'
#' @details
#' The function calculates the confusion-matrix components
#' using the supplied observation indices.
#'
#' Duplicate indices are removed before calculating the
#' performance measures. Observation indices must be
#' integers between 1 and \code{n}.
#'
#' If a performance measure has a zero denominator,
#' the function returns \code{NA_real_} for that measure.
#'
#' @examples
#' detected <- c(2, 5, 8, 10)
#' true_outliers <- c(2, 5, 9)
#'
#' performance <- odat_evaluate_detection(
#'   detected = detected,
#'   true_outliers = true_outliers,
#'   n = 10
#' )
#'
#' performance
#'
#' @export

odat_evaluate_detection <- function(
    detected,
    true_outliers,
    n) {
  
  # Validate inputs
  
  if (!is.numeric(n) || length(n) != 1 ||
      is.na(n) || n < 1 || n != as.integer(n)) {
    stop("n must be a positive integer.")
  }
  
  if (anyNA(detected) || anyNA(true_outliers)) {
    stop("Observation indices cannot contain NA.")
  }
  
  if (any(detected != as.integer(detected)) ||
      any(true_outliers != as.integer(true_outliers))) {
    stop("Observation indices must be integers.")
  }
  
  if (any(detected < 1 | detected > n) ||
      any(true_outliers < 1 | true_outliers > n)) {
    stop("Observation indices must be between 1 and n.")
  }
  
  detected <- unique(as.integer(detected))
  true_outliers <- unique(as.integer(true_outliers))
  
  # Calculate confusion matrix counts
  
  TP <- sum(detected %in% true_outliers)
  
  FP <- sum(!detected %in% true_outliers)
  
  FN <- sum(!true_outliers %in% detected)
  
  TN <- n - TP - FP - FN
  
  # Safe rate calculation
  
  safe_divide <- function(a, b) {
    if (b == 0) NA_real_ else a / b
  }
  
  # Performance measures
  
  output <- data.frame(
    
    Total_Observations = n,
    
    True_Outliers = length(true_outliers),
    
    Detected_Outliers = length(detected),
    
    TP = TP,
    
    FP = FP,
    
    FN = FN,
    
    TN = TN,
    
    Sensitivity = safe_divide(TP, TP + FN),
    
    Specificity = safe_divide(TN, TN + FP),
    
    False_Positive_Rate = safe_divide(FP, FP + TN),
    
    Precision = safe_divide(TP, TP + FP),
    
    Accuracy = safe_divide(TP + TN, n),
    
    F1_Score = safe_divide(
      2 * TP,
      2 * TP + FP + FN
    )
  )
  
  class(output) <- c(
    "odat_performance",
    "data.frame"
  )
  
  return(output)
}
