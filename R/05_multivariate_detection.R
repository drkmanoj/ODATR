
# ============================================================
# ODAT-R: Multivariate Outlier Detection
# Method 1: Classical Mahalanobis Distance
# File: 05_multivariate_detection.R
# ============================================================

#' Detect Multivariate Outliers Using Mahalanobis Distance
#'
#' Identifies potential multivariate outliers using the
#' classical Mahalanobis distance and a chi-square reference
#' distribution.
#'
#' @param data A data frame containing numerical variables.
#' @param variables Optional character vector specifying the
#'   numerical variables to be included. If NULL, all numerical
#'   variables in the data frame are selected.
#' @param alpha Significance level for the chi-square cutoff.
#'   Must be a single value between 0 and 1. Defaults to 0.05.
#'
#' @return An object of class \code{odat_multivariate_detection},
#'   containing:
#'   \itemize{
#'     \item \code{method}: Detection method name.
#'     \item \code{variables}: Selected variables.
#'     \item \code{center}: Estimated variable means.
#'     \item \code{covariance_matrix}: Sample covariance matrix.
#'     \item \code{summary}: Summary of observations, variables,
#'       exclusions, cutoff, and detected outliers.
#'     \item \code{results}: Observation-level Mahalanobis
#'       distances, squared distances, p-values, status, and
#'       outlier indicators.
#'     \item \code{outliers}: Observations classified as outliers.
#'   }
#'
#' @details
#' The function calculates the classical Mahalanobis distance
#' using the sample mean vector and sample covariance matrix
#' of complete, finite observations.
#'
#' Observations with missing or non-finite values are excluded
#' from distance calculations but retained in the results with
#' their corresponding status.
#'
#' The squared Mahalanobis distances are compared with the
#' upper chi-square quantile using degrees of freedom equal
#' to the number of selected variables.
#'
#' The function requires more valid observations than selected
#' variables and a non-singular, positive-definite covariance
#' matrix.
#'
#' @examples
#' data <- data.frame(
#'   X1 = c(10, 11, 12, 13, 14, 15, 16, 100),
#'   X2 = c(20, 21, 19, 22, 23, 20, 24, 150)
#' )
#'
#' result <- odat_detect_mahalanobis(data)
#' result$summary
#' result$outliers
#'
#' @export

odat_detect_mahalanobis <- function(data,
                                    variables = NULL,
                                    alpha = 0.05) {
  
  # ----------------------------------------------------------
  # 1. Validate input data
  # ----------------------------------------------------------
  
  if (!is.data.frame(data)) {
    stop("Data must be supplied as a data frame.")
  }
  
  if (nrow(data) == 0) {
    stop("Dataset contains no observations.")
  }
  
  if (is.null(variables)) {
    
    variables <- names(data)[
      vapply(data, is.numeric, logical(1))
    ]
  }
  
  if (length(variables) < 2) {
    stop("At least two numerical variables are required.")
  }
  
  if (anyNA(variables) ||
      anyDuplicated(variables)) {
    stop("Variable names must be unique and non-missing.")
  }
  
  if (!all(variables %in% names(data))) {
    stop("One or more selected variables do not exist.")
  }
  
  if (!all(vapply(
    data[variables],
    function(x) is.numeric(x) && !is.complex(x),
    logical(1)
  ))) {
    stop("All selected variables must be real numerical variables.")
  }
  
  if (!is.numeric(alpha) ||
      length(alpha) != 1 ||
      is.na(alpha) ||
      !is.finite(alpha) ||
      alpha <= 0 ||
      alpha >= 1) {
    stop("alpha must be between 0 and 1.")
  }
  
  # ----------------------------------------------------------
  # 2. Extract selected numerical variables
  # ----------------------------------------------------------
  
  x <- as.matrix(data[, variables, drop = FALSE])
  
  n_total <- nrow(x)
  p <- ncol(x)
  
  # Identify complete and finite observations
  
  valid <- complete.cases(x) &
    apply(x, 1, function(row) all(is.finite(row)))
  
  valid_index <- which(valid)
  
  valid_x <- x[valid, , drop = FALSE]
  
  n_valid <- nrow(valid_x)
  
  # ----------------------------------------------------------
  # 3. Check sample size
  # ----------------------------------------------------------
  
  if (n_valid <= p) {
    stop("Number of valid observations must exceed number of variables.")
  }
  
  # ----------------------------------------------------------
  # 4. Check variable variation
  # ----------------------------------------------------------
  
  if (any(apply(valid_x, 2, sd) == 0)) {
    stop("One or more selected variables have zero variance.")
  }
  
  # ----------------------------------------------------------
  # 5. Calculate mean vector and covariance matrix
  # ----------------------------------------------------------
  
  center <- colMeans(valid_x)
  
  covariance_matrix <- stats::cov(valid_x)
  
  # Check positive definiteness
  
  covariance_chol <- tryCatch(
    chol(covariance_matrix),
    error = function(e) NULL
  )
  
  if (is.null(covariance_chol)) {
    stop(
      "Covariance matrix is singular or not positive definite. ",
      "Check for highly correlated or linearly dependent variables."
    )
  }
  
  # ----------------------------------------------------------
  # 6. Calculate squared Mahalanobis distances
  # ----------------------------------------------------------
  
  md_squared <- stats::mahalanobis(
    x = valid_x,
    center = center,
    cov = covariance_matrix
  )
  
  md_distance <- sqrt(md_squared)
  
  # ----------------------------------------------------------
  # 7. Calculate chi-square cutoff
  # ----------------------------------------------------------
  
  cutoff <- stats::qchisq(
    p = 1 - alpha,
    df = p
  )
  
  # Chi-square upper-tail probabilities
  
  p_values <- stats::pchisq(
    md_squared,
    df = p,
    lower.tail = FALSE
  )
  
  # Identify potential outliers
  
  outlier_flag <- md_squared > cutoff
  
  # ----------------------------------------------------------
  # 8. Prepare observation-level results
  # ----------------------------------------------------------
  
  status <- rep("Analyzed", n_total)
  
  has_missing <- apply(
    is.na(x),
    1,
    any
  )
  
  has_nonfinite <- apply(
    !is.finite(x),
    1,
    any
  )
  
  status[has_missing] <- "Missing"
  status[!has_missing & has_nonfinite] <- "Non-finite"
  
  results <- data.frame(
    Observation = seq_len(n_total),
    Status = status,
    MD_Squared = NA_real_,
    MD_Distance = NA_real_,
    Chi_Square_Cutoff = cutoff,
    P_Value = NA_real_,
    Outlier = FALSE
  )
  
  results$MD_Squared[valid_index] <- md_squared
  results$MD_Distance[valid_index] <- md_distance
  results$P_Value[valid_index] <- p_values
  results$Outlier[valid_index] <- outlier_flag
  
  # ----------------------------------------------------------
  # 9. Prepare summary
  # ----------------------------------------------------------
  
  summary_result <- data.frame(
    Method = "Mahalanobis Distance",
    Observations = n_total,
    Variables = p,
    Valid_Observations = n_valid,
    Excluded_Observations = n_total - n_valid,
    Degrees_of_Freedom = p,
    Significance_Level = alpha,
    Chi_Square_Cutoff = cutoff,
    Outliers_Detected = sum(outlier_flag)
  )
  
  # ----------------------------------------------------------
  # 10. Return result
  # ----------------------------------------------------------
  
  output <- list(
    method = "Mahalanobis Distance",
    variables = variables,
    center = center,
    covariance_matrix = covariance_matrix,
    summary = summary_result,
    results = results,
    outliers = results[
      results$Outlier,
      ,
      drop = FALSE
    ]
  )
  
  class(output) <- "odat_multivariate_detection"
  
  message("ODAT-R: Mahalanobis Distance detection completed.")
  
  return(output)
}


# ============================================================
# ODAT-R: Robust Mahalanobis Distance
# Method: Minimum Covariance Determinant (MCD)
# ============================================================

#' Detect Multivariate Outliers Using Robust Mahalanobis Distance
#'
#' Identifies potential multivariate outliers using robust
#' Mahalanobis distances based on the Minimum Covariance
#' Determinant (MCD) estimator.
#'
#' @param data A data frame containing numerical variables.
#' @param variables Optional character vector specifying the
#'   numerical variables to be included. If NULL, all numerical
#'   variables in the data frame are selected.
#' @param alpha Significance level for the chi-square cutoff.
#'   Must be a single value between 0 and 1. Defaults to 0.05.
#' @param mcd_alpha Subset fraction parameter supplied to
#'   \code{robustbase::covMcd()}. Must be between 0.5 and 1.
#'   Defaults to 0.5.
#'
#' @return An object of class \code{odat_multivariate_detection},
#'   containing:
#'   \itemize{
#'     \item \code{method}: Detection method name.
#'     \item \code{variables}: Selected variables.
#'     \item \code{robust_center}: Robust location estimates.
#'     \item \code{robust_covariance}: Robust covariance matrix.
#'     \item \code{mcd_fit}: Complete MCD estimation result.
#'     \item \code{summary}: Summary of observations, variables,
#'       exclusions, significance level, MCD parameter, cutoff,
#'       and detected outliers.
#'     \item \code{results}: Observation-level robust distances,
#'       squared distances, p-values, status, and outlier indicators.
#'     \item \code{outliers}: Observations classified as outliers.
#'   }
#'
#' @details
#' The function estimates robust location and covariance
#' using the Minimum Covariance Determinant method implemented
#' in \code{robustbase::covMcd()}.
#'
#' Observations with missing or non-finite values are excluded
#' from distance calculations but retained in the results
#' with their corresponding status.
#'
#' Squared robust Mahalanobis distances are compared with
#' the upper chi-square quantile using degrees of freedom
#' equal to the number of selected variables.
#'
#' The function requires more valid observations than selected
#' variables and a non-singular, positive-definite robust
#' covariance matrix.
#'
#' The \pkg{robustbase} package must be installed.
#'
#' @examples
#' data <- data.frame(
#'   X1 = c(10, 11, 12, 13, 14, 15, 16, 100),
#'   X2 = c(20, 21, 19, 22, 23, 20, 24, 150)
#' )
#'
#' result <- odat_detect_robust_mahalanobis(data)
#' result$summary
#' result$outliers
#'
#' @seealso \code{\link{odat_detect_mahalanobis}}
#'
#' @export

odat_detect_robust_mahalanobis <- function(
    data,
    variables = NULL,
    alpha = 0.05,
    mcd_alpha = 0.5) {
  
  # 1. Validate input
  
  if (!is.data.frame(data)) {
    stop("Data must be a data frame.")
  }
  
  if (is.null(variables)) {
    variables <- names(data)[
      vapply(data, is.numeric, logical(1))
    ]
  }
  
  if (length(variables) < 2) {
    stop("At least two numerical variables are required.")
  }
  
  if (anyNA(variables) ||
      anyDuplicated(variables) ||
      !all(variables %in% names(data))) {
    stop("Please provide valid, unique variable names.")
  }
  
  if (!all(vapply(
    data[variables],
    function(x) is.numeric(x) && !is.complex(x),
    logical(1)
  ))) {
    stop("All selected variables must be real numerical variables.")
  }
  
  if (!is.numeric(alpha) ||
      length(alpha) != 1 ||
      is.na(alpha) ||
      !is.finite(alpha) ||
      alpha <= 0 ||
      alpha >= 1) {
    stop("alpha must be between 0 and 1.")
  }
  
  if (!is.numeric(mcd_alpha) ||
      length(mcd_alpha) != 1 ||
      is.na(mcd_alpha) ||
      !is.finite(mcd_alpha) ||
      mcd_alpha < 0.5 ||
      mcd_alpha > 1) {
    stop("mcd_alpha must be between 0.5 and 1.")
  }
  
  if (!requireNamespace("robustbase", quietly = TRUE)) {
    stop("Install robustbase using install.packages('robustbase').")
  }
  
  # 2. Extract numerical data
  
  x <- as.matrix(data[, variables, drop = FALSE])
  
  n_total <- nrow(x)
  p <- ncol(x)
  
  valid <- complete.cases(x) &
    apply(x, 1, function(row) all(is.finite(row)))
  
  valid_index <- which(valid)
  valid_x <- x[valid, , drop = FALSE]
  
  n_valid <- nrow(valid_x)
  
  if (n_valid <= p) {
    stop("Valid observations must exceed the number of variables.")
  }
  
  if (any(apply(valid_x, 2, sd) == 0)) {
    stop("One or more variables have zero variance.")
  }
  
  # 3. Estimate robust location and covariance using MCD
  
  mcd_fit <- tryCatch(
    robustbase::covMcd(
      x = valid_x,
      alpha = mcd_alpha
    ),
    error = function(e) {
      stop(
        "MCD estimation failed: ",
        conditionMessage(e)
      )
    }
  )
  
  robust_center <- mcd_fit$center
  robust_covariance <- mcd_fit$cov
  
  # 4. Check covariance matrix
  
  covariance_chol <- tryCatch(
    chol(robust_covariance),
    error = function(e) NULL
  )
  
  if (is.null(covariance_chol)) {
    stop("Robust covariance matrix is singular or not positive definite.")
  }
  
  # 5. Calculate robust squared Mahalanobis distances
  
  md_squared <- stats::mahalanobis(
    x = valid_x,
    center = robust_center,
    cov = robust_covariance
  )
  
  md_distance <- sqrt(md_squared)
  
  # 6. Chi-square cutoff
  
  cutoff <- stats::qchisq(
    p = 1 - alpha,
    df = p
  )
  
  p_values <- stats::pchisq(
    md_squared,
    df = p,
    lower.tail = FALSE
  )
  
  outlier_flag <- md_squared > cutoff
  
  # 7. Observation-level results
  
  status <- rep("Analyzed", n_total)
  
  has_missing <- apply(is.na(x), 1, any)
  has_nonfinite <- apply(!is.finite(x), 1, any)
  
  status[has_missing] <- "Missing"
  status[!has_missing & has_nonfinite] <- "Non-finite"
  
  results <- data.frame(
    Observation = seq_len(n_total),
    Status = status,
    Robust_MD_Squared = NA_real_,
    Robust_MD_Distance = NA_real_,
    Chi_Square_Cutoff = cutoff,
    P_Value = NA_real_,
    Outlier = FALSE
  )
  
  results$Robust_MD_Squared[valid_index] <- md_squared
  results$Robust_MD_Distance[valid_index] <- md_distance
  results$P_Value[valid_index] <- p_values
  results$Outlier[valid_index] <- outlier_flag
  
  # 8. Summary
  
  summary_result <- data.frame(
    Method = "Robust Mahalanobis Distance (MCD)",
    Observations = n_total,
    Variables = p,
    Valid_Observations = n_valid,
    Excluded_Observations = n_total - n_valid,
    Degrees_of_Freedom = p,
    Significance_Level = alpha,
    MCD_Alpha = mcd_alpha,
    Chi_Square_Cutoff = cutoff,
    Outliers_Detected = sum(outlier_flag)
  )
  
  # 9. Return results
  
  output <- list(
    method = "Robust Mahalanobis Distance (MCD)",
    variables = variables,
    robust_center = robust_center,
    robust_covariance = robust_covariance,
    mcd_fit = mcd_fit,
    summary = summary_result,
    results = results,
    outliers = results[
      results$Outlier,
      ,
      drop = FALSE
    ]
  )
  
  class(output) <- "odat_multivariate_detection"
  
  message("ODAT-R: Robust Mahalanobis Distance detection completed.")
  
  return(output)
}

