
# ============================================================
# ODAT-R: PCA-Based Multivariate Outlier Detection
# Method 1: Score Distance
# File: 07_pca_detection.R
# ============================================================

#' Detect Multivariate Outliers Using PCA Score Distance
#'
#' Identifies potential multivariate outliers using distances
#' calculated from retained principal component scores.
#'
#' @param data A data frame containing numerical variables.
#' @param variables Optional character vector specifying the
#'   numerical variables to be included. If NULL, all numerical
#'   variables in the data frame are selected.
#' @param n_components Optional integer specifying the number
#'   of principal components to retain. If NULL, components
#'   are selected using \code{variance_threshold}.
#' @param variance_threshold Proportion of cumulative variance
#'   to be explained by the retained components when
#'   \code{n_components} is NULL. Must be in (0, 1].
#'   Defaults to 0.8.
#' @param alpha Significance level for the chi-square cutoff.
#'   Must be between 0 and 1. Defaults to 0.05.
#' @param scale_data Logical value indicating whether variables
#'   should be scaled before PCA. Defaults to TRUE.
#'
#' @return An object of class \code{odat_multivariate_detection},
#'   containing:
#'   \itemize{
#'     \item \code{method}: Detection method name.
#'     \item \code{variables}: Selected variables.
#'     \item \code{pca_model}: Fitted PCA model.
#'     \item \code{eigenvalues}: PCA eigenvalues.
#'     \item \code{cumulative_variance}: Cumulative variance proportions.
#'     \item \code{scores}: Retained principal component scores.
#'     \item \code{summary}: Summary of observations, retained
#'       components, variance explained, cutoff, and detected outliers.
#'     \item \code{results}: Observation-level score distances,
#'       p-values, status, and outlier indicators.
#'     \item \code{outliers}: Observations classified as outliers.
#'   }
#'
#' @details
#' PCA is performed using \code{stats::prcomp()} on complete,
#' finite observations, with centering and optional scaling.
#'
#' If \code{n_components} is NULL, the smallest number of
#' components reaching the specified cumulative variance
#' threshold is retained.
#' 
#' Squared score distances are compared with the upper
#' chi-square quantile using degrees of freedom equal to
#' the number of retained components.
#'
#' Observations with missing or non-finite values are excluded
#' from PCA calculations but retained in the results with
#' their corresponding status.
#'
#' @examples
#' data <- data.frame(
#'   X1 = c(10, 11, 12, 13, 14, 15, 16, 100),
#'   X2 = c(20, 21, 19, 22, 23, 20, 24, 150),
#'   X3 = c(5, 6, 5, 7, 6, 8, 7, 50)
#' )
#'
#' result <- odat_detect_pca_score(data)
#' result$summary
#' result$outliers
#'
#' @seealso \code{\link{odat_detect_pca_orthogonal}},
#'   \code{\link{odat_detect_pca_combined}}
#'
#' @export

odat_detect_pca_score <- function(
    data,
    variables = NULL,
    n_components = NULL,
    variance_threshold = 0.80,
    alpha = 0.05,
    scale_data = TRUE) {
  
  # 1. Validate input
  
  if (!is.data.frame(data)) {
    stop("Data must be a data frame.")
  }
  
  if (is.null(variables)) {
    variables <- names(data)[
      vapply(data, is.numeric, logical(1))
    ]
  }
  
  if (length(variables) < 2 ||
      anyNA(variables) ||
      anyDuplicated(variables) ||
      !all(variables %in% names(data))) {
    stop("Select at least two valid numerical variables.")
  }
  
  if (!all(vapply(
    data[variables],
    function(x) is.numeric(x) && !is.complex(x),
    logical(1)
  ))) {
    stop("All selected variables must be real numerical variables.")
  }
  
  if (!is.logical(scale_data) ||
      length(scale_data) != 1 ||
      is.na(scale_data)) {
    stop("scale_data must be TRUE or FALSE.")
  }
  
  if (!is.numeric(alpha) ||
      length(alpha) != 1 ||
      is.na(alpha) ||
      !is.finite(alpha) ||
      alpha <= 0 ||
      alpha >= 1) {
    stop("alpha must be between 0 and 1.")
  }
  
  if (!is.numeric(variance_threshold) ||
      length(variance_threshold) != 1 ||
      is.na(variance_threshold) ||
      variance_threshold <= 0 ||
      variance_threshold > 1) {
    stop("variance_threshold must be in (0, 1].")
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
  
  # 3. Perform PCA
  
  pca_fit <- stats::prcomp(
    valid_x,
    center = TRUE,
    scale. = scale_data
  )
  
  eigenvalues <- pca_fit$sdev^2
  
  if (any(eigenvalues <= .Machine$double.eps)) {
    stop("PCA contains zero or near-zero variance components.")
  }
  
  # 4. Select number of components
  
  cumulative_variance <- cumsum(eigenvalues) /
    sum(eigenvalues)
  
  if (is.null(n_components)) {
    
    k <- which(
      cumulative_variance >= variance_threshold
    )[1]
    
  } else {
    
    if (!is.numeric(n_components) ||
        length(n_components) != 1 ||
        is.na(n_components) ||
        n_components != as.integer(n_components) ||
        n_components < 1 ||
        n_components > p) {
      stop("n_components must be an integer between 1 and p.")
    }
    
    k <- as.integer(n_components)
  }
  
  # 5. Extract retained principal component scores
  
  scores <- pca_fit$x[, seq_len(k), drop = FALSE]
  
  # 6. Calculate Score Distance
  
  score_distance_squared <- rowSums(
    sweep(
      scores^2,
      2,
      eigenvalues[seq_len(k)],
      "/"
    )
  )
  
  score_distance <- sqrt(score_distance_squared)
  
  # 7. Calculate chi-square reference cutoff
  
  cutoff <- stats::qchisq(
    1 - alpha,
    df = k
  )
  
  p_values <- stats::pchisq(
    score_distance_squared,
    df = k,
    lower.tail = FALSE
  )
  
  outlier_flag <- score_distance_squared > cutoff
  
  # 8. Observation-level results
  
  status <- rep("Analyzed", n_total)
  
  has_missing <- apply(is.na(x), 1, any)
  has_nonfinite <- apply(!is.finite(x), 1, any)
  
  status[has_missing] <- "Missing"
  status[!has_missing & has_nonfinite] <- "Non-finite"
  
  results <- data.frame(
    Observation = seq_len(n_total),
    Status = status,
    Score_Distance_Squared = NA_real_,
    Score_Distance = NA_real_,
    Chi_Square_Cutoff = cutoff,
    P_Value = NA_real_,
    Outlier = FALSE
  )
  
  results$Score_Distance_Squared[valid_index] <-
    score_distance_squared
  
  results$Score_Distance[valid_index] <-
    score_distance
  
  results$P_Value[valid_index] <- p_values
  
  results$Outlier[valid_index] <- outlier_flag
  
  # 9. Summary
  
  summary_result <- data.frame(
    Method = "PCA Score Distance",
    Observations = n_total,
    Variables = p,
    Valid_Observations = n_valid,
    Excluded_Observations = n_total - n_valid,
    Components_Retained = k,
    Cumulative_Variance_Explained =
      cumulative_variance[k],
    Alpha = alpha,
    Chi_Square_Cutoff = cutoff,
    Outliers_Detected = sum(outlier_flag)
  )
  
  # 10. Return results
  
  output <- list(
    method = "PCA Score Distance",
    variables = variables,
    pca_model = pca_fit,
    eigenvalues = eigenvalues,
    cumulative_variance = cumulative_variance,
    scores = scores,
    summary = summary_result,
    results = results,
    outliers = results[
      results$Outlier,
      ,
      drop = FALSE
    ]
  )
  
  class(output) <- "odat_multivariate_detection"
  
  message("ODAT-R: PCA Score Distance detection completed.")
  
  return(output)
}



# ============================================================
# ODAT-R: PCA Orthogonal Distance
# ============================================================

#' Detect Multivariate Outliers Using PCA Orthogonal Distance
#'
#' Identifies potential multivariate outliers using orthogonal
#' distances calculated from PCA reconstruction residuals.
#'
#' @param data A data frame containing numerical variables.
#' @param variables Optional character vector specifying the
#'   numerical variables to be included. If NULL, all numerical
#'   variables in the data frame are selected.
#' @param n_components Optional integer specifying the number
#'   of principal components to retain. If NULL, components
#'   are selected using \code{variance_threshold}.
#' @param variance_threshold Proportion of cumulative variance
#'   to be explained by the retained components when
#'   \code{n_components} is NULL. Must be in (0, 1].
#'   Defaults to 0.8.
#' @param alpha Upper-tail probability used to determine the
#'   empirical orthogonal-distance cutoff. Must be between
#'   0 and 1. Defaults to 0.05.
#' @param scale_data Logical value indicating whether variables
#'   should be scaled before PCA. Defaults to TRUE.
#'
#' @return An object of class \code{odat_multivariate_detection},
#'   containing:
#'   \itemize{
#'     \item \code{method}: Detection method name.
#'     \item \code{variables}: Selected variables.
#'     \item \code{pca_model}: Fitted PCA model.
#'     \item \code{residuals}: PCA reconstruction residuals.
#'     \item \code{orthogonal_distance}: Orthogonal distances
#'       for valid observations.
#'     \item \code{summary}: Summary of observations, retained
#'       components, variance explained, empirical cutoff,
#'       and detected outliers.
#'     \item \code{results}: Observation-level orthogonal
#'       distances, status, and outlier indicators.
#'     \item \code{outliers}: Observations classified as outliers.
#'   }
#'
#' @details
#' PCA is performed using \code{stats::prcomp()} on complete,
#' finite observations, with centering and optional scaling.
#'
#' If \code{n_components} is NULL, the smallest number of
#' components reaching the specified cumulative variance
#' threshold is retained.
#'
#' At least one principal component must be discarded
#' to calculate meaningful orthogonal distances.
#' Retaining all components produces zero residual
#' distances and is therefore not permitted.
#' 
#' The retained component scores and loadings are used to
#' reconstruct the standardized observations. Orthogonal
#' distances are calculated as the Euclidean norms of the
#' reconstruction residuals.
#'
#' The empirical cutoff is calculated using the
#' \code{1 - alpha} quantile with quantile type 8.
#' Observations with distances strictly greater than this
#' cutoff are classified as outliers.
#'
#' Observations with missing or non-finite values are excluded
#' from PCA calculations but retained in the results with
#' their corresponding status.
#'
#' @examples
#' data <- data.frame(
#'   X1 = c(10, 11, 12, 13, 14, 15, 16, 100),
#'   X2 = c(20, 21, 19, 22, 23, 20, 24, 150),
#'   X3 = c(5, 6, 5, 7, 6, 8, 7, 50)
#' )
#'
#' result <- odat_detect_pca_orthogonal(data)
#' result$summary
#' result$outliers
#'
#' @seealso \code{\link{odat_detect_pca_score}},
#'   \code{\link{odat_detect_pca_combined}}
#'
#' @export

odat_detect_pca_orthogonal <- function(
    data,
    variables = NULL,
    n_components = NULL,
    variance_threshold = 0.80,
    alpha = 0.05,
    scale_data = TRUE) {
  
  # 1. Validate input
  
  if (!is.data.frame(data)) {
    stop("Data must be a data frame.")
  }
  
  if (is.null(variables)) {
    variables <- names(data)[
      vapply(data, is.numeric, logical(1))
    ]
  }
  
  if (length(variables) < 2 ||
      anyNA(variables) ||
      anyDuplicated(variables) ||
      !all(variables %in% names(data))) {
    stop("Select at least two valid numerical variables.")
  }
  
  if (!all(vapply(
    data[variables],
    function(x) is.numeric(x) && !is.complex(x),
    logical(1)
  ))) {
    stop("All selected variables must be real numerical variables.")
  }
  
  if (!is.logical(scale_data) ||
      length(scale_data) != 1 ||
      is.na(scale_data)) {
    stop("scale_data must be TRUE or FALSE.")
  }
  
  if (!is.numeric(alpha) ||
      length(alpha) != 1 ||
      is.na(alpha) ||
      !is.finite(alpha) ||
      alpha <= 0 ||
      alpha >= 1) {
    stop("alpha must be between 0 and 1.")
  }
  
  # 2. Prepare data
  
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
  
  # 3. Perform PCA
  
  pca_fit <- stats::prcomp(
    valid_x,
    center = TRUE,
    scale. = scale_data
  )
  
  eigenvalues <- pca_fit$sdev^2
  
  if (any(eigenvalues <= .Machine$double.eps)) {
    stop("PCA contains zero or near-zero variance components.")
  }
  
  # 4. Select retained components
  
  cumulative_variance <- cumsum(eigenvalues) /
    sum(eigenvalues)
  
  if (is.null(n_components)) {
    
    k <- which(
      cumulative_variance >= variance_threshold
    )[1]
    
  } else {
    
    if (!is.numeric(n_components) ||
        length(n_components) != 1 ||
        is.na(n_components) ||
        n_components != as.integer(n_components) ||
        n_components < 1 ||
        n_components > p) {
      stop("n_components must be an integer between 1 and p.")
    }
    
    k <- as.integer(n_components)
  }
  
  # 4.1 Ensure at least one component is discarded
  
  if (k >= p) {
    stop(
      "PCA Orthogonal Distance requires at least one discarded component. ",
      "Reduce variance_threshold or specify fewer n_components."
    )
  }
  
  # 5. Calculate residuals
  
  retained_scores <- pca_fit$x[
    ,
    seq_len(k),
    drop = FALSE
  ]
  
  retained_loadings <- pca_fit$rotation[
    ,
    seq_len(k),
    drop = FALSE
  ]
  
  reconstructed <- retained_scores %*%
    t(retained_loadings)
  
  standardized_data <- scale(
    valid_x,
    center = pca_fit$center,
    scale = pca_fit$scale
  )
  
  residuals <- standardized_data - reconstructed
  
  # 6. Calculate Orthogonal Distance
  
  orthogonal_distance <- sqrt(
    rowSums(residuals^2)
  )
  
  # 7. Calculate empirical reference cutoff
  
  # A finite-sample chi-square approximation is not
  # automatically appropriate for orthogonal distances.
  # Use an empirical upper quantile for initial screening.
  
  cutoff <- unname(
    stats::quantile(
      orthogonal_distance,
      probs = 1 - alpha,
      type = 8
    )
  )
  
  outlier_flag <- orthogonal_distance > cutoff
  
  # 8. Observation-level results
  
  status <- rep("Analyzed", n_total)
  
  has_missing <- apply(is.na(x), 1, any)
  has_nonfinite <- apply(!is.finite(x), 1, any)
  
  status[has_missing] <- "Missing"
  status[!has_missing & has_nonfinite] <- "Non-finite"
  
  results <- data.frame(
    Observation = seq_len(n_total),
    Status = status,
    Orthogonal_Distance = NA_real_,
    Cutoff = cutoff,
    Outlier = FALSE
  )
  
  results$Orthogonal_Distance[valid_index] <-
    orthogonal_distance
  
  results$Outlier[valid_index] <- outlier_flag
  
  # 9. Summary
  
  summary_result <- data.frame(
    Method = "PCA Orthogonal Distance",
    Observations = n_total,
    Variables = p,
    Valid_Observations = n_valid,
    Excluded_Observations = n_total - n_valid,
    Components_Retained = k,
    Cumulative_Variance_Explained =
      cumulative_variance[k],
    Alpha = alpha,
    Empirical_Cutoff = cutoff,
    Outliers_Detected = sum(outlier_flag)
  )
  
  # 10. Return result
  
  output <- list(
    method = "PCA Orthogonal Distance",
    variables = variables,
    pca_model = pca_fit,
    residuals = residuals,
    orthogonal_distance = orthogonal_distance,
    summary = summary_result,
    results = results,
    outliers = results[
      results$Outlier,
      ,
      drop = FALSE
    ]
  )
  
  class(output) <- "odat_multivariate_detection"
  
  message("ODAT-R: PCA Orthogonal Distance detection completed.")
  
  return(output)
}



# ---------------------------------------------------------
# Function: odat_detect_pca_combined()
# Purpose: Combine PCA Score Distance and Orthogonal Distance
# Module: 07 - PCA-based Detection
# ---------------------------------------------------------

#' Detect Multivariate Outliers Using Combined PCA Methods
#'
#' Combines PCA Score Distance and PCA Orthogonal Distance
#' methods to identify potential multivariate outliers.
#'
#' @param data A data frame containing numerical variables.
#' @param variables Character vector specifying the numerical
#'   variables to be included. This argument must be supplied.
#' @param variance_threshold Proportion of cumulative variance
#'   to be explained by the retained principal components.
#'   Must be in (0, 1]. Defaults to 0.8.
#' @param alpha Significance level used by the PCA score-distance
#'   method and the empirical orthogonal-distance cutoff.
#'   Must be between 0 and 1. Defaults to 0.05.
#' @param scale_data Logical value indicating whether variables
#'   should be scaled before PCA. Defaults to TRUE.
#'
#' @return An object of class \code{odat_pca_combined},
#'   containing:
#'   \itemize{
#'     \item \code{summary}: Summary of classification counts,
#'       retained components, variance explained, and total
#'       detected outliers.
#'     \item \code{results}: Observation-level score distances,
#'       orthogonal distances, individual method flags,
#'       combined classifications, and overall outlier indicators.
#'     \item \code{outliers}: Observations classified as outliers
#'       by either PCA method.
#'     \item \code{score_result}: Complete PCA score-distance
#'       detection result.
#'     \item \code{orthogonal_result}: Complete PCA
#'       orthogonal-distance detection result.
#'   }
#'
#' @details
#' The function first applies \code{odat_detect_pca_score()}
#' and \code{odat_detect_pca_orthogonal()} using the same
#' selected variables and PCA settings.
#'
#' The observation indices from both methods must match.
#'
#' Each observation is assigned to one of four classifications:
#' \code{"Normal"}, \code{"Score Distance Only"},
#' \code{"Orthogonal Distance Only"}, or \code{"Both"}.
#'
#' The final outlier indicator is TRUE when either method
#' identifies the observation as an outlier.
#'
#' @examples
#' data <- data.frame(
#'   X1 = c(10, 11, 12, 13, 14, 15, 16, 100),
#'   X2 = c(20, 21, 19, 22, 23, 20, 24, 150),
#'   X3 = c(5, 6, 5, 7, 6, 8, 7, 50)
#' )
#'
#' result <- odat_detect_pca_combined(
#'   data,
#'   variables = c("X1", "X2", "X3")
#' )
#'
#' result$summary
#' result$outliers
#'
#' @seealso \code{\link{odat_detect_pca_score}},
#'   \code{\link{odat_detect_pca_orthogonal}}
#'
#' @export

odat_detect_pca_combined <- function(
    data,
    variables = NULL,
    variance_threshold = 0.80,
    alpha = 0.05,
    scale_data = TRUE
) {
  
  # Basic validation
  if (!is.data.frame(data)) {
    stop("'data' must be a data frame.")
  }
  
  if (is.null(variables)) {
    stop("Please specify the numerical variables.")
  }
  
  if (!all(variables %in% names(data))) {
    stop("One or more selected variables are not present in data.")
  }
  
  if (!is.numeric(variance_threshold) ||
      length(variance_threshold) != 1 ||
      is.na(variance_threshold) ||
      variance_threshold <= 0 ||
      variance_threshold > 1) {
    stop("'variance_threshold' must be between 0 and 1.")
  }
  
  if (!is.numeric(alpha) ||
      length(alpha) != 1 ||
      is.na(alpha) ||
      alpha <= 0 ||
      alpha >= 1) {
    stop("'alpha' must be between 0 and 1.")
  }
  
  # Run individual PCA detection methods
  score_result <- odat_detect_pca_score(
    data = data,
    variables = variables,
    variance_threshold = variance_threshold,
    alpha = alpha,
    scale_data = scale_data
  )
  
  orthogonal_result <- odat_detect_pca_orthogonal(
    data = data,
    variables = variables,
    variance_threshold = variance_threshold,
    alpha = alpha,
    scale_data = scale_data
  )
  
  # Extract results
  score_data <- score_result$results
  orthogonal_data <- orthogonal_result$results
  
  # Check observation alignment
  if (!identical(
    score_data$Observation,
    orthogonal_data$Observation
  )) {
    stop("Observation indices do not match between PCA methods.")
  }
  
  # Combine results
  combined <- data.frame(
    Observation = score_data$Observation,
    Status = score_data$Status,
    Score_Distance = score_data$Score_Distance,
    Score_Flag = score_data$Outlier,
    Orthogonal_Distance = orthogonal_data$Orthogonal_Distance,
    Orthogonal_Flag = orthogonal_data$Outlier
  )
  
  # Four-category classification
  combined$Classification <- ifelse(
    combined$Score_Flag & combined$Orthogonal_Flag,
    "Both",
    ifelse(
      combined$Score_Flag,
      "Score Distance Only",
      ifelse(
        combined$Orthogonal_Flag,
        "Orthogonal Distance Only",
        "Normal"
      )
    )
  )
  
  # Overall detection flag
  combined$Outlier <- (
    combined$Score_Flag |
      combined$Orthogonal_Flag
  )
  
  # Summary
  classification_counts <- table(
    factor(
      combined$Classification,
      levels = c(
        "Normal",
        "Score Distance Only",
        "Orthogonal Distance Only",
        "Both"
      )
    )
  )
  
  summary_result <- data.frame(
    Method = "Combined PCA Detection",
    Observations = nrow(combined),
    Variables = length(variables),
    Components_Retained = score_result$summary$Components_Retained,
    Cumulative_Variance_Explained =
      score_result$summary$Cumulative_Variance_Explained,
    Alpha = alpha,
    Normal = as.integer(classification_counts["Normal"]),
    Score_Only =
      as.integer(classification_counts["Score Distance Only"]),
    Orthogonal_Only =
      as.integer(classification_counts["Orthogonal Distance Only"]),
    Both = as.integer(classification_counts["Both"]),
    Total_Outliers = sum(combined$Outlier)
  )
  
  # Return object
  result <- list(
    summary = summary_result,
    results = combined,
    outliers = combined[combined$Outlier, ],
    score_result = score_result,
    orthogonal_result = orthogonal_result
  )
  
  class(result) <- "odat_pca_combined"
  
  cat("ODAT-R: Combined PCA detection completed.\n")
  
  return(result)
}
