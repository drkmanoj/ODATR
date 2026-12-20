
# Module 15: Common Reference-Based Comparative Evaluation

#' Fit Common Reference Models for Multivariate Outlier Detection
#'
#' Fits classical, robust, and PCA-based reference models using
#' a common set of complete and finite reference observations.
#'
#' The function constructs classical and robust covariance
#' estimates, fits a principal component analysis (PCA) model,
#' determines the retained components using a cumulative
#' variance threshold, and calculates reference score-distance
#' and orthogonal-distance cutoffs.
#'
#' @param reference_data A non-empty data frame containing
#'   the reference observations.
#' @param variables Character vector specifying the numerical
#'   variables to use. If NULL, all numerical variables are
#'   selected automatically. At least two valid variables
#'   are required.
#' @param variance_threshold Cumulative proportion of variance
#'   used to determine the number of retained principal
#'   components. Must be in (0, 1]. Defaults to 0.8.
#' @param alpha Significance level used to calculate the PCA
#'   score-distance and orthogonal-distance reference cutoffs.
#'   Must be in (0, 1). Defaults to 0.05.
#' @param mcd_alpha Coverage proportion used in the robust
#'   Minimum Covariance Determinant estimation. Must be
#'   between 0.5 and 1. Defaults to 0.5.
#' @param scale_data Logical. If TRUE, variables are scaled
#'   before PCA. Defaults to TRUE.
#'
#' @return An object of class \code{odat_common_reference_models},
#'   containing:
#'   \item{variables}{Selected reference variables.}
#'   \item{reference_sample_size}{Number of complete and finite
#'   reference observations used for model fitting.}
#'   \item{number_of_variables}{Number of selected variables.}
#'   \item{alpha}{Significance level.}
#'   \item{classical_center}{Classical reference mean vector.}
#'   \item{classical_covariance}{Classical covariance matrix.}
#'   \item{robust_center}{Robust MCD location estimate.}
#'   \item{robust_covariance}{Robust MCD covariance matrix.}
#'   \item{mcd_fit}{Complete robust MCD model returned by
#'   \code{robustbase::covMcd()}.}
#'   \item{pca_model}{Fitted PCA model returned by
#'   \code{stats::prcomp()}.}
#'   \item{eigenvalues}{PCA eigenvalues.}
#'   \item{cumulative_variance}{Cumulative explained variance
#'   proportions.}
#'   \item{components_retained}{Number of retained principal
#'   components.}
#'   \item{score_cutoff}{Chi-squared cutoff for PCA score distance.}
#'   \item{reference_score_distances_squared}{Squared PCA score
#'   distances for reference observations.}
#'   \item{reference_orthogonal_distances}{Orthogonal distances
#'   for reference observations.}
#'   \item{reference_od_cutoff}{Empirical reference orthogonal-
#'   distance cutoff calculated using quantile type 8.}
#'   \item{variance_threshold}{Specified cumulative variance
#'   threshold.}
#'   \item{mcd_alpha}{MCD coverage proportion.}
#'   \item{scale_data}{Whether PCA scaling was applied.}
#'
#' @details
#' Only rows containing complete and finite values for all
#' selected variables are used. The function requires the
#' number of valid reference observations to exceed the number
#' of variables.
#'
#' Classical and robust covariance matrices must be positive
#' definite. Variables with zero variance and PCA components
#' with zero or near-zero variance are not permitted.
#' The retained PCA component count must be smaller than the
#' number of selected variables.
#'
#' The PCA score-distance cutoff is based on a chi-squared
#' distribution with degrees of freedom equal to the number
#' of retained components. The orthogonal-distance cutoff is
#' calculated empirically from the reference observations.
#'
#' @examples
#' \dontrun{
#' reference_data <- data.frame(
#'   X1 = rnorm(200),
#'   X2 = rnorm(200),
#'   X3 = rnorm(200)
#' )
#'
#' reference_model <- odat_fit_common_reference_models(
#'   reference_data = reference_data,
#'   variance_threshold = 0.8
#' )
#' reference_model$components_retained
#' }
#'
#' @export

odat_fit_common_reference_models <- function(
    reference_data,
    variables = NULL,
    variance_threshold = 0.80,
    alpha = 0.05,
    mcd_alpha = 0.50,
    scale_data = TRUE
) {
  
  # 1. Validate reference data
  if (!is.data.frame(reference_data) || nrow(reference_data) == 0) {
    stop("Reference data must be a non-empty data frame.")
  }
  
  if (is.null(variables)) {
    variables <- names(reference_data)[
      vapply(reference_data, is.numeric, logical(1))
    ]
  }
  
  if (length(variables) < 2 ||
      anyNA(variables) ||
      anyDuplicated(variables) ||
      !all(variables %in% names(reference_data))) {
    stop("At least two valid, unique numerical variables are required.")
  }
  
  if (!all(vapply(
    reference_data[variables],
    function(x) is.numeric(x) && !is.complex(x),
    logical(1)
  ))) {
    stop("All selected variables must be real numerical variables.")
  }
  
  if (!is.numeric(alpha) || length(alpha) != 1 ||
      !is.finite(alpha) || alpha <= 0 || alpha >= 1) {
    stop("alpha must be between 0 and 1.")
  }
  
  if (!is.numeric(variance_threshold) ||
      length(variance_threshold) != 1 ||
      !is.finite(variance_threshold) ||
      variance_threshold <= 0 || variance_threshold > 1) {
    stop("variance_threshold must be in (0, 1].")
  }
  
  if (!is.numeric(mcd_alpha) || length(mcd_alpha) != 1 ||
      !is.finite(mcd_alpha) ||
      mcd_alpha < 0.5 || mcd_alpha > 1) {
    stop("mcd_alpha must be between 0.5 and 1.")
  }
  
  if (!is.logical(scale_data) ||
      length(scale_data) != 1 || is.na(scale_data)) {
    stop("scale_data must be TRUE or FALSE.")
  }
  
  # 2. Extract complete finite observations
  x <- as.matrix(reference_data[, variables, drop = FALSE])
  
  valid <- complete.cases(x) &
    apply(x, 1, function(row) all(is.finite(row)))
  
  valid_x <- x[valid, , drop = FALSE]
  
  n_valid <- nrow(valid_x)
  p <- ncol(valid_x)
  
  if (n_valid <= p) {
    stop("Valid reference observations must exceed the number of variables.")
  }
  
  if (any(apply(valid_x, 2, sd) == 0)) {
    stop("One or more reference variables have zero variance.")
  }
  
  # 3. Classical reference estimates
  classical_center <- colMeans(valid_x)
  classical_covariance <- stats::cov(valid_x)
  
  if (is.null(tryCatch(
    chol(classical_covariance),
    error = function(e) NULL
  ))) {
    stop("Classical covariance matrix is singular or not positive definite.")
  }
  
  # 4. Robust MCD reference estimates
  if (!requireNamespace("robustbase", quietly = TRUE)) {
    stop("Install robustbase using install.packages('robustbase').")
  }
  
  mcd_fit <- robustbase::covMcd(
    x = valid_x,
    alpha = mcd_alpha
  )
  
  robust_center <- mcd_fit$center
  robust_covariance <- mcd_fit$cov
  
  if (is.null(tryCatch(
    chol(robust_covariance),
    error = function(e) NULL
  ))) {
    stop("Robust covariance matrix is singular or not positive definite.")
  }
  
  # 5. Fit PCA on the common reference dataset
  pca_fit <- stats::prcomp(
    valid_x,
    center = TRUE,
    scale. = scale_data
  )
  
  eigenvalues <- pca_fit$sdev^2
  
  if (any(eigenvalues <= .Machine$double.eps)) {
    stop("PCA contains zero or near-zero variance components.")
  }
  
  cumulative_variance <- cumsum(eigenvalues) / sum(eigenvalues)
  
  k <- which(cumulative_variance >= variance_threshold)[1]
  
  if (is.na(k) || k >= p) {
    stop(
      "PCA must retain fewer than p components. ",
      "Adjust variance_threshold or examine the data."
    )
  }
  
  # 6. PCA Score Distance reference cutoff
  reference_scores <- pca_fit$x[, seq_len(k), drop = FALSE]
  
  reference_score_squared <- rowSums(
    sweep(
      reference_scores^2,
      2,
      eigenvalues[seq_len(k)],
      "/"
    )
  )
  
  score_cutoff <- stats::qchisq(
    1 - alpha,
    df = k
  )
  
  # 7. Reference-based PCA Orthogonal Distance cutoff
  retained_loadings <- pca_fit$rotation[, seq_len(k), drop = FALSE]
  
  reconstructed <- reference_scores %*% t(retained_loadings)
  
  standardized_reference <- scale(
    valid_x,
    center = pca_fit$center,
    scale = pca_fit$scale
  )
  
  reference_residuals <- standardized_reference - reconstructed
  
  reference_od <- sqrt(rowSums(reference_residuals^2))
  
  od_cutoff <- unname(stats::quantile(
    reference_od,
    probs = 1 - alpha,
    type = 8
  ))
  
  # 8. Return all common reference models
  output <- list(
    variables = variables,
    reference_sample_size = n_valid,
    number_of_variables = p,
    alpha = alpha,
    
    classical_center = classical_center,
    classical_covariance = classical_covariance,
    
    robust_center = robust_center,
    robust_covariance = robust_covariance,
    mcd_fit = mcd_fit,
    
    pca_model = pca_fit,
    eigenvalues = eigenvalues,
    cumulative_variance = cumulative_variance,
    components_retained = k,
    
    score_cutoff = score_cutoff,
    reference_score_distances_squared = reference_score_squared,
    
    reference_orthogonal_distances = reference_od,
    reference_od_cutoff = od_cutoff,
    
    variance_threshold = variance_threshold,
    mcd_alpha = mcd_alpha,
    scale_data = scale_data
  )
  
  class(output) <- "odat_common_reference_models"
  
  message("ODAT-R: Common reference models fitted successfully.")
  
  return(output)
}


# ------------------------------------------------------------
# Helper: Validate and prepare test data using reference model
# ------------------------------------------------------------

.odat_prepare_reference_test <- function(data, reference_model) {
  
  if (!is.data.frame(data) || nrow(data) == 0) {
    stop("Test data must be a non-empty data frame.")
  }
  
  if (!inherits(reference_model, "odat_common_reference_models")) {
    stop("A valid common reference model is required.")
  }
  
  variables <- reference_model$variables
  
  if (!all(variables %in% names(data))) {
    stop("Test data must contain all reference variables.")
  }
  
  if (!all(vapply(
    data[variables],
    function(x) is.numeric(x) && !is.complex(x),
    logical(1)
  ))) {
    stop("All selected test variables must be real numerical variables.")
  }
  
  x <- as.matrix(data[, variables, drop = FALSE])
  
  valid <- complete.cases(x) &
    apply(x, 1, function(row) all(is.finite(row)))
  
  valid_index <- which(valid)
  valid_x <- x[valid, , drop = FALSE]
  
  if (nrow(valid_x) == 0) {
    stop("Test data contains no complete finite observations.")
  }
  
  status <- rep("Analyzed", nrow(x))
  
  has_missing <- apply(is.na(x), 1, any)
  has_nonfinite <- apply(!is.finite(x), 1, any)
  
  status[has_missing] <- "Missing"
  status[!has_missing & has_nonfinite] <- "Non-finite"
  
  list(
    x = x,
    valid_x = valid_x,
    valid_index = valid_index,
    status = status,
    n_total = nrow(x),
    n_valid = nrow(valid_x),
    p = ncol(x),
    variables = variables
  )
}


# ------------------------------------------------------------
# 1. Classical Mahalanobis Distance using reference estimates
# ------------------------------------------------------------

#' Detect Outliers Using Reference-Based Mahalanobis Distance
#'
#' Identifies multivariate outliers by calculating Mahalanobis
#' distances from a previously fitted common reference model.
#'
#' The function uses the classical reference center and
#' covariance matrix stored in the supplied reference model.
#' Squared Mahalanobis distances are compared with a
#' chi-squared cutoff to identify outlying observations.
#'
#' @param data A data frame containing the test observations.
#'   It must contain the variables used to fit the reference model.
#' @param reference_model An object produced by
#'   [odat_fit_common_reference_models()], containing the
#'   classical reference center, covariance matrix, selected
#'   variables, and significance level.
#'
#' @return An object of class \code{odat_multivariate_detection},
#'   containing:
#'   \item{method}{Detection method name.}
#'   \item{variables}{Variables used in the detection procedure.}
#'   \item{reference_center}{Classical reference mean vector.}
#'   \item{reference_covariance}{Classical reference covariance matrix.}
#'   \item{summary}{A summary data frame containing the total,
#'   valid, and excluded observations, number of variables,
#'   significance level, chi-squared cutoff, and number of
#'   detected outliers.}
#'   \item{results}{An observation-level data frame containing
#'   observation index, status, squared Mahalanobis distance,
#'   Mahalanobis distance, chi-squared cutoff, p-value, and
#'   outlier classification.}
#'   \item{outliers}{A data frame containing observations
#'   classified as outliers.}
#'
#' @details
#' Test-data preparation and validation are handled by the
#' internal helper \code{.odat_prepare_reference_test()}.
#' Invalid or incomplete observations are excluded from
#' distance calculations and retain their corresponding status
#' in the results.
#'
#' An observation is classified as an outlier when its squared
#' Mahalanobis distance exceeds the chi-squared cutoff with
#' degrees of freedom equal to the number of selected variables.
#'
#' @examples
#' \dontrun{
#' reference_model <- odat_fit_common_reference_models(
#'   reference_data = reference_data
#' )
#'
#' result <- odat_detect_md_reference(
#'   data = test_data,
#'   reference_model = reference_model
#' )
#' result$summary
#' }
#'
#' @export

odat_detect_md_reference <- function(data, reference_model) {
  
  prepared <- .odat_prepare_reference_test(data, reference_model)
  
  valid_x <- prepared$valid_x
  center <- reference_model$classical_center
  covariance_matrix <- reference_model$classical_covariance
  
  md_squared <- stats::mahalanobis(
    x = valid_x,
    center = center,
    cov = covariance_matrix
  )
  
  md_distance <- sqrt(md_squared)
  
  cutoff <- stats::qchisq(
    1 - reference_model$alpha,
    df = prepared$p
  )
  
  p_values <- stats::pchisq(
    md_squared,
    df = prepared$p,
    lower.tail = FALSE
  )
  
  outlier_flag <- md_squared > cutoff
  
  results <- data.frame(
    Observation = seq_len(prepared$n_total),
    Status = prepared$status,
    MD_Squared = NA_real_,
    MD_Distance = NA_real_,
    Chi_Square_Cutoff = cutoff,
    P_Value = NA_real_,
    Outlier = FALSE
  )
  
  results$MD_Squared[prepared$valid_index] <- md_squared
  results$MD_Distance[prepared$valid_index] <- md_distance
  results$P_Value[prepared$valid_index] <- p_values
  results$Outlier[prepared$valid_index] <- outlier_flag
  
  summary_result <- data.frame(
    Method = "Reference-Based Mahalanobis Distance",
    Observations = prepared$n_total,
    Variables = prepared$p,
    Valid_Observations = prepared$n_valid,
    Excluded_Observations = prepared$n_total - prepared$n_valid,
    Significance_Level = reference_model$alpha,
    Chi_Square_Cutoff = cutoff,
    Outliers_Detected = sum(outlier_flag)
  )
  
  output <- list(
    method = "Reference-Based Mahalanobis Distance",
    variables = prepared$variables,
    reference_center = center,
    reference_covariance = covariance_matrix,
    summary = summary_result,
    results = results,
    outliers = results[results$Outlier, , drop = FALSE]
  )
  
  class(output) <- "odat_multivariate_detection"
  
  return(output)
}


# ------------------------------------------------------------
# 2. Robust MCD using reference estimates
# ------------------------------------------------------------

#' Detect Outliers Using Reference-Based Robust Mahalanobis Distance
#'
#' Identifies multivariate outliers using robust Mahalanobis
#' distances calculated from a previously fitted common
#' reference model.
#'
#' The function uses the robust reference center and covariance
#' matrix estimated through the Minimum Covariance Determinant
#' (MCD) method. Squared robust Mahalanobis distances are
#' compared with a chi-squared cutoff to identify outliers.
#'
#' @param data A data frame containing the test observations.
#'   It must contain the variables used to fit the reference model.
#' @param reference_model An object produced by
#'   [odat_fit_common_reference_models()], containing the robust
#'   reference center, robust covariance matrix, selected
#'   variables, and significance level.
#'
#' @return An object of class \code{odat_multivariate_detection},
#'   containing:
#'   \item{method}{Detection method name.}
#'   \item{variables}{Variables used in the detection procedure.}
#'   \item{robust_center}{Robust MCD reference location estimate.}
#'   \item{robust_covariance}{Robust MCD reference covariance matrix.}
#'   \item{summary}{A summary data frame containing the total,
#'   valid, and excluded observations, number of variables,
#'   significance level, chi-squared cutoff, and number of
#'   detected outliers.}
#'   \item{results}{An observation-level data frame containing
#'   observation index, status, squared robust Mahalanobis
#'   distance, robust Mahalanobis distance, chi-squared cutoff,
#'   p-value, and outlier classification.}
#'   \item{outliers}{A data frame containing observations
#'   classified as outliers.}
#'
#' @details
#' Test-data preparation and validation are handled by the
#' internal helper \code{.odat_prepare_reference_test()}.
#' Invalid or incomplete observations are excluded from
#' distance calculations and retain their corresponding status
#' in the results.
#'
#' An observation is classified as an outlier when its squared
#' robust Mahalanobis distance exceeds the chi-squared cutoff
#' with degrees of freedom equal to the number of selected
#' variables.
#'
#' @examples
#' \dontrun{
#' reference_model <- odat_fit_common_reference_models(
#'   reference_data = reference_data
#' )
#'
#' result <- odat_detect_mcd_reference(
#'   data = test_data,
#'   reference_model = reference_model
#' )
#' result$summary
#' }
#'
#' @export

odat_detect_mcd_reference <- function(data, reference_model) {
  
  prepared <- .odat_prepare_reference_test(data, reference_model)
  
  valid_x <- prepared$valid_x
  center <- reference_model$robust_center
  covariance_matrix <- reference_model$robust_covariance
  
  md_squared <- stats::mahalanobis(
    x = valid_x,
    center = center,
    cov = covariance_matrix
  )
  
  md_distance <- sqrt(md_squared)
  
  cutoff <- stats::qchisq(
    1 - reference_model$alpha,
    df = prepared$p
  )
  
  p_values <- stats::pchisq(
    md_squared,
    df = prepared$p,
    lower.tail = FALSE
  )
  
  outlier_flag <- md_squared > cutoff
  
  results <- data.frame(
    Observation = seq_len(prepared$n_total),
    Status = prepared$status,
    Robust_MD_Squared = NA_real_,
    Robust_MD_Distance = NA_real_,
    Chi_Square_Cutoff = cutoff,
    P_Value = NA_real_,
    Outlier = FALSE
  )
  
  results$Robust_MD_Squared[prepared$valid_index] <- md_squared
  results$Robust_MD_Distance[prepared$valid_index] <- md_distance
  results$P_Value[prepared$valid_index] <- p_values
  results$Outlier[prepared$valid_index] <- outlier_flag
  
  summary_result <- data.frame(
    Method = "Reference-Based Robust Mahalanobis Distance",
    Observations = prepared$n_total,
    Variables = prepared$p,
    Valid_Observations = prepared$n_valid,
    Excluded_Observations = prepared$n_total - prepared$n_valid,
    Significance_Level = reference_model$alpha,
    Chi_Square_Cutoff = cutoff,
    Outliers_Detected = sum(outlier_flag)
  )
  
  output <- list(
    method = "Reference-Based Robust Mahalanobis Distance",
    variables = prepared$variables,
    robust_center = center,
    robust_covariance = covariance_matrix,
    summary = summary_result,
    results = results,
    outliers = results[results$Outlier, , drop = FALSE]
  )
  
  class(output) <- "odat_multivariate_detection"
  
  return(output)
}


# ------------------------------------------------------------
# 3. PCA Score Distance using reference PCA model
# ------------------------------------------------------------

#' Detect Outliers Using Reference-Based PCA Score Distance
#'
#' Identifies multivariate outliers using PCA score distances
#' calculated from a previously fitted common reference model.
#'
#' The function projects valid test observations onto the
#' retained principal component space of the reference PCA
#' model. Squared score distances are calculated using the
#' corresponding reference eigenvalues and compared with
#' a chi-squared cutoff.
#'
#' @param data A data frame containing the test observations.
#'   It must contain the variables used to fit the reference model.
#' @param reference_model An object produced by
#'   [odat_fit_common_reference_models()], containing the fitted
#'   PCA model, retained component count, eigenvalues, score
#'   cutoff, and selected variables.
#'
#' @return An object of class \code{odat_multivariate_detection},
#'   containing:
#'   \item{method}{Detection method name.}
#'   \item{variables}{Variables used in the detection procedure.}
#'   \item{pca_model}{Fitted reference PCA model.}
#'   \item{scores}{PCA scores of valid test observations on
#'   the retained components.}
#'   \item{eigenvalues}{Eigenvalues of the reference PCA model.}
#'   \item{summary}{A summary data frame containing the total,
#'   valid, and excluded observations, number of variables,
#'   retained components, cumulative variance explained,
#'   chi-squared cutoff, and number of detected outliers.}
#'   \item{results}{An observation-level data frame containing
#'   observation index, status, squared score distance, score
#'   distance, chi-squared cutoff, p-value, and outlier classification.}
#'   \item{outliers}{A data frame containing observations
#'   classified as outliers.}
#'
#' @details
#' Test-data preparation and validation are handled by the
#' internal helper \code{.odat_prepare_reference_test()}.
#' Invalid or incomplete observations are excluded from
#' score-distance calculations and retain their corresponding
#' status in the results.
#'
#' The squared PCA score distance is calculated using the
#' retained PCA scores divided by their corresponding
#' reference eigenvalues. An observation is classified as
#' an outlier when its squared score distance exceeds the
#' reference chi-squared cutoff.
#'
#' @examples
#' \dontrun{
#' reference_model <- odat_fit_common_reference_models(
#'   reference_data = reference_data
#' )
#'
#' result <- odat_detect_pca_score_reference(
#'   data = test_data,
#'   reference_model = reference_model
#' )
#' result$summary
#' }
#'
#' @export

odat_detect_pca_score_reference <- function(data, reference_model) {
  
  prepared <- .odat_prepare_reference_test(data, reference_model)
  
  pca_fit <- reference_model$pca_model
  k <- reference_model$components_retained
  eigenvalues <- reference_model$eigenvalues
  
  # Project test observations onto reference PCA components
  test_scores <- stats::predict(
    pca_fit,
    newdata = as.data.frame(prepared$valid_x)
  )[, seq_len(k), drop = FALSE]
  
  score_squared <- rowSums(
    sweep(
      test_scores^2,
      2,
      eigenvalues[seq_len(k)],
      "/"
    )
  )
  
  score_distance <- sqrt(score_squared)
  
  cutoff <- reference_model$score_cutoff
  
  p_values <- stats::pchisq(
    score_squared,
    df = k,
    lower.tail = FALSE
  )
  
  outlier_flag <- score_squared > cutoff
  
  results <- data.frame(
    Observation = seq_len(prepared$n_total),
    Status = prepared$status,
    Score_Distance_Squared = NA_real_,
    Score_Distance = NA_real_,
    Chi_Square_Cutoff = cutoff,
    P_Value = NA_real_,
    Outlier = FALSE
  )
  
  results$Score_Distance_Squared[prepared$valid_index] <- score_squared
  results$Score_Distance[prepared$valid_index] <- score_distance
  results$P_Value[prepared$valid_index] <- p_values
  results$Outlier[prepared$valid_index] <- outlier_flag
  
  summary_result <- data.frame(
    Method = "Reference-Based PCA Score Distance",
    Observations = prepared$n_total,
    Variables = prepared$p,
    Valid_Observations = prepared$n_valid,
    Excluded_Observations = prepared$n_total - prepared$n_valid,
    Components_Retained = k,
    Cumulative_Variance_Explained =
      reference_model$cumulative_variance[k],
    Chi_Square_Cutoff = cutoff,
    Outliers_Detected = sum(outlier_flag)
  )
  
  output <- list(
    method = "Reference-Based PCA Score Distance",
    variables = prepared$variables,
    pca_model = pca_fit,
    scores = test_scores,
    eigenvalues = eigenvalues,
    summary = summary_result,
    results = results,
    outliers = results[results$Outlier, , drop = FALSE]
  )
  
  class(output) <- "odat_multivariate_detection"
  
  return(output)
}


# ------------------------------------------------------------
# 4. PCA Orthogonal Distance using reference PCA and cutoff
# ------------------------------------------------------------

#' Detect Outliers Using Reference-Based PCA Orthogonal Distance
#'
#' Identifies multivariate outliers using PCA orthogonal
#' distances calculated from a previously fitted common
#' reference model.
#'
#' The function projects valid test observations onto the
#' retained principal component space, reconstructs the
#' standardized observations, and calculates their residual
#' distances from the retained PCA subspace. These distances
#' are compared with the empirical orthogonal-distance cutoff
#' obtained from the reference observations.
#'
#' @param data A data frame containing the test observations.
#'   It must contain the variables used to fit the reference model.
#' @param reference_model An object produced by
#'   [odat_fit_common_reference_models()], containing the fitted
#'   PCA model, retained component count, reference orthogonal-
#'   distance cutoff, and selected variables.
#'
#' @return An object of class \code{odat_multivariate_detection},
#'   containing:
#'   \item{method}{Detection method name.}
#'   \item{variables}{Variables used in the detection procedure.}
#'   \item{pca_model}{Fitted reference PCA model.}
#'   \item{orthogonal_distance}{Orthogonal distances of valid
#'   test observations from the retained PCA subspace.}
#'   \item{residuals}{Reconstruction residuals for valid test
#'   observations.}
#'   \item{summary}{A summary data frame containing the total,
#'   valid, and excluded observations, number of variables,
#'   retained components, empirical reference cutoff, and
#'   number of detected outliers.}
#'   \item{results}{An observation-level data frame containing
#'   observation index, status, orthogonal distance, cutoff,
#'   and outlier classification.}
#'   \item{outliers}{A data frame containing observations
#'   classified as outliers.}
#'
#' @details
#' Test-data preparation and validation are handled by the
#' internal helper \code{.odat_prepare_reference_test()}.
#' Invalid or incomplete observations are excluded from
#' distance calculations and retain their corresponding
#' status in the results.
#'
#' Test observations are standardized using the center and
#' scale values from the reference PCA model. Their retained
#' component scores are used to reconstruct the observations.
#' The Euclidean norm of the reconstruction residuals gives
#' the orthogonal distance.
#'
#' An observation is classified as an outlier when its
#' orthogonal distance exceeds the empirical reference
#' orthogonal-distance cutoff.
#'
#' @examples
#' \dontrun{
#' reference_model <- odat_fit_common_reference_models(
#'   reference_data = reference_data
#' )
#'
#' result <- odat_detect_pca_od_reference(
#'   data = test_data,
#'   reference_model = reference_model
#' )
#' result$summary
#' }
#'
#' @export

odat_detect_pca_od_reference <- function(data, reference_model) {
  
  prepared <- .odat_prepare_reference_test(data, reference_model)
  
  pca_fit <- reference_model$pca_model
  k <- reference_model$components_retained
  
  # Apply the reference centering and scaling
  standardized_test <- sweep(
    prepared$valid_x,
    2,
    pca_fit$center,
    "-"
  )
  
  if (!is.null(pca_fit$scale)) {
    standardized_test <- sweep(
      standardized_test,
      2,
      pca_fit$scale,
      "/"
    )
  }
  
  # Project onto the retained reference PCA components
  test_scores <- stats::predict(
    pca_fit,
    newdata = as.data.frame(prepared$valid_x)
  )[, seq_len(k), drop = FALSE]
  
  retained_loadings <- pca_fit$rotation[
    , seq_len(k), drop = FALSE
  ]
  
  reconstructed <- test_scores %*% t(retained_loadings)
  
  residuals <- standardized_test - reconstructed
  
  orthogonal_distance <- sqrt(
    rowSums(residuals^2)
  )
  
  cutoff <- reference_model$reference_od_cutoff
  
  outlier_flag <- orthogonal_distance > cutoff
  
  results <- data.frame(
    Observation = seq_len(prepared$n_total),
    Status = prepared$status,
    Orthogonal_Distance = NA_real_,
    Cutoff = cutoff,
    Outlier = FALSE
  )
  
  results$Orthogonal_Distance[
    prepared$valid_index
  ] <- orthogonal_distance
  
  results$Outlier[
    prepared$valid_index
  ] <- outlier_flag
  
  summary_result <- data.frame(
    Method = "Reference-Based PCA Orthogonal Distance",
    Observations = prepared$n_total,
    Variables = prepared$p,
    Valid_Observations = prepared$n_valid,
    Excluded_Observations = prepared$n_total - prepared$n_valid,
    Components_Retained = k,
    Empirical_Reference_Cutoff = cutoff,
    Outliers_Detected = sum(outlier_flag)
  )
  
  output <- list(
    method = "Reference-Based PCA Orthogonal Distance",
    variables = prepared$variables,
    pca_model = pca_fit,
    orthogonal_distance = orthogonal_distance,
    residuals = residuals,
    summary = summary_result,
    results = results,
    outliers = results[results$Outlier, , drop = FALSE]
  )
  
  class(output) <- "odat_multivariate_detection"
  
  return(output)
}

