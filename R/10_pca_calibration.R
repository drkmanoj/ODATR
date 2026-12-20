
# =========================================================
# ODAT-R
# Module 10: PCA Calibration
# Step 1: Reference PCA Model
# =========================================================

#' Build a PCA Reference Model for Orthogonal Distance Analysis
#'
#' Constructs a PCA reference model using a specified set of
#' numerical variables and selects the number of retained
#' components according to a cumulative variance threshold.
#'
#' @param data A data frame containing the reference observations.
#' @param variables Character vector specifying the numerical
#'   variables used to construct the PCA reference model.
#' @param variance_threshold Proportion of cumulative variance
#'   to be explained by the retained components. Must be
#'   strictly between 0 and 1. Defaults to 0.8.
#' @param scale_data Logical value indicating whether variables
#'   should be scaled before PCA. Defaults to TRUE.
#'
#' @return An object of class \code{odat_pca_reference},
#'   containing:
#'   \itemize{
#'     \item \code{pca_model}: Fitted PCA model.
#'     \item \code{variables}: Selected reference variables.
#'     \item \code{components_retained}: Number of retained
#'       principal components.
#'     \item \code{variance_threshold}: Specified cumulative
#'       variance threshold.
#'     \item \code{cumulative_variance}: Cumulative variance
#'       proportions for all principal components.
#'     \item \code{scale_data}: Scaling setting used in PCA.
#'     \item \code{reference_sample_size}: Number of reference
#'       observations.
#'   }
#'
#' @details
#' The function performs PCA using \code{stats::prcomp()}
#' after centering and optionally scaling the selected variables.
#'
#' The number of retained components is the smallest number
#' whose cumulative explained variance reaches the specified
#' threshold.
#'
#' All reference observations must have finite values.
#' The reference sample size must exceed the number of variables,
#' and constant variables are not permitted.
#'
#' Fewer than all variables must be retained to allow
#' Orthogonal Distance analysis using the residual dimensions.
#'
#' @examples
#' set.seed(123)
#' generate_pca_data <- function(n) {
#'   z1 <- rnorm(n)
#'   z2 <- rnorm(n)
#'   data.frame(
#'     X1 = z1 + rnorm(n, sd = 0.10),
#'     X2 = z1 + rnorm(n, sd = 0.10),
#'     X3 = z2 + rnorm(n, sd = 0.10)
#'   )
#' }
#'
#' reference_data <- generate_pca_data(100)
#'
#' reference_model <- odat_pca_reference_model(
#'   data = reference_data,
#'   variables = c("X1", "X2", "X3"),
#'   variance_threshold = 0.8
#' )
#'
#' reference_model$components_retained
#' reference_model$cumulative_variance
#'
#' @seealso \code{\link{odat_pca_calibrate_orthogonal}},
#'   \code{\link{odat_detect_pca_orthogonal_calibrated}}
#'
#' @export

odat_pca_reference_model <- function(
    data,
    variables,
    variance_threshold = 0.80,
    scale_data = TRUE
) {
  
  # Input validation
  if (!is.data.frame(data)) {
    stop("'data' must be a data frame.")
  }
  
  if (!all(variables %in% names(data))) {
    stop("Selected variables are not available in data.")
  }
  
  if (!all(vapply(data[variables], is.numeric, logical(1)))) {
    stop("All selected variables must be numeric.")
  }
  
  if (!is.numeric(variance_threshold) ||
      length(variance_threshold) != 1 ||
      is.na(variance_threshold) ||
      variance_threshold <= 0 ||
      variance_threshold >= 1) {
    stop("'variance_threshold' must be between 0 and 1.")
  }
  
  # Extract reference data
  X <- as.matrix(data[, variables, drop = FALSE])
  
  if (any(!is.finite(X))) {
    stop("Reference data must not contain missing or non-finite values.")
  }
  
  if (nrow(X) <= ncol(X)) {
    stop("Reference sample size must exceed the number of variables.")
  }
  
  if (any(apply(X, 2, sd) == 0)) {
    stop("Constant variables are not permitted.")
  }
  
  # Fit PCA
  pca_model <- prcomp(
    X,
    center = TRUE,
    scale. = scale_data
  )
  
  # Determine retained components
  explained_variance <-
    pca_model$sdev^2 / sum(pca_model$sdev^2)
  
  cumulative_variance <- cumsum(explained_variance)
  
  k <- which(
    cumulative_variance >= variance_threshold
  )[1]
  
  if (is.na(k) || k >= ncol(X)) {
    stop(
      "The selected variance threshold must retain fewer than ",
      "all variables for Orthogonal Distance analysis."
    )
  }
  
  # Return reference model
  result <- list(
    pca_model = pca_model,
    variables = variables,
    components_retained = k,
    variance_threshold = variance_threshold,
    cumulative_variance = cumulative_variance,
    scale_data = scale_data,
    reference_sample_size = nrow(X)
  )
  
  class(result) <- "odat_pca_reference"
  
  return(result)
}


# =========================================================
# Step 2: Independent OD Calibration
# =========================================================

#' Calibrate the PCA Orthogonal Distance Cutoff
#'
#' Calculates an empirical orthogonal-distance cutoff using
#' an independent calibration dataset and an existing PCA
#' reference model.
#'
#' @param reference_model An object of class
#'   \code{odat_pca_reference}, created by
#'   \code{odat_pca_reference_model()}.
#' @param calibration_data A data frame containing independent
#'   calibration observations for all variables included in
#'   the reference model.
#' @param alpha Upper-tail probability used to determine the
#'   empirical orthogonal-distance cutoff. Must be strictly
#'   between 0 and 1. Defaults to 0.05.
#'
#' @return An object of class \code{odat_pca_od_calibration},
#'   containing:
#'   \itemize{
#'     \item \code{cutoff}: Calibrated empirical
#'       orthogonal-distance cutoff.
#'     \item \code{alpha}: Specified upper-tail probability.
#'     \item \code{calibration_sample_size}: Number of
#'       calibration observations.
#'     \item \code{orthogonal_distances}: Calculated
#'       calibration orthogonal distances.
#'     \item \code{variables}: Variables used for calibration.
#'     \item \code{components_retained}: Number of retained
#'       principal components.
#'   }
#'
#' @details
#' The function applies the centering and optional scaling
#' parameters stored in the PCA reference model to the
#' calibration observations.
#'
#' The retained PCA loadings are used to reconstruct the
#' transformed calibration observations. Orthogonal distances
#' are calculated as the Euclidean norms of the reconstruction
#' residuals.
#'
#' The empirical cutoff is obtained using the
#' \code{1 - alpha} quantile with quantile type 8.
#'
#' The calibration dataset must contain finite values for
#' all reference variables and at least 20 observations.
#'
#' @examples
#' set.seed(123)
#' generate_pca_data <- function(n) {
#'   z1 <- rnorm(n)
#'   z2 <- rnorm(n)
#'   data.frame(
#'     X1 = z1 + rnorm(n, sd = 0.10),
#'     X2 = z1 + rnorm(n, sd = 0.10),
#'     X3 = z2 + rnorm(n, sd = 0.10)
#'   )
#' }
#'
#' reference_data <- generate_pca_data(100)
#' calibration_data <- generate_pca_data(30)
#'
#' reference_model <- odat_pca_reference_model(
#'   reference_data,
#'   variables = c("X1", "X2", "X3")
#' )
#'
#' calibration <- odat_pca_calibrate_orthogonal(
#'   reference_model,
#'   calibration_data
#' )
#'
#' calibration$cutoff
#'
#' @seealso \code{\link{odat_pca_reference_model}},
#'   \code{\link{odat_detect_pca_orthogonal_calibrated}}
#'
#' @export

odat_pca_calibrate_orthogonal <- function(
    reference_model,
    calibration_data,
    alpha = 0.05
) {
  
  # Validate reference model
  if (!inherits(reference_model, "odat_pca_reference")) {
    stop("'reference_model' must be an ODAT-R PCA reference model.")
  }
  
  if (!is.data.frame(calibration_data)) {
    stop("'calibration_data' must be a data frame.")
  }
  
  variables <- reference_model$variables
  
  if (!all(variables %in% names(calibration_data))) {
    stop("Calibration data do not contain all reference variables.")
  }
  
  if (!is.numeric(alpha) || length(alpha) != 1 ||
      is.na(alpha) || alpha <= 0 || alpha >= 1) {
    stop("'alpha' must be between 0 and 1.")
  }
  
  X <- as.matrix(
    calibration_data[, variables, drop = FALSE]
  )
  
  if (any(!is.finite(X))) {
    stop("Calibration data must contain only finite values.")
  }
  
  if (nrow(X) < 20) {
    stop("Calibration sample size must be at least 20.")
  }
  
  # Apply reference PCA transformation
  model <- reference_model$pca_model
  
  X_centered <- sweep(
    X,
    2,
    model$center,
    "-"
  )
  
  if (reference_model$scale_data) {
    X_centered <- sweep(
      X_centered,
      2,
      model$scale,
      "/"
    )
  }
  
  # Reconstruct using retained components
  k <- reference_model$components_retained
  
  loadings <- model$rotation[, seq_len(k), drop = FALSE]
  
  scores <- X_centered %*% loadings
  
  reconstructed <- scores %*% t(loadings)
  
  residuals <- X_centered - reconstructed
  
  # Calculate orthogonal distances
  orthogonal_distance <- sqrt(
    rowSums(residuals^2)
  )
  
  # Independent empirical calibration cutoff
  cutoff <- as.numeric(
    quantile(
      orthogonal_distance,
      probs = 1 - alpha,
      type = 8,
      names = FALSE
    )
  )
  
  result <- list(
    cutoff = cutoff,
    alpha = alpha,
    calibration_sample_size = nrow(X),
    orthogonal_distances = orthogonal_distance,
    variables = variables,
    components_retained = k
  )
  
  class(result) <- "odat_pca_od_calibration"
  
  cat("ODAT-R: Independent OD calibration completed.\n")
  
  return(result)
}


# =========================================================
# Step 3: Calibrated PCA Orthogonal Distance Detection
# =========================================================

#' Detect Outliers Using Calibrated PCA Orthogonal Distance
#'
#' Identifies multivariate outliers in test data using a
#' previously constructed PCA reference model and an
#' independently calibrated orthogonal-distance cutoff.
#'
#' @param data A data frame containing the test observations.
#' @param reference_model An object of class
#'   \code{odat_pca_reference}, created by
#'   \code{odat_pca_reference_model()}.
#' @param calibration_model An object of class
#'   \code{odat_pca_od_calibration}, created by
#'   \code{odat_pca_calibrate_orthogonal()}.
#'
#' @return An object of class \code{odat_multivariate_detection},
#'   containing:
#'   \itemize{
#'     \item \code{summary}: Summary of the detection method,
#'       observations, variables, retained components,
#'       calibration cutoff, and detected outliers.
#'     \item \code{results}: Observation-level orthogonal
#'       distances, cutoff values, and outlier indicators.
#'     \item \code{outliers}: Observations classified as outliers.
#'     \item \code{reference_model}: PCA reference model used.
#'     \item \code{calibration_model}: Calibration object used.
#'   }
#'
#' @details
#' The function validates the supplied reference and
#' calibration objects and checks that the test data contain
#' all variables required by the reference model.
#'
#' Test observations are transformed using the centering
#' and optional scaling parameters stored in the PCA
#' reference model.
#'
#' The retained PCA loadings are used to reconstruct the
#' transformed observations. Orthogonal distances are
#' calculated from the reconstruction residuals.
#'
#' An observation is classified as an outlier when its
#' orthogonal distance is strictly greater than the
#' independently calibrated cutoff.
#'
#' All test observations must contain finite values.
#'
#' @examples
#' set.seed(123)
#' generate_pca_data <- function(n) {
#'   z1 <- rnorm(n)
#'   z2 <- rnorm(n)
#'   data.frame(
#'     X1 = z1 + rnorm(n, sd = 0.10),
#'     X2 = z1 + rnorm(n, sd = 0.10),
#'     X3 = z2 + rnorm(n, sd = 0.10)
#'   )
#' }
#'
#' reference_data <- generate_pca_data(100)
#' calibration_data <- generate_pca_data(30)
#'
#' test_data <- generate_pca_data(20)
#'
#' reference_model <- odat_pca_reference_model(
#'   reference_data,
#'   variables = c("X1", "X2", "X3"),
#'   variance_threshold = 0.80
#' )
#'
#' calibration_model <- odat_pca_calibrate_orthogonal(
#'   reference_model,
#'   calibration_data
#' )
#'
#' result <- odat_detect_pca_orthogonal_calibrated(
#'   test_data,
#'   reference_model,
#'   calibration_model
#' )
#'
#' result$summary
#' result$outliers
#'
#' @seealso \code{\link{odat_pca_reference_model}},
#'   \code{\link{odat_pca_calibrate_orthogonal}}
#'
#' @export

odat_detect_pca_orthogonal_calibrated <- function(
    data,
    reference_model,
    calibration_model
) {
  
  if (!is.data.frame(data)) {
    stop("'data' must be a data frame.")
  }
  
  if (!inherits(reference_model, "odat_pca_reference")) {
    stop("Invalid reference PCA model.")
  }
  
  if (!inherits(calibration_model, "odat_pca_od_calibration")) {
    stop("Invalid OD calibration object.")
  }
  
  variables <- reference_model$variables
  
  if (!all(variables %in% names(data))) {
    stop("Test data do not contain all reference variables.")
  }
  
  X <- as.matrix(data[, variables, drop = FALSE])
  
  if (any(!is.finite(X))) {
    stop("Test data must contain only finite values.")
  }
  
  if (nrow(X) == 0) {
    stop("Test data must contain at least one observation.")
  }
  
  # Apply reference PCA transformation
  model <- reference_model$pca_model
  
  X_centered <- sweep(X, 2, model$center, "-")
  
  if (reference_model$scale_data) {
    X_centered <- sweep(X_centered, 2, model$scale, "/")
  }
  
  # Project onto retained PCA components
  k <- reference_model$components_retained
  
  loadings <- model$rotation[, seq_len(k), drop = FALSE]
  
  scores <- X_centered %*% loadings
  
  reconstructed <- scores %*% t(loadings)
  
  residuals <- X_centered - reconstructed
  
  # Calculate Orthogonal Distance
  OD <- sqrt(rowSums(residuals^2))
  
  # Apply independent calibration cutoff
  cutoff <- calibration_model$cutoff
  
  outlier_flag <- OD > cutoff
  
  results <- data.frame(
    Observation = seq_len(nrow(X)),
    Orthogonal_Distance = OD,
    Cutoff = cutoff,
    Outlier = outlier_flag
  )
  
  output <- list(
    summary = data.frame(
      Method = "Calibrated PCA Orthogonal Distance",
      Observations = nrow(X),
      Variables = ncol(X),
      Components_Retained = k,
      Calibration_Cutoff = cutoff,
      Outliers_Detected = sum(outlier_flag)
    ),
    results = results,
    outliers = results[outlier_flag, , drop = FALSE],
    reference_model = reference_model,
    calibration_model = calibration_model
  )
  
  class(output) <- "odat_multivariate_detection"
  
  cat("ODAT-R: Calibrated PCA Orthogonal Distance detection completed.\n")
  
  return(output)
}
