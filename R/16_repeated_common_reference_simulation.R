#' Perform One Common Reference Comparative Simulation
#'
#' Generates independent reference, calibration, and test
#' datasets and compares five multivariate outlier-detection
#' methods using a common reference framework.
#'
#' Classical Mahalanobis Distance, Robust MCD, PCA Score
#' Distance, and Original PCA Orthogonal Distance use models
#' fitted from the common reference dataset. Calibrated PCA
#' Orthogonal Distance uses a separate PCA reference model
#' and calibration dataset.
#'
#' All five methods are evaluated on the same test dataset
#' using its known simulated outlier labels.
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
#'   contaminated test observations. Defaults to 4.
#' @param alpha Significance level used by the detection and
#'   calibration procedures. Defaults to 0.05.
#' @param variance_threshold Cumulative variance threshold
#'   used for PCA component selection. Defaults to 0.8.
#' @param mcd_alpha Coverage proportion used in robust MCD
#'   estimation. Defaults to 0.5.
#' @param seed Optional random-number seed. If supplied,
#'   the function uses related seed values for generating
#'   the reference, calibration, and test datasets.
#'   Defaults to NULL.
#'
#' @return A list containing:
#'   \item{performance}{A data frame containing the confusion-
#'   matrix counts and performance metrics for each detection
#'   method, including sensitivity, specificity, precision,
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
#' according to the specified contamination proportion
#' and shift magnitude.
#'
#' The function uses the common reference models for the
#' first four detection methods and an independently
#' calibrated PCA orthogonal-distance model for the fifth.
#'
#' @examples
#' \dontrun{
#' result <- odat_common_reference_comparison_once(
#'   n_reference = 100,
#'   n_calibration = 100,
#'   n_test = 50,
#'   p = 3,
#'   seed = 1001
#' )
#' result$performance
#' }
#'
#' @export

odat_common_reference_comparison_once <- function(
    n_reference = 1000,
    n_calibration = 1000,
    n_test = 200,
    p = 3,
    rho = 0.50,
    contamination = 0.05,
    shift = 4,
    alpha = 0.05,
    variance_threshold = 0.80,
    mcd_alpha = 0.50,
    seed = NULL
) {
  
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  # Generate independent datasets
  reference_data <- odat_simulate_multivariate(
    n = n_reference,
    p = p,
    contamination = 0,
    rho = rho,
    seed = if (!is.null(seed)) seed + 1 else NULL
  )
  
  calibration_data <- odat_simulate_multivariate(
    n = n_calibration,
    p = p,
    contamination = 0,
    rho = rho,
    seed = if (!is.null(seed)) seed + 2 else NULL
  )
  
  test_data <- odat_simulate_multivariate(
    n = n_test,
    p = p,
    contamination = contamination,
    rho = rho,
    shift = shift,
    seed = if (!is.null(seed)) seed + 3 else NULL
  )
  
  variables <- paste0("X", seq_len(p))
  
  # Fit common reference models
  common_model <- odat_fit_common_reference_models(
    reference_data = reference_data$data,
    variables = variables,
    variance_threshold = variance_threshold,
    alpha = alpha,
    mcd_alpha = mcd_alpha,
    scale_data = TRUE
  )
  
  # Fit PCA reference model
  pca_reference <- odat_pca_reference_model(
    data = reference_data$data,
    variables = variables,
    variance_threshold = variance_threshold,
    scale_data = TRUE
  )
  
  # Fit independent PCA OD calibration model
  calibration_model <- odat_pca_calibrate_orthogonal(
    reference_model = pca_reference,
    calibration_data = calibration_data$data,
    alpha = alpha
  )
  
  # Apply all five detection methods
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
  
  # Extract true outlier classifications
  true_outliers <- test_data$labels$True_Outlier
  
  # Calculate performance measures
  evaluate_one <- function(result, method) {
    
    predicted <- as.logical(result$results$Outlier)
    
    if (length(predicted) != length(true_outliers)) {
      stop("Prediction and true-label lengths do not match.")
    }
    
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
      Sensitivity = ifelse(TP + FN > 0, TP / (TP + FN), NA),
      Specificity = ifelse(TN + FP > 0, TN / (TN + FP), NA),
      Precision = ifelse(TP + FP > 0, TP / (TP + FP), NA),
      FPR = ifelse(TN + FP > 0, FP / (TN + FP), NA),
      Accuracy = (TP + TN) / length(true_outliers),
      F1_Score = ifelse(
        2 * TP + FP + FN > 0,
        2 * TP / (2 * TP + FP + FN),
        NA
      )
    )
  }
  
  performance <- do.call(
    rbind,
    Map(
      evaluate_one,
      detection_results,
      names(detection_results)
    )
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


#' Run Repeated Common Reference Comparative Simulations
#'
#' Performs repeated comparative simulations using the common
#' reference outlier-detection framework.
#'
#' Each replication calls [odat_common_reference_comparison_once()]
#' with a replication-specific random-number seed. Successful
#' performance results are combined, while failed replications
#' are recorded with their corresponding error messages.
#'
#' The function summarizes sensitivity, specificity, precision,
#' false-positive rate, accuracy, and F1 score for each
#' detection method.
#'
#' @param B Number of simulation replications. Must be a
#'   positive integer. Defaults to 1000.
#' @param seed Initial random-number seed. Replication
#'   \code{b} uses \code{seed + b}. Defaults to 16000.
#' @param ... Additional arguments passed to
#'   [odat_common_reference_comparison_once()], such as
#'   reference, calibration, and test sample sizes, number
#'   of variables, correlation, contamination proportion,
#'   shift, significance level, variance threshold, and
#'   MCD coverage proportion.
#'
#' @return A list containing:
#'   \item{summary}{A data frame containing the number of
#'   successful replications and the mean and standard
#'   deviation of sensitivity and specificity, along with
#'   mean precision, false-positive rate, accuracy, and
#'   F1 score for each detection method.}
#'   \item{replications}{A combined data frame containing
#'   performance results from successful replications,
#'   including replication identifiers.}
#'   \item{failures}{A data frame containing failed replication
#'   numbers and their corresponding error messages.}
#'   \item{total_replications}{Requested number of simulation
#'   replications.}
#'   \item{successful_replications}{Number of successful
#'   simulation replications.}
#'
#' @details
#' The function displays progress after each replication.
#' It stops if all simulation replications fail.
#'
#' The standard deviations in the summary are calculated
#' using the sample standard deviation with missing values
#' removed.
#'
#' @examples
#' \dontrun{
#' result <- odat_run_repeated_common_reference(
#'   B = 5,
#'   seed = 16000,
#'   n_reference = 100,
#'   n_calibration = 100,
#'   n_test = 50,
#'   p = 3
#' )
#' result$summary
#' }
#'
#' @export

odat_run_repeated_common_reference <- function(
    B = 1000,
    seed = 16000,
    ...
) {
  
  if (B < 1 || B != as.integer(B)) {
    stop("B must be a positive integer.")
  }
  
  results <- vector("list", B)
  failures <- data.frame(
    Replication = integer(),
    Error = character()
  )
  
  for (b in seq_len(B)) {
    
    cat("Replication:", b, "of", B, "\n")
    
    result <- tryCatch(
      odat_common_reference_comparison_once(
        ...,
        seed = seed + b
      ),
      error = function(e) e
    )
    
    if (inherits(result, "error")) {
      
      failures <- rbind(
        failures,
        data.frame(
          Replication = b,
          Error = conditionMessage(result)
        )
      )
      
    } else {
      
      result$performance$Replication <- b
      results[[b]] <- result$performance
    }
  }
  
  successful_results <- Filter(Negate(is.null), results)
  
  if (length(successful_results) == 0) {
    stop("All replications failed. Inspect the failure messages.")
  }
  
  replication_results <- do.call(
    rbind,
    successful_results
  )
  
  rownames(replication_results) <- NULL
  
  summary_results <- do.call(
    rbind,
    lapply(
      split(replication_results, replication_results$Method),
      function(d) {
        
        metrics <- c(
          "Sensitivity",
          "Specificity",
          "Precision",
          "FPR",
          "Accuracy",
          "F1_Score"
        )
        
        data.frame(
          Method = d$Method[1],
          Successful_Replications = nrow(d),
          Mean_Sensitivity = mean(d$Sensitivity, na.rm = TRUE),
          SD_Sensitivity = sd(d$Sensitivity, na.rm = TRUE),
          Mean_Specificity = mean(d$Specificity, na.rm = TRUE),
          SD_Specificity = sd(d$Specificity, na.rm = TRUE),
          Mean_Precision = mean(d$Precision, na.rm = TRUE),
          Mean_FPR = mean(d$FPR, na.rm = TRUE),
          Mean_Accuracy = mean(d$Accuracy, na.rm = TRUE),
          Mean_F1 = mean(d$F1_Score, na.rm = TRUE)
        )
      }
    )
  )
  
  list(
    summary = summary_results,
    replications = replication_results,
    failures = failures,
    total_replications = B,
    successful_replications = length(successful_results)
  )
}


#' Simulate Multivariate Data with Orthogonal Contamination
#'
#' Generates multivariate observations using a previously fitted
#' PCA reference model and introduces artificial outliers along
#' a discarded principal component direction.
#'
#' The function generates standard normal scores, transforms
#' them using the eigenvalues and loadings of the reference
#' PCA model, and introduces orthogonal shifts into randomly
#' selected observations.
#'
#' @param reference_model An object of class
#'   \code{odat_pca_reference}, produced by
#'   [odat_pca_reference_model()]. It must contain a fitted
#'   PCA model, selected variables, and retained component count.
#' @param n Number of observations to generate. Must be at least
#'   1. Defaults to 200.
#' @param contamination Proportion of observations to contaminate.
#'   Must be between 0 and 1, inclusive. Defaults to 0.05.
#' @param orthogonal_shift Magnitude of the displacement applied
#'   along the discarded principal component direction.
#'   Defaults to 4.
#' @param seed Optional random-number seed for reproducibility.
#'   Defaults to NULL.
#'
#' @return A list containing:
#'   \item{data}{Generated multivariate data frame with variable
#'   names inherited from the reference model.}
#'   \item{labels}{A data frame containing observation indices
#'   and logical true-outlier labels.}
#'   \item{contaminated_indices}{Indices of observations selected
#'   for contamination.}
#'   \item{orthogonal_direction}{Normalized discarded principal
#'   component direction used for the second orthogonal shift.}
#'   \item{summary}{A data frame containing the number of
#'   observations, variables, contamination proportion,
#'   number of true outliers, and orthogonal shift magnitude.}
#'
#' @details
#' The number of contaminated observations is determined by
#' rounding the product of the sample size and contamination
#' proportion.
#'
#' The function requires at least one discarded principal
#' component. It applies two displacement operations to the
#' selected observations: one using the scale-adjusted PCA
#' loading direction and another using the normalized loading
#' direction.
#'
#' @examples
#' \dontrun{
#' reference_model <- odat_pca_reference_model(
#'   data = reference_data,
#'   variables = c("X1", "X2", "X3")
#' )
#'
#' simulated <- odat_simulate_orthogonal_contamination(
#'   reference_model = reference_model,
#'   n = 200,
#'   contamination = 0.05,
#'   orthogonal_shift = 4,
#'   seed = 16001
#' )
#' simulated$summary
#' }
#'
#' @export

odat_simulate_orthogonal_contamination <- function(
    reference_model,
    n = 200,
    contamination = 0.05,
    orthogonal_shift = 4,
    seed = NULL
) {
  
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  if (!inherits(reference_model, "odat_pca_reference")) {
    stop("reference_model must be an ODAT-R PCA reference model.")
  }
  
  if (n < 1 || contamination < 0 || contamination > 1) {
    stop("Invalid sample size or contamination proportion.")
  }
  
  pca <- reference_model$pca_model
  variables <- reference_model$variables
  
  p <- length(variables)
  n_outliers <- round(n * contamination)
  
  # Generate clean observations from reference distribution
  Z <- matrix(
    rnorm(n * p),
    nrow = n,
    ncol = p
  )
  
  # Transform independent standard normal values
  # using reference PCA eigenvectors and eigenvalues
  X_scaled <- Z %*% diag(pca$sdev) %*% t(pca$rotation)
  
  # Restore original variable scales and centres
  X <- sweep(X_scaled, 2, pca$scale, "*")
  X <- sweep(X, 2, pca$center, "+")
  
  # Select contaminated observations
  contaminated_indices <- if (n_outliers > 0) {
    sample(seq_len(n), n_outliers)
  } else {
    integer(0)
  }
  
  # Extract discarded principal component direction
  discarded_component <- reference_model$components_retained + 1
  
  if (discarded_component > ncol(pca$rotation)) {
    stop("No discarded principal component is available.")
  }
  
  # Extract discarded PC direction
  orthogonal_direction <- pca$rotation[
    , discarded_component
  ]
  
  # Transform the direction to original variable scale
  raw_orthogonal_direction <- pca$scale *
    orthogonal_direction
  
  # Apply standardized orthogonal shift
  if (n_outliers > 0) {
    
    X[contaminated_indices, ] <-
      X[contaminated_indices, ] +
      outer(
        rep(orthogonal_shift, n_outliers),
        raw_orthogonal_direction
      )
  }
  
  # Standardize direction vector
  orthogonal_direction <- orthogonal_direction /
    sqrt(sum(orthogonal_direction^2))
  
  # Add contamination along orthogonal direction
  if (n_outliers > 0) {
    
    X[contaminated_indices, ] <-
      X[contaminated_indices, ] +
      outer(
        rep(orthogonal_shift, n_outliers),
        orthogonal_direction
      )
  }
  
  data <- as.data.frame(X)
  names(data) <- variables
  
  labels <- data.frame(
    Observation = seq_len(n),
    True_Outlier = seq_len(n) %in% contaminated_indices
  )
  
  list(
    data = data,
    labels = labels,
    contaminated_indices = contaminated_indices,
    orthogonal_direction = orthogonal_direction,
    summary = data.frame(
      Observations = n,
      Variables = p,
      Contamination = contamination,
      True_Outliers = n_outliers,
      Orthogonal_Shift = orthogonal_shift
    )
  )
}
