
# ============================================================
# ODAT-R
# Module 12: Comparative Evaluation
# Step 1: Single-replication comparison
# ============================================================

#' Compare Multivariate Outlier Detection Methods
#'
#' Generates independent reference, calibration, and test datasets
#' from a multivariate normal distribution and compares five
#' multivariate outlier-detection methods.
#'
#' The reference dataset is used to construct a PCA reference model,
#' while the calibration dataset is used to calibrate the PCA
#' orthogonal-distance threshold. Artificial outliers are introduced
#' into the test dataset along the first discarded PCA component.
#'
#' The following methods are evaluated:
#' \itemize{
#'   \item Classical Mahalanobis Distance
#'   \item Robust Minimum Covariance Determinant (MCD)
#'   \item PCA Score Distance
#'   \item Original PCA Orthogonal Distance
#'   \item Calibrated PCA Orthogonal Distance
#' }
#'
#' Performance is evaluated using the known simulated outlier labels.
#'
#' @param n_reference Number of observations in the reference dataset.
#'   Defaults to 1000.
#' @param n_calibration Number of observations in the calibration
#'   dataset. Defaults to 1000.
#' @param n_test Number of observations in the test dataset.
#'   Defaults to 200.
#' @param p Number of numerical variables. Defaults to 3.
#' @param rho Pairwise correlation used to construct the equicorrelation
#'   covariance matrix. Defaults to 0.5.
#' @param contamination Proportion of test observations to contaminate.
#'   Defaults to 0.05.
#' @param shift Magnitude of the displacement applied to contaminated
#'   observations along the first discarded PCA component. Defaults to 8.
#' @param alpha Significance level used by the detection and calibration
#'   procedures. Defaults to 0.05.
#' @param variance_threshold Cumulative variance threshold used to
#'   determine the number of retained PCA components. Defaults to 0.8.
#' @param seed Random-number seed for reproducibility. Defaults to 6001.
#'
#' @return An object of class \code{odat_comparative_evaluation},
#'   containing:
#'   \item{settings}{Simulation settings, including sample sizes,
#'   number of variables, correlation, contamination proportion,
#'   shift, and significance level.}
#'   \item{performance}{A data frame containing the performance
#'   measures for each detection method.}
#'   \item{true_outliers}{Indices of contaminated observations in
#'   the test dataset.}
#'   \item{test_data}{The generated test dataset.}
#'   \item{detection_results}{Detection results returned by the
#'   five methods.}
#'
#' @details
#' The reference, calibration, and test datasets are generated
#' independently. The function stops if the fitted PCA reference
#' model retains all components, because no discarded component
#' would be available for introducing contamination.
#'
#' @examples
#' \dontrun{
#' result <- odat_compare_multivariate_methods(
#'   n_reference = 100,
#'   n_calibration = 100,
#'   n_test = 50,
#'   p = 3,
#'   seed = 6001
#' )
#' result$performance
#' }
#'
#' @export

odat_compare_multivariate_methods <- function(
    n_reference = 1000,
    n_calibration = 1000,
    n_test = 200,
    p = 3,
    rho = 0.50,
    contamination = 0.05,
    shift = 8,
    alpha = 0.05,
    variance_threshold = 0.80,
    seed = 6001
) {
  if (!requireNamespace("MASS", quietly = TRUE)) {
    stop(
      "Package 'MASS' is required for this simulation. ",
      "Please install it using install.packages('MASS').",
      call. = FALSE
    )
  }
  
  set.seed(seed)
  
  # ----------------------------------------------------------
  # 1. Generate covariance matrix
  # ----------------------------------------------------------
  
  Sigma <- matrix(rho, nrow = p, ncol = p)
  diag(Sigma) <- 1
  
  variables <- paste0("X", seq_len(p))
  
  # ----------------------------------------------------------
  # 2. Generate independent clean reference data
  # ----------------------------------------------------------
  
  reference_data <- as.data.frame(
    MASS::mvrnorm(
      n = n_reference,
      mu = rep(0, p),
      Sigma = Sigma
    )
  )
  
  names(reference_data) <- variables
  
  # Fit reference PCA model
  reference_model <- odat_pca_reference_model(
    data = reference_data,
    variables = variables,
    variance_threshold = variance_threshold,
    scale_data = TRUE
  )
  
  k <- reference_model$components_retained
  
  if (k >= p) {
    stop("No discarded PCA component available.")
  }
  
  # ----------------------------------------------------------
  # 3. Generate independent calibration data
  # ----------------------------------------------------------
  
  calibration_data <- as.data.frame(
    MASS::mvrnorm(
      n = n_calibration,
      mu = rep(0, p),
      Sigma = Sigma
    )
  )
  
  names(calibration_data) <- variables
  
  calibration_model <- odat_pca_calibrate_orthogonal(
    reference_model = reference_model,
    calibration_data = calibration_data,
    alpha = alpha
  )
  
  # ----------------------------------------------------------
  # 4. Generate common test dataset
  # ----------------------------------------------------------
  
  test_data <- as.data.frame(
    MASS::mvrnorm(
      n = n_test,
      mu = rep(0, p),
      Sigma = Sigma
    )
  )
  
  names(test_data) <- variables
  
  n_contaminated <- round(n_test * contamination)
  
  true_outliers <- if (n_contaminated > 0) {
    sample(seq_len(n_test), n_contaminated)
  } else {
    integer(0)
  }
  
  # Contaminate along discarded PCA direction
  direction <- reference_model$pca_model$rotation[, k + 1]
  
  direction <- direction *
    reference_model$pca_model$scale
  
  if (n_contaminated > 0) {
    test_data[true_outliers, ] <-
      test_data[true_outliers, ] +
      matrix(
        rep(shift * direction, n_contaminated),
        nrow = n_contaminated,
        byrow = TRUE
      )
  }
  
  # ----------------------------------------------------------
  # 5. Run detection methods on the SAME test dataset
  # ----------------------------------------------------------
  
  detection_results <- list()
  
  # Classical Mahalanobis
  detection_results$Classical_MD <- odat_detect_mahalanobis(
    data = test_data,
    variables = variables,
    alpha = alpha
  )
  
  # Robust Mahalanobis
  detection_results$Robust_MCD <- odat_detect_robust_mahalanobis(
    data = test_data,
    variables = variables,
    alpha = alpha
  )
  
  # PCA Score Distance
  detection_results$PCA_Score <- odat_detect_pca_score(
    data = test_data,
    variables = variables,
    variance_threshold = variance_threshold,
    alpha = alpha,
    scale_data = TRUE
  )
  
  # Original PCA Orthogonal Distance
  detection_results$PCA_OD_Original <- odat_detect_pca_orthogonal(
    data = test_data,
    variables = variables,
    variance_threshold = variance_threshold,
    alpha = alpha,
    scale_data = TRUE
  )
  
  # Independently calibrated PCA Orthogonal Distance
  detection_results$PCA_OD_Calibrated <-
    odat_detect_pca_orthogonal_calibrated(
      data = test_data,
      reference_model = reference_model,
      calibration_model = calibration_model
    )
  
  # ----------------------------------------------------------
  # 6. Extract detected observations
  # ----------------------------------------------------------
  
  performance_list <- lapply(
    detection_results,
    function(result) {
      
      detected <- result$results$Observation[
        result$results$Outlier
      ]
      
      odat_evaluate_detection(
        detected = detected,
        true_outliers = true_outliers,
        n = n_test
      )
    }
  )
  
  performance_table <- do.call(
    rbind,
    lapply(names(performance_list), function(method) {
      
      data.frame(
        Method = method,
        performance_list[[method]],
        row.names = NULL
      )
    })
  )
  
  rownames(performance_table) <- NULL
  
  # ----------------------------------------------------------
  # 7. Return comparison results
  # ----------------------------------------------------------
  
  output <- list(
    settings = list(
      Reference_Size = n_reference,
      Calibration_Size = n_calibration,
      Test_Size = n_test,
      Variables = p,
      Correlation = rho,
      Contamination = contamination,
      Shift = shift,
      Alpha = alpha
    ),
    performance = performance_table,
    true_outliers = true_outliers,
    test_data = test_data,
    detection_results = detection_results
  )
  
  class(output) <- "odat_comparative_evaluation"
  
  cat("ODAT-R: Comparative evaluation completed.\n")
  
  return(output)
}
