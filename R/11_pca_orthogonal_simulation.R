
# ============================================================
# ODAT-R
# Module 11: Repeated Simulation for Calibrated PCA OD
# ============================================================


# ------------------------------------------------------------
# Function 1: One independent simulation replication
# ------------------------------------------------------------

#' Run One Calibrated PCA Orthogonal Distance Simulation
#'
#' Performs one simulation replication to evaluate calibrated
#' PCA Orthogonal Distance detection using independent reference,
#' calibration, and test datasets.
#'
#' @param n_reference Integer specifying the number of
#'   observations in the reference dataset. Must exceed the
#'   number of variables. Defaults to 1000.
#' @param n_calibration Integer specifying the number of
#'   calibration observations. Must be at least 20.
#'   Defaults to 1000.
#' @param n_test Integer specifying the number of test
#'   observations. Must exceed the number of variables.
#'   Defaults to 200.
#' @param p Integer specifying the number of numerical
#'   variables. Must be at least 2. Defaults to 3.
#' @param rho Common pairwise correlation between variables.
#'   Must satisfy \code{-1/(p-1) < rho < 1}.
#'   Defaults to 0.5.
#' @param contamination Proportion of test observations to
#'   contaminate. Must be in [0, 1). Defaults to 0.05.
#' @param shift Positive displacement magnitude applied along
#'   the first discarded PCA direction. Defaults to 8.
#' @param variance_threshold Cumulative variance threshold
#'   used to determine the number of retained principal
#'   components. Defaults to 0.8.
#' @param alpha Upper-tail probability used for orthogonal
#'   distance calibration. Defaults to 0.05.
#' @param scale_data Logical value indicating whether variables
#'   should be scaled during PCA. Defaults to TRUE.
#'
#' @return A list containing:
#'   \itemize{
#'     \item \code{performance}: Outlier detection performance
#'       measures returned by \code{odat_evaluate_detection()}.
#'     \item \code{reference_model}: Constructed PCA reference model.
#'     \item \code{calibration_model}: Calibrated orthogonal-distance
#'       cutoff model.
#'     \item \code{detection_result}: Detection results for the
#'       simulated test dataset.
#'     \item \code{true_outliers}: Indices of contaminated
#'       test observations.
#'     \item \code{detected_outliers}: Indices identified as
#'       outliers by the calibrated detection method.
#'   }
#'
#' @details
#' Three independent multivariate normal datasets are generated
#' using a common correlation matrix.
#'
#' The reference dataset is used to construct a PCA reference
#' model, while the calibration dataset is used to estimate
#' the empirical orthogonal-distance cutoff.
#'
#' Contamination is introduced into the test dataset by
#' shifting selected observations along the first discarded
#' principal component direction.
#'
#' Calibrated PCA Orthogonal Distance detection is then applied
#' to the test dataset. Detection performance is evaluated
#' using the known contaminated observation indices.
#'
#' @examples
#' result <- odat_simulate_pca_od_once(
#'   n_reference = 100,
#'   n_calibration = 50,
#'   n_test = 50,
#'   p = 3,
#'   contamination = 0.05
#' )
#'
#' result$performance
#' result$detection_result$summary
#'
#' @seealso \code{\link{odat_run_pca_od_simulation}},
#'   \code{\link{odat_pca_reference_model}},
#'   \code{\link{odat_pca_calibrate_orthogonal}},
#'   \code{\link{odat_detect_pca_orthogonal_calibrated}}
#'
#' @export

odat_simulate_pca_od_once <- function(
    n_reference = 1000,
    n_calibration = 1000,
    n_test = 200,
    p = 3,
    rho = 0.50,
    contamination = 0.05,
    shift = 8,
    variance_threshold = 0.80,
    alpha = 0.05,
    scale_data = TRUE
) {
  if (!requireNamespace("MASS", quietly = TRUE)) {
    stop(
      "Package 'MASS' is required for this simulation. ",
      "Please install it using install.packages('MASS').",
      call. = FALSE
    )
  }
  
  # Validate simulation parameters
  if (n_reference <= p || n_calibration < 20 || n_test <= p) {
    stop("Invalid sample sizes.")
  }
  
  if (p < 2 || rho <= -1/(p-1) || rho >= 1) {
    stop("Invalid number of variables or correlation.")
  }
  
  if (contamination < 0 || contamination >= 1) {
    stop("Contamination must be between 0 and 1.")
  }
  
  # Generate equicorrelation covariance matrix
  Sigma <- matrix(rho, nrow = p, ncol = p)
  diag(Sigma) <- 1
  
  variable_names <- paste0("X", seq_len(p))
  
  # Generate independent clean reference data
  reference_data <- as.data.frame(
    MASS::mvrnorm(
      n = n_reference,
      mu = rep(0, p),
      Sigma = Sigma
    )
  )
  
  names(reference_data) <- variable_names
  
  # Fit PCA reference model
  reference_model <- odat_pca_reference_model(
    data = reference_data,
    variables = variable_names,
    variance_threshold = variance_threshold,
    scale_data = scale_data
  )
  
  k <- reference_model$components_retained
  
  if (k >= p) {
    stop("No discarded PCA component available.")
  }
  
  # Generate independent clean calibration data
  calibration_data <- as.data.frame(
    MASS::mvrnorm(
      n = n_calibration,
      mu = rep(0, p),
      Sigma = Sigma
    )
  )
  
  names(calibration_data) <- variable_names
  
  # Estimate independent OD calibration cutoff
  calibration_model <- odat_pca_calibrate_orthogonal(
    reference_model = reference_model,
    calibration_data = calibration_data,
    alpha = alpha
  )
  
  # Generate independent test data
  test_data <- as.data.frame(
    MASS::mvrnorm(
      n = n_test,
      mu = rep(0, p),
      Sigma = Sigma
    )
  )
  
  names(test_data) <- variable_names
  
  # Determine number of contaminated observations
  n_contaminated <- round(n_test * contamination)
  
  # Select true outlier indices
  true_outliers <- if (n_contaminated > 0) {
    sample(seq_len(n_test), n_contaminated)
  } else {
    integer(0)
  }
  
  # Identify first discarded PCA direction
  discarded_direction <- reference_model$pca_model$rotation[
    , k + 1
  ]
  
  # Convert direction to original data scale
  if (scale_data) {
    discarded_direction <- discarded_direction *
      reference_model$pca_model$scale
  }
  
  # Introduce contamination along discarded direction
  if (n_contaminated > 0) {
    
    test_data[true_outliers, ] <-
      test_data[true_outliers, ] +
      matrix(
        rep(shift * discarded_direction, n_contaminated),
        nrow = n_contaminated,
        byrow = TRUE
      )
  }
  
  # Apply calibrated PCA OD detector
  detection_result <- odat_detect_pca_orthogonal_calibrated(
    data = test_data,
    reference_model = reference_model,
    calibration_model = calibration_model
  )
  
  detected_outliers <- detection_result$results$Observation[
    detection_result$results$Outlier
  ]
  
  # Evaluate detection performance
  performance <- odat_evaluate_detection(
    detected = detected_outliers,
    true_outliers = true_outliers,
    n = n_test
  )
  
  return(
    list(
      performance = performance,
      reference_model = reference_model,
      calibration_model = calibration_model,
      detection_result = detection_result,
      true_outliers = true_outliers,
      detected_outliers = detected_outliers
    )
  )
}


# ------------------------------------------------------------
# Function 2: Repeated simulation experiment
# ------------------------------------------------------------

#' Run Repeated Calibrated PCA Orthogonal Distance Simulations
#'
#' Performs repeated simulation replications to evaluate the
#' performance of calibrated PCA Orthogonal Distance detection
#' under controlled multivariate contamination.
#'
#' @param B Positive integer specifying the number of simulation
#'   replications. Defaults to 20.
#' @param n_reference Number of observations in each reference
#'   dataset. Defaults to 1000.
#' @param n_calibration Number of observations in each calibration
#'   dataset. Defaults to 1000.
#' @param n_test Number of observations in each test dataset.
#'   Defaults to 200.
#' @param p Number of numerical variables. Defaults to 3.
#' @param rho Common pairwise correlation between variables.
#'   Defaults to 0.5.
#' @param contamination Proportion of test observations to
#'   contaminate. Defaults to 0.05.
#' @param shift Positive displacement magnitude applied along
#'   the first discarded PCA direction. Defaults to 8.
#' @param variance_threshold Cumulative variance threshold
#'   used to select retained principal components. Defaults to 0.8.
#' @param alpha Upper-tail probability used for orthogonal
#'   distance calibration. Defaults to 0.05.
#' @param scale_data Logical value indicating whether variables
#'   should be scaled during PCA. Defaults to TRUE.
#' @param seed Integer specifying the random number generator
#'   seed for reproducibility. Defaults to 5000.
#'
#' @return An object of class \code{odat_pca_od_simulation},
#'   containing:
#'   \itemize{
#'     \item \code{settings}: Simulation settings, including
#'       requested, successful, and failed replication counts.
#'     \item \code{replication_results}: Performance measures
#'       from successful replications.
#'     \item \code{summary}: Summary of sensitivity, specificity,
#'       false-positive rate, precision, accuracy, and F1-score,
#'       including valid replication counts, means, standard
#'       deviations, and Monte Carlo standard errors.
#'     \item \code{failures}: Replication numbers and associated
#'       error messages for failed simulations.
#'   }
#'
#' @details
#' Each replication calls \code{odat_simulate_pca_od_once()}
#' using the specified simulation settings.
#'
#' Successful and failed replications are recorded separately.
#' If every replication fails, the function stops with an error.
#'
#' For each performance measure, the function calculates the
#' mean, standard deviation, and Monte Carlo standard error
#' using finite values from successful replications.
#'
#' The random number generator is initialized using \code{seed}
#' before the simulation loop.
#'
#' Progress is reported after every five replications.
#'
#' @examples
#' result <- odat_run_pca_od_simulation(
#'   B = 5,
#'   n_reference = 100,
#'   n_calibration = 50,
#'   n_test = 50,
#'   p = 3,
#'   seed = 5000
#' )
#'
#' result$summary
#' result$settings
#' result$failures
#'
#' @seealso \code{\link{odat_simulate_pca_od_once}}
#'
#' @export

odat_run_pca_od_simulation <- function(
    B = 20,
    n_reference = 1000,
    n_calibration = 1000,
    n_test = 200,
    p = 3,
    rho = 0.50,
    contamination = 0.05,
    shift = 8,
    variance_threshold = 0.80,
    alpha = 0.05,
    scale_data = TRUE,
    seed = 5000
) {
  
  if (B < 1 || B != as.integer(B)) {
    stop("B must be a positive integer.")
  }
  
  set.seed(seed)
  
  results <- vector("list", B)
  failures <- vector("list", B)
  
  for (b in seq_len(B)) {
    
    tryCatch({
      
      one_result <- odat_simulate_pca_od_once(
        n_reference = n_reference,
        n_calibration = n_calibration,
        n_test = n_test,
        p = p,
        rho = rho,
        contamination = contamination,
        shift = shift,
        variance_threshold = variance_threshold,
        alpha = alpha,
        scale_data = scale_data
      )
      
      results[[b]] <- data.frame(
        Replication = b,
        one_result$performance,
        check.names = FALSE
      )
      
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
  
  # Combine successful replications
  successful_results <- Filter(Negate(is.null), results)
  if (length(successful_results) == 0) {
    
    failed_results <- Filter(Negate(is.null), failures)
    
    failure_table <- do.call(rbind, failed_results)
    
    error_details <- paste(
      paste0(
        "Replication ",
        failure_table$Replication,
        ": ",
        failure_table$Error
      ),
      collapse = "\n"
    )
    
    stop(
      "All simulation replications failed.\n",
      error_details,
      call. = FALSE
    )
  }
  
  replication_results <- do.call(
    rbind,
    successful_results
  )
  
  # Combine failed replications
  failed_results <- Filter(Negate(is.null), failures)
  
  if (length(failed_results) > 0) {
    failure_table <- do.call(rbind, failed_results)
  } else {
    failure_table <- data.frame(
      Replication = integer(0),
      Error = character(0)
    )
  }
  
  # Performance measures to summarize
  metrics <- c(
    "Sensitivity",
    "Specificity",
    "False_Positive_Rate",
    "Precision",
    "Accuracy",
    "F1_Score"
  )
  
  # Calculate mean, SD and Monte Carlo SE
  summary_table <- do.call(
    rbind,
    lapply(metrics, function(metric) {
      
      values <- replication_results[[metric]]
      values <- values[is.finite(values)]
      
      data.frame(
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
    })
  )
  
  output <- list(
    settings = list(
      Replications = B,
      Successful_Replications = nrow(replication_results),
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
  
  class(output) <- "odat_pca_od_simulation"
  
  cat("\nODAT-R: Repeated PCA OD simulation completed.\n")
  
  return(output)
}
