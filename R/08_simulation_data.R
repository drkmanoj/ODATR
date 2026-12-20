
# =========================================================
# ODAT-R
# Module 08: Simulation Data Generation
# Function: odat_simulate_multivariate()
# =========================================================

#' Generate Multivariate Data with Controlled Outlier Contamination
#'
#' Simulates multivariate normal observations with a specified
#' correlation structure and introduces a controlled proportion
#' of shifted observations as outliers.
#'
#' @param n Integer specifying the total number of observations.
#'   Must be at least 2. Defaults to 200.
#' @param p Integer specifying the number of numerical variables.
#'   Must be at least 2. Defaults to 3.
#' @param contamination Proportion of observations to be
#'   contaminated. Must be in [0, 1). Defaults to 0.05.
#' @param rho Common pairwise correlation between variables.
#'   Must satisfy \code{-1/(p-1) < rho < 1}. Defaults to 0.5.
#' @param shift Positive value specifying the mean shift applied
#'   to each variable for contaminated observations.
#'   Defaults to 4.
#' @param seed Optional non-negative integer used to set the
#'   random number generator seed. If NULL, the current random
#'   number generator state is used.
#'
#' @return An object of class \code{odat_simulation}, containing:
#'   \itemize{
#'     \item \code{data}: Simulated data frame with variables
#'       named \code{X1}, \code{X2}, and so on.
#'     \item \code{labels}: Data frame containing observation
#'       indices and logical true-outlier labels.
#'     \item \code{summary}: Simulation settings and the actual
#'       contamination proportion.
#'     \item \code{covariance_matrix}: Specified covariance
#'       matrix used to generate the observations.
#'     \item \code{contaminated_indices}: Observation indices
#'       selected for contamination.
#'   }
#'
#' @details
#' The uncontaminated observations are generated from a
#' multivariate normal distribution with zero mean, unit
#' marginal variances, and common pairwise correlation
#' \code{rho}.
#'
#' A number of observations determined by the requested
#' contamination proportion are selected without replacement.
#' These observations are replaced with independently generated
#' multivariate normal observations shifted by \code{shift}
#' in every variable.
#'
#' The actual contamination proportion may differ slightly
#' from the requested proportion because the number of
#' contaminated observations is an integer.
#'
#' Setting \code{seed} makes the simulation reproducible.
#'
#' @examples
#' result <- odat_simulate_multivariate(
#'   n = 200,
#'   p = 3,
#'   contamination = 0.05,
#'   rho = 0.5,
#'   shift = 4,
#'   seed = 123
#' )
#'
#' head(result$data)
#' table(result$labels$True_Outlier)
#' result$summary
#'
#' @export

odat_simulate_multivariate <- function(
    n = 200,
    p = 3,
    contamination = 0.05,
    rho = 0.50,
    shift = 4,
    seed = NULL
) {
  
  # -------------------------------------------------------
  # 1. Input validation
  # -------------------------------------------------------
  
  if (!is.numeric(n) || length(n) != 1 ||
      is.na(n) || !is.finite(n) ||
      n < 2 || n != as.integer(n)) {
    stop("'n' must be an integer greater than or equal to 2.")
  }
  
  if (!is.numeric(p) || length(p) != 1 ||
      is.na(p) || !is.finite(p) ||
      p < 2 || p != as.integer(p)) {
    stop("'p' must be an integer greater than or equal to 2.")
  }
  
  if (!is.numeric(contamination) ||
      length(contamination) != 1 ||
      is.na(contamination) ||
      !is.finite(contamination) ||
      contamination < 0 || contamination >= 1) {
    stop("'contamination' must be between 0 and 1.")
  }
  
  if (!is.numeric(rho) || length(rho) != 1 ||
      is.na(rho) || !is.finite(rho) ||
      rho >= 1 || rho <= -1 / (p - 1)) {
    stop("'rho' must satisfy -1/(p-1) < rho < 1.")
  }
  
  if (!is.numeric(shift) || length(shift) != 1 ||
      is.na(shift) || !is.finite(shift) ||
      shift <= 0) {
    stop("'shift' must be a positive finite number.")
  }
  
  if (!is.null(seed)) {
    if (!is.numeric(seed) || length(seed) != 1 ||
        is.na(seed) || !is.finite(seed) ||
        seed < 0 || seed != as.integer(seed)) {
      stop("'seed' must be a non-negative integer or NULL.")
    }
    set.seed(seed)
  }
  
  # -------------------------------------------------------
  # 2. Construct covariance matrix
  # -------------------------------------------------------
  
  Sigma <- matrix(rho, nrow = p, ncol = p)
  diag(Sigma) <- 1
  
  # -------------------------------------------------------
  # 3. Generate clean multivariate normal observations
  # -------------------------------------------------------
  
  Z <- matrix(
    rnorm(n * p),
    nrow = n,
    ncol = p
  )
  
  clean_data <- Z %*% chol(Sigma)
  
  # -------------------------------------------------------
  # 4. Identify observations to be contaminated
  # -------------------------------------------------------
  
  n_outliers <- if (contamination == 0) {
    0L
  } else {
    max(1L, floor(n * contamination + 0.5))
  }
  
  outlier_indices <- if (n_outliers > 0) {
    sample.int(n, size = n_outliers, replace = FALSE)
  } else {
    integer(0)
  }
  
  # -------------------------------------------------------
  # 5. Generate shifted contaminated observations
  # -------------------------------------------------------
  
  if (n_outliers > 0) {
    
    shifted_mean <- rep(shift, p)
    
    Z_contaminated <- matrix(
      rnorm(n_outliers * p),
      nrow = n_outliers,
      ncol = p
    )
    
    contaminated_data <-
      Z_contaminated %*% chol(Sigma)
    
    contaminated_data <- sweep(
      contaminated_data,
      MARGIN = 2,
      STATS = shifted_mean,
      FUN = "+"
    )
    
    clean_data[outlier_indices, ] <- contaminated_data
  }
  
  # -------------------------------------------------------
  # 6. Convert into data frame
  # -------------------------------------------------------
  
  colnames(clean_data) <- paste0("X", seq_len(p))
  
  simulated_data <- as.data.frame(clean_data)
  
  # -------------------------------------------------------
  # 7. Create true outlier labels
  # -------------------------------------------------------
  
  true_outliers <- rep(FALSE, n)
  true_outliers[outlier_indices] <- TRUE
  
  labels <- data.frame(
    Observation = seq_len(n),
    True_Outlier = true_outliers
  )
  
  # -------------------------------------------------------
  # 8. Simulation information
  # -------------------------------------------------------
  
  actual_contamination <- n_outliers / n
  
  summary_result <- data.frame(
    Sample_Size = n,
    Variables = p,
    Requested_Contamination = contamination,
    Number_of_Outliers = n_outliers,
    Actual_Contamination = actual_contamination,
    Correlation = rho,
    Shift = shift
  )
  
  # -------------------------------------------------------
  # 9. Return simulation object
  # -------------------------------------------------------
  
  result <- list(
    data = simulated_data,
    labels = labels,
    summary = summary_result,
    covariance_matrix = Sigma,
    contaminated_indices = outlier_indices
  )
  
  class(result) <- "odat_simulation"
  
  cat("ODAT-R: Multivariate simulation data generated.\n")
  
  return(result)
}
