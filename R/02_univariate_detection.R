
# ============================================================
# ODAT-R
# MODULE 02 - UNIVARIATE OUTLIER DETECTION
# Method 01: Interquartile Range (IQR)
# Version: 0.1.0
# ============================================================


# ------------------------------------------------------------
# 1. IQR OUTLIER DETECTION FUNCTION
# ------------------------------------------------------------

#' Detect Outliers Using the Interquartile Range Method
#'
#' Identifies univariate outliers using the Interquartile Range
#' (IQR) method based on Tukey's fences.
#'
#' @param data A numeric vector or a data frame containing the
#'   variable to be analysed.
#' @param variable Optional character string specifying the
#'   numerical variable when data is a data frame. Must be NULL
#'   when data is supplied as a numeric vector.
#' @param multiplier Positive finite numeric value used to
#'   determine the lower and upper fences. Defaults to 1.5.
#'
#' @return A list of class \code{odat_detection} containing:
#'   \describe{
#'     \item{method}{Name of the detection method.}
#'     \item{summary}{Summary of the analysis, including
#'       quartiles, IQR, fences, and number of detected outliers.}
#'     \item{results}{Observation-level results containing
#'       observation number, value, status, and outlier indicator.}
#'     \item{outliers}{Data frame containing identified outliers.}
#'   }
#'
#' @details
#' The first and third quartiles are calculated using
#' \code{stats::quantile()} with quantile type 7.
#'
#' The lower and upper fences are calculated as:
#'
#' \deqn{LF = Q_1 - k \times IQR}
#' \deqn{UF = Q_3 + k \times IQR}
#'
#' where \eqn{k} is the specified multiplier.
#' Observations strictly below the lower fence or strictly
#' above the upper fence are identified as outliers.
#'
#' Missing and non-finite observations are retained in the
#' results with their corresponding status indicators.
#' At least four finite observations are required.
#'
#' @examples
#' x <- c(10, 12, 13, 14, 15, 16, 18, 100)
#'
#' result <- odat_detect_iqr(x)
#' result$summary
#' result$outliers
#'
#' @export

odat_detect_iqr <- function(
    data,
    variable = NULL,
    multiplier = 1.5) {
  
  # A. Validate multiplier
  
  if (!is.numeric(multiplier) ||
      length(multiplier) != 1 ||
      !is.finite(multiplier) ||
      multiplier <= 0) {
    
    stop("Multiplier must be a positive finite number.")
  }
  
  # B. Extract numerical variable
  
  if (is.data.frame(data)) {
    
    if (is.null(variable)) {
      stop("Please specify the variable name.")
    }
    
    if (!variable %in% names(data)) {
      stop("Selected variable does not exist.")
    }
    
    x <- data[[variable]]
    
  } else if (is.numeric(data)) {
    
    x <- data
    
    if (!is.null(variable)) {
      stop("Do not specify variable for a numeric vector.")
    }
    
    variable <- "Input"
    
  } else {
    
    stop("Input must be a numeric vector or data frame.")
  }
  
  if (!is.null(dim(x))) {
    stop("Selected input must be a one-dimensional vector.")
  }
  
  if (is.complex(x) || is.logical(x)) {
    stop("Input must contain real numerical observations.")
  }
  
  # C. Identify valid observations
  
  valid <- is.finite(x)
  
  valid_x <- x[valid]
  
  n_total <- length(x)
  n_valid <- length(valid_x)
  
  if (n_valid < 4) {
    stop("At least four finite observations are required.")
  }
  
  # D. Calculate quartiles
  
  Q1 <- as.numeric(
    stats::quantile(
      valid_x,
      probs = 0.25,
      type = 7,
      names = FALSE
    )
  )
  
  Q3 <- as.numeric(
    stats::quantile(
      valid_x,
      probs = 0.75,
      type = 7,
      names = FALSE
    )
  )
  
  IQR_value <- Q3 - Q1
  
  # E. Calculate fences
  
  lower_fence <- Q1 - multiplier * IQR_value
  
  upper_fence <- Q3 + multiplier * IQR_value
  
  # F. Identify outliers
  
  outlier <- rep(NA, n_total)
  
  outlier[valid] <- (
    valid_x < lower_fence |
      valid_x > upper_fence
  )
  
  # G. Create observation-level results
  
  status <- rep("Missing", n_total)
  
  status[valid] <- "Analyzed"
  
  status[!is.na(x) & !is.finite(x)] <- "Non-finite"
  
  results <- data.frame(
    Observation = seq_len(n_total),
    Value = as.numeric(x),
    Status = status,
    Outlier = outlier,
    stringsAsFactors = FALSE
  )
  
  # H. Extract identified outliers
  
  identified <- results[
    !is.na(results$Outlier) &
      results$Outlier,
    ,
    drop = FALSE
  ]
  
  # I. Create summary
  
  summary <- data.frame(
    Method = "IQR",
    Variable = variable,
    Observations = n_total,
    Valid_Observations = n_valid,
    Missing_Observations = sum(is.na(x)),
    Non_Finite_Observations = sum(
      !is.na(x) & !is.finite(x)
    ),
    Q1 = Q1,
    Q3 = Q3,
    IQR = IQR_value,
    Multiplier = multiplier,
    Lower_Fence = lower_fence,
    Upper_Fence = upper_fence,
    Outliers_Detected = nrow(identified)
  )
  
  # J. Return structured output
  
  output <- list(
    method = "Interquartile Range (IQR)",
    summary = summary,
    results = results,
    outliers = identified
  )
  
  class(output) <- "odat_detection"
  
  message("ODAT-R: IQR detection completed.")
  
  if (IQR_value == 0) {
    warning(
      "IQR is zero. Interpret the detected observations carefully."
    )
  }
  
  return(output)
}


# ============================================================
# END OF IQR DETECTION MODULE
# ============================================================


# ============================================================
# ODAT-R
# MODULE 02 - UNIVARIATE OUTLIER DETECTION
# Method 02: Z-SCORE
# ============================================================

#' Detect Outliers Using the Z-Score Method
#'
#' Identifies univariate outliers using standardized Z-scores
#' calculated from the sample mean and sample standard deviation.
#'
#' @param data A numeric vector or a data frame containing the
#'   variable to be analysed.
#' @param variable Optional character string specifying the
#'   numerical variable when data is a data frame. Must be NULL
#'   when data is supplied as a numeric vector.
#' @param threshold Positive finite numeric threshold for the
#'   absolute Z-score. Defaults to 3.
#'
#' @return A list of class \code{odat_detection} containing:
#'   \describe{
#'     \item{method}{Name of the detection method.}
#'     \item{summary}{Summary statistics, threshold and number
#'       of detected outliers.}
#'     \item{results}{Observation-level values, Z-scores,
#'       absolute Z-scores, status and outlier indicators.}
#'     \item{outliers}{Data frame containing identified outliers.}
#'   }
#'
#' @details
#' The sample Z-score is calculated as:
#'
#' \deqn{Z_i = \frac{x_i-\bar{x}}{s}}
#'
#' where \eqn{\bar{x}} is the sample mean and \eqn{s} is the
#' sample standard deviation.
#'
#' An observation is classified as an outlier when:
#'
#' \deqn{|Z_i| > c}
#'
#' where \eqn{c} is the specified threshold.
#'
#' At least three finite observations are required. The
#' standard deviation must be positive and finite. Missing
#' and non-finite observations are retained with appropriate
#' status indicators.
#'
#' @examples
#' x <- c(10, 11, 12, 13, 14, 15, 16, 100)
#'
#' result <- odat_detect_zscore(x)
#' result$summary
#' result$outliers
#'
#' @export

odat_detect_zscore <- function(
    data,
    variable = NULL,
    threshold = 3) {
  
  # A. Validate threshold
  
  if (!is.numeric(threshold) ||
      length(threshold) != 1 ||
      !is.finite(threshold) ||
      threshold <= 0) {
    stop("Threshold must be a positive finite number.")
  }
  
  # B. Extract numerical variable
  
  if (is.data.frame(data)) {
    
    if (is.null(variable)) {
      stop("Please specify the variable name.")
    }
    
    if (!variable %in% names(data)) {
      stop("Selected variable does not exist.")
    }
    
    x <- data[[variable]]
    
  } else if (is.numeric(data)) {
    
    x <- data
    
    if (!is.null(variable)) {
      stop("Do not specify variable for a numeric vector.")
    }
    
    variable <- "Input"
    
  } else {
    
    stop("Input must be a numeric vector or data frame.")
  }
  
  if (!is.null(dim(x)) || is.complex(x) || is.logical(x)) {
    stop("Input must be a one-dimensional real numeric vector.")
  }
  
  # C. Identify valid observations
  
  valid <- is.finite(x)
  valid_x <- x[valid]
  
  n_total <- length(x)
  n_valid <- length(valid_x)
  
  if (n_valid < 3) {
    stop("At least three finite observations are required.")
  }
  
  # D. Calculate mean and standard deviation
  
  sample_mean <- mean(valid_x)
  sample_sd <- stats::sd(valid_x)
  
  if (!is.finite(sample_sd) || sample_sd == 0) {
    stop("Standard deviation is zero or invalid.")
  }
  
  # E. Calculate Z-scores
  
  z_score <- rep(NA_real_, n_total)
  
  z_score[valid] <- (
    valid_x - sample_mean
  ) / sample_sd
  
  # F. Identify outliers
  
  outlier <- rep(NA, n_total)
  
  outlier[valid] <- abs(z_score[valid]) > threshold
  
  # G. Status identification
  
  status <- rep("Missing", n_total)
  
  status[valid] <- "Analyzed"
  
  status[!is.na(x) & !is.finite(x)] <- "Non-finite"
  
  # H. Observation-level results
  
  results <- data.frame(
    Observation = seq_len(n_total),
    Value = as.numeric(x),
    Z_Score = z_score,
    Absolute_Z_Score = abs(z_score),
    Status = status,
    Outlier = outlier
  )
  
  # I. Extract outliers
  
  identified <- results[
    !is.na(results$Outlier) & results$Outlier,
    ,
    drop = FALSE
  ]
  
  # J. Summary
  
  summary <- data.frame(
    Method = "Z-score",
    Variable = variable,
    Observations = n_total,
    Valid_Observations = n_valid,
    Missing_Observations = sum(is.na(x)),
    Non_Finite_Observations = sum(
      !is.na(x) & !is.finite(x)
    ),
    Mean = sample_mean,
    SD = sample_sd,
    Threshold = threshold,
    Outliers_Detected = nrow(identified)
  )
  
  # K. Return results
  
  output <- list(
    method = "Z-score",
    summary = summary,
    results = results,
    outliers = identified
  )
  
  class(output) <- "odat_detection"
  
  message("ODAT-R: Z-score detection completed.")
  
  return(output)
}

# ============================================================
# END OF Z-SCORE METHOD
# ============================================================

# ============================================================
# ODAT-R
# MODULE 02 - UNIVARIATE OUTLIER DETECTION
# Method 03: MODIFIED Z-SCORE USING MAD
# ============================================================

#' Detect Outliers Using the Modified Z-Score Method
#'
#' Identifies univariate outliers using the Modified Z-score
#' based on the Median Absolute Deviation (MAD).
#'
#' @param data A numeric vector or a data frame containing the
#'   variable to be analysed.
#' @param variable Optional character string specifying the
#'   numerical variable when data is a data frame. Must be NULL
#'   when data is supplied as a numeric vector.
#' @param threshold Positive finite numeric threshold for the
#'   absolute Modified Z-score. Defaults to 3.5.
#'
#' @return A list of class \code{odat_detection} containing:
#'   \describe{
#'     \item{method}{Name of the detection method.}
#'     \item{summary}{Summary statistics, including median,
#'       MAD, threshold and number of detected outliers.}
#'     \item{results}{Observation-level values, Modified Z-scores,
#'       absolute Modified Z-scores, status and outlier indicators.}
#'     \item{outliers}{Data frame containing identified outliers.}
#'   }
#'
#' @details
#' The raw MAD is calculated as the median absolute deviation
#' from the sample median, using a consistency constant of 1.
#'
#' The Modified Z-score is calculated as:
#'
#' \deqn{M_i = \frac{0.67448975(x_i-\tilde{x})}{MAD}}
#'
#' where \eqn{\tilde{x}} is the sample median and MAD is the
#' raw median absolute deviation.
#'
#' An observation is classified as an outlier when:
#'
#' \deqn{|M_i| > c}
#'
#' where \eqn{c} is the specified threshold.
#'
#' At least three finite observations are required. A zero
#' or invalid MAD prevents calculation of the Modified Z-score.
#' Missing and non-finite observations are retained with
#' appropriate status indicators.
#'
#' @examples
#' x <- c(10, 11, 12, 13, 14, 15, 16, 100)
#'
#' result <- odat_detect_mad(x)
#' result$summary
#' result$outliers
#'
#' @export

odat_detect_mad <- function(
    data,
    variable = NULL,
    threshold = 3.5) {
  
  # A. Validate threshold
  
  if (!is.numeric(threshold) ||
      length(threshold) != 1 ||
      !is.finite(threshold) ||
      threshold <= 0) {
    stop("Threshold must be a positive finite number.")
  }
  
  # B. Extract numerical variable
  
  if (is.data.frame(data)) {
    
    if (is.null(variable)) {
      stop("Please specify the variable name.")
    }
    
    if (!variable %in% names(data)) {
      stop("Selected variable does not exist.")
    }
    
    x <- data[[variable]]
    
  } else if (is.numeric(data)) {
    
    x <- data
    
    if (!is.null(variable)) {
      stop("Do not specify variable for a numeric vector.")
    }
    
    variable <- "Input"
    
  } else {
    
    stop("Input must be a numeric vector or data frame.")
  }
  
  if (!is.null(dim(x)) || is.complex(x) || is.logical(x)) {
    stop("Input must be a one-dimensional real numeric vector.")
  }
  
  # C. Identify valid observations
  
  valid <- is.finite(x)
  valid_x <- x[valid]
  
  n_total <- length(x)
  n_valid <- length(valid_x)
  
  if (n_valid < 3) {
    stop("At least three finite observations are required.")
  }
  
  # D. Calculate median and MAD
  
  sample_median <- stats::median(valid_x)
  
  mad_raw <- stats::mad(
    valid_x,
    center = sample_median,
    constant = 1,
    na.rm = TRUE
  )
  
  # E. Handle zero MAD
  
  if (!is.finite(mad_raw) || mad_raw == 0) {
    stop(
      "MAD is zero or invalid. ",
      "Modified Z-score cannot be calculated reliably. ",
      "Consider another detection method."
    )
  }
  
  # F. Calculate Modified Z-scores
  
  normal_consistency <- 0.67448975
  
  modified_z <- rep(NA_real_, n_total)
  
  modified_z[valid] <- (
    normal_consistency *
      (valid_x - sample_median)
  ) / mad_raw
  
  # G. Identify outliers
  
  outlier <- rep(NA, n_total)
  
  outlier[valid] <- abs(modified_z[valid]) > threshold
  
  # H. Identify status
  
  status <- rep("Missing", n_total)
  
  status[valid] <- "Analyzed"
  
  status[!is.na(x) & !is.finite(x)] <- "Non-finite"
  
  # I. Observation-level results
  
  results <- data.frame(
    Observation = seq_len(n_total),
    Value = as.numeric(x),
    Modified_Z_Score = modified_z,
    Absolute_Modified_Z = abs(modified_z),
    Status = status,
    Outlier = outlier
  )
  
  # J. Extract outliers
  
  identified <- results[
    !is.na(results$Outlier) & results$Outlier,
    ,
    drop = FALSE
  ]
  
  # K. Summary
  
  summary <- data.frame(
    Method = "Modified Z-score (MAD)",
    Variable = variable,
    Observations = n_total,
    Valid_Observations = n_valid,
    Missing_Observations = sum(is.na(x)),
    Non_Finite_Observations = sum(
      !is.na(x) & !is.finite(x)
    ),
    Median = sample_median,
    MAD = mad_raw,
    Threshold = threshold,
    Outliers_Detected = nrow(identified)
  )
  
  # L. Return results
  
  output <- list(
    method = "Modified Z-score (MAD)",
    summary = summary,
    results = results,
    outliers = identified
  )
  
  class(output) <- "odat_detection"
  
  message("ODAT-R: Modified Z-score detection completed.")
  
  return(output)
}


# ============================================================
# END OF MODIFIED Z-SCORE METHOD
# ============================================================

# ============================================================
# ODAT-R
# METHOD 04: TUKEY'S INNER AND OUTER FENCES
# ============================================================

#' Detect Mild and Extreme Outliers Using Tukey's Fences
#'
#' Identifies and classifies univariate outliers using inner
#' and outer Tukey fences.
#'
#' @param data A numeric vector or a data frame containing the
#'   variable to be analysed.
#' @param variable Optional character string specifying the
#'   numerical variable when data is a data frame. Must be NULL
#'   when data is supplied as a numeric vector.
#' @param inner_multiplier Positive finite numeric multiplier
#'   used to calculate the inner fences. Defaults to 1.5.
#' @param outer_multiplier Positive finite numeric multiplier
#'   used to calculate the outer fences. Must exceed
#'   inner_multiplier. Defaults to 3.
#'
#' @return A list of class \code{odat_detection} containing:
#'   \describe{
#'     \item{method}{Name of the detection method.}
#'     \item{summary}{Quartiles, IQR, inner and outer fences,
#'       and counts of mild and extreme outliers.}
#'     \item{results}{Observation-level values, status,
#'       classification and outlier indicators.}
#'     \item{outliers}{Data frame containing identified outliers.}
#'   }
#'
#' @details
#' Quartiles are calculated using \code{stats::quantile()}
#' with quantile type 7.
#'
#' The inner fences are:
#'
#' \deqn{IF_L = Q_1 - k_1 IQR}
#' \deqn{IF_U = Q_3 + k_1 IQR}
#'
#' The outer fences are:
#'
#' \deqn{OF_L = Q_1 - k_2 IQR}
#' \deqn{OF_U = Q_3 + k_2 IQR}
#'
#' where \eqn{k_1} and \eqn{k_2} are the inner and outer
#' multipliers, respectively, with \eqn{k_2 > k_1}.
#'
#' Observations outside the inner fences are classified as
#' mild outliers, while observations outside the outer fences
#' are classified as extreme outliers. Extreme outliers receive
#' the extreme classification.
#'
#' At least four finite observations are required. Missing
#' and non-finite observations are retained with appropriate
#' status indicators.
#'
#' @examples
#' x <- c(10, 11, 12, 13, 14, 15, 16, 30, 100)
#'
#' result <- odat_detect_tukey(x)
#' result$summary
#' result$outliers
#'
#' @export

odat_detect_tukey <- function(
    data,
    variable = NULL,
    inner_multiplier = 1.5,
    outer_multiplier = 3) {
  
  # A. Validate multipliers
  
  if (!is.numeric(inner_multiplier) ||
      length(inner_multiplier) != 1 ||
      !is.finite(inner_multiplier) ||
      inner_multiplier <= 0) {
    stop("Inner multiplier must be positive and finite.")
  }
  
  if (!is.numeric(outer_multiplier) ||
      length(outer_multiplier) != 1 ||
      !is.finite(outer_multiplier) ||
      outer_multiplier <= inner_multiplier) {
    stop("Outer multiplier must exceed inner multiplier.")
  }
  
  # B. Extract numerical variable
  
  if (is.data.frame(data)) {
    
    if (is.null(variable)) {
      stop("Please specify the variable name.")
    }
    
    if (!variable %in% names(data)) {
      stop("Selected variable does not exist.")
    }
    
    x <- data[[variable]]
    
  } else if (is.numeric(data)) {
    
    x <- data
    
    if (!is.null(variable)) {
      stop("Do not specify variable for a numeric vector.")
    }
    
    variable <- "Input"
    
  } else {
    
    stop("Input must be a numeric vector or data frame.")
  }
  
  if (!is.null(dim(x)) || is.complex(x) || is.logical(x)) {
    stop("Input must be a one-dimensional real numeric vector.")
  }
  
  # C. Identify valid observations
  
  valid <- is.finite(x)
  valid_x <- x[valid]
  
  n_total <- length(x)
  n_valid <- length(valid_x)
  
  if (n_valid < 4) {
    stop("At least four finite observations are required.")
  }
  
  # D. Calculate quartiles and IQR
  
  Q1 <- as.numeric(stats::quantile(
    valid_x, 0.25, type = 7, names = FALSE
  ))
  
  Q3 <- as.numeric(stats::quantile(
    valid_x, 0.75, type = 7, names = FALSE
  ))
  
  IQR_value <- Q3 - Q1
  
  # E. Calculate inner and outer fences
  
  inner_lower <- Q1 - inner_multiplier * IQR_value
  inner_upper <- Q3 + inner_multiplier * IQR_value
  
  outer_lower <- Q1 - outer_multiplier * IQR_value
  outer_upper <- Q3 + outer_multiplier * IQR_value
  
  # F. Classify observations
  
  classification <- rep(NA_character_, n_total)
  
  classification[valid] <- "Regular"
  
  mild <- valid & (
    x < inner_lower | x > inner_upper
  )
  
  extreme <- valid & (
    x < outer_lower | x > outer_upper
  )
  
  classification[mild] <- "Mild Outlier"
  classification[extreme] <- "Extreme Outlier"
  
  # G. Create results
  
  status <- rep("Missing", n_total)
  
  status[valid] <- "Analyzed"
  
  status[!is.na(x) & !is.finite(x)] <- "Non-finite"
  
  results <- data.frame(
    Observation = seq_len(n_total),
    Value = as.numeric(x),
    Status = status,
    Classification = classification,
    Outlier = ifelse(
      valid,
      classification != "Regular",
      NA
    )
  )
  
  # H. Extract outliers
  
  identified <- results[
    !is.na(results$Outlier) & results$Outlier,
    ,
    drop = FALSE
  ]
  
  # I. Summary
  
  summary <- data.frame(
    Method = "Tukey's Fences",
    Variable = variable,
    Observations = n_total,
    Valid_Observations = n_valid,
    Q1 = Q1,
    Q3 = Q3,
    IQR = IQR_value,
    Inner_Lower = inner_lower,
    Inner_Upper = inner_upper,
    Outer_Lower = outer_lower,
    Outer_Upper = outer_upper,
    Mild_Outliers = sum(
      classification == "Mild Outlier",
      na.rm = TRUE
    ),
    Extreme_Outliers = sum(
      classification == "Extreme Outlier",
      na.rm = TRUE
    )
  )
  
  # J. Return results
  
  output <- list(
    method = "Tukey's Fences",
    summary = summary,
    results = results,
    outliers = identified
  )
  
  class(output) <- "odat_detection"
  
  message("ODAT-R: Tukey's Fences completed.")
  
  return(output)
}

# ============================================================
# END OF TUKEY'S FENCES
# ============================================================

# ============================================================
# ODAT-R
# METHOD 05: GRUBBS' TEST
# ============================================================

#' Detect a Single Outlier Using Grubbs' Test
#'
#' Performs Grubbs' statistical test to identify a single
#' potential outlier in a univariate numerical dataset.
#'
#' @param data A numerical vector or a data frame containing
#'   the variable to be analysed. If a data frame contains
#'   exactly one numerical variable, it can be selected automatically.
#' @param variable Optional character string specifying the
#'   numerical variable when data is a data frame. If NULL,
#'   automatic selection is permitted when exactly one numerical
#'   variable is available.
#' @param alternative Character string specifying the alternative
#'   hypothesis. Available choices are \code{"two.sided"},
#'   \code{"greater"}, and \code{"less"}. Defaults to
#'   \code{"two.sided"}.
#' @param alpha Significance level for the test. Must be a
#'   finite value strictly between 0 and 1. Defaults to 0.05.
#'
#' @return A list of class \code{odat_detection} containing:
#'   \describe{
#'     \item{method}{Name of the detection method.}
#'     \item{summary}{Test summary including candidate observation,
#'       candidate value, G-statistic, U-statistic, p-value,
#'       significance level and test alternative.}
#'     \item{results}{Observation-level results indicating the
#'       candidate observation and whether it is identified
#'       as an outlier.}
#'     \item{outliers}{Data frame containing the statistically
#'       significant outlier, if detected.}
#'     \item{test}{Original statistical test result returned
#'       by \code{outliers::grubbs.test()}.}
#'   }
#'
#' @details
#' Grubbs' test is used to test whether the most extreme
#' observation in a univariate sample is an outlier.
#'
#' The test statistic is:
#'
#' \deqn{G = \frac{\max_i |x_i-\bar{x}|}{s}}
#'
#' where \eqn{\bar{x}} is the sample mean and \eqn{s}
#' is the sample standard deviation.
#'
#' The test is performed using \code{outliers::grubbs.test()}
#' with test type 10.
#'
#' The candidate observation is identified according to the
#' selected alternative hypothesis. It is classified as an
#' outlier when its p-value is strictly less than alpha.
#'
#' At least three valid observations and non-zero sample
#' standard deviation are required. Missing, NaN and
#' non-finite observations are excluded from the test and
#' reported separately in the results.
#'
#' @references
#' Grubbs, F. E. (1969). Procedures for detecting outlying
#' observations in samples. Technometrics, 11(1), 1-21.
#'
#' @examples
#' x <- c(10, 11, 12, 13, 14, 15, 16, 100)
#'
#' result <- odat_detect_grubbs(x)
#' result$summary
#' result$outliers
#'
#' @export


odat_detect_grubbs <- function(data,
                               variable = NULL,
                               alternative = "two.sided",
                               alpha = 0.05) {
  
  # --------------------------------------------------
  # 1. Validate significance level
  # --------------------------------------------------
  
  if (!is.numeric(alpha) ||
      length(alpha) != 1 ||
      is.na(alpha) ||
      !is.finite(alpha) ||
      alpha <= 0 ||
      alpha >= 1) {
    stop("alpha must be a single value between 0 and 1.")
  }
  
  # --------------------------------------------------
  # 2. Check package availability
  # --------------------------------------------------
  
  if (!requireNamespace("outliers", quietly = TRUE)) {
    stop("Package 'outliers' is required. Install it using install.packages('outliers').")
  }
  
  # --------------------------------------------------
  # 3. Extract numerical data
  # --------------------------------------------------
  
  if (is.data.frame(data)) {
    
    if (is.null(variable)) {
      
      numeric_vars <- names(data)[
        vapply(data, is.numeric, logical(1))
      ]
      
      if (length(numeric_vars) != 1) {
        stop("Please specify one numerical variable using 'variable'.")
      }
      
      variable <- numeric_vars[1]
    }
    
    if (!variable %in% names(data)) {
      stop("Selected variable does not exist in the dataset.")
    }
    
    x <- data[[variable]]
    variable_name <- variable
    
  } else if (is.atomic(data) && is.null(dim(data))) {
    
    x <- data
    variable_name <- "Input"
    
  } else {
    
    stop("Input must be a numerical vector or data frame.")
  }
  
  if (!is.numeric(x) || is.complex(x)) {
    stop("Selected variable must contain real numerical values.")
  }
  
  # --------------------------------------------------
  # 4. Validate alternative hypothesis
  # --------------------------------------------------
  
  alternative <- match.arg(
    alternative,
    choices = c("two.sided", "greater", "less")
  )
  
  # --------------------------------------------------
  # 5. Identify valid and invalid observations
  # --------------------------------------------------
  
  n_total <- length(x)
  
  valid <- is.finite(x)
  valid_x <- x[valid]
  
  valid_index <- which(valid)
  
  n_valid <- length(valid_x)
  
  if (n_valid < 3) {
    stop("At least three valid observations are required.")
  }
  
  if (length(unique(valid_x)) < 2) {
    stop("Grubbs' test requires variation in the observations.")
  }
  
  if (sd(valid_x) == 0) {
    stop("Standard deviation is zero. Grubbs' test cannot be performed.")
  }
  
  # --------------------------------------------------
  # 6. Identify the candidate observation
  # --------------------------------------------------
  
  sample_mean <- mean(valid_x)
  
  lower_value <- min(valid_x)
  upper_value <- max(valid_x)
  
  lower_deviation <- sample_mean - lower_value
  upper_deviation <- upper_value - sample_mean
  
  lower_is_farther <- lower_deviation > upper_deviation
  
  if (alternative == "greater") {
    
    candidate_value <- upper_value
    opposite_value <- lower_is_farther
    
  } else if (alternative == "less") {
    
    candidate_value <- lower_value
    opposite_value <- !lower_is_farther
    
  } else {
    
    if (lower_is_farther) {
      candidate_value <- lower_value
    } else {
      candidate_value <- upper_value
    }
    
    opposite_value <- FALSE
  }
  
  candidate_position <- which(
    valid_x == candidate_value
  )[1]
  
  candidate_observation <- valid_index[candidate_position]
  
  # --------------------------------------------------
  # 7. Perform Grubbs' test
  # --------------------------------------------------
  
  test_result <- outliers::grubbs.test(
    x = valid_x,
    type = 10,
    opposite = opposite_value,
    two.sided = (alternative == "two.sided")
  )
  
  # --------------------------------------------------
  # 8. Extract test statistics
  # --------------------------------------------------
  
  g_statistic <- unname(test_result$statistic["G"])
  u_statistic <- unname(test_result$statistic["U"])
  
  p_value <- test_result$p.value
  
  significant <- p_value < alpha
  
  # --------------------------------------------------
  # 9. Prepare observation-level results
  # --------------------------------------------------
  
  status <- rep("Valid", n_total)
  
  status[is.na(x) & !is.nan(x)] <- "Missing"
  status[is.nan(x)] <- "NaN"
  status[!is.finite(x) & !is.na(x)] <- "Non-finite"
  
  results <- data.frame(
    Observation = seq_len(n_total),
    Value = x,
    Status = status,
    Candidate = FALSE,
    Outlier = FALSE
  )
  
  results$Candidate[candidate_observation] <- TRUE
  
  results$Outlier[candidate_observation] <- significant
  
  # --------------------------------------------------
  # 10. Prepare summary
  # --------------------------------------------------
  
  summary_result <- data.frame(
    Method = "Grubbs Test",
    Variable = variable_name,
    Observations = n_total,
    Valid_Observations = n_valid,
    Missing_Observations = sum(is.na(x) & !is.nan(x)),
    NaN_Observations = sum(is.nan(x)),
    Non_Finite_Observations = sum(!is.finite(x) & !is.na(x)),
    Mean = sample_mean,
    Standard_Deviation = sd(valid_x),
    Candidate_Observation = candidate_observation,
    Candidate_Value = candidate_value,
    G_Statistic = g_statistic,
    U_Statistic = u_statistic,
    P_Value = p_value,
    Significance_Level = alpha,
    Alternative = alternative,
    Outliers_Detected = as.integer(significant)
  )
  
  # --------------------------------------------------
  # 11. Return results
  # --------------------------------------------------
  
  output <- list(
    method = "Grubbs Test",
    summary = summary_result,
    results = results,
    outliers = results[results$Outlier, , drop = FALSE],
    test = test_result
  )
  
  class(output) <- "odat_detection"
  
  return(output)
}

# ============================================================
# END OF GRUBBS' TEST
# ============================================================

