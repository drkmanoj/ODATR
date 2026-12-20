
# ============================================================
# ODAT-R: Unified Univariate Detection Engine
# File: 03_unified_detection.R
# ============================================================

#' Perform Unified Univariate Outlier Detection
#'
#' Provides a common interface for applying different univariate
#' outlier detection methods within the ODAT-R framework.
#'
#' @param data A numerical vector or a data frame containing
#'   the variable to be analysed.
#' @param variable Optional character string specifying the
#'   numerical variable when data is a data frame. If NULL,
#'   automatic selection is permitted when exactly one numerical
#'   variable is available.
#' @param method Character string specifying the detection method.
#'   Available methods are \code{"IQR"}, \code{"Z-score"},
#'   \code{"MAD"}, \code{"Tukey"}, and \code{"Grubbs"}.
#'   Defaults to \code{"IQR"}.
#' @param ... Additional arguments passed to the selected
#'   detection function, such as \code{multiplier},
#'   \code{threshold}, \code{inner_multiplier},
#'   \code{outer_multiplier}, or \code{alpha}.
#'
#' @return An object inheriting from classes
#'   \code{odat_unified_detection} and \code{odat_detection}.
#'   It contains the method-specific summary, observation-level
#'   results, identified outliers, and the original test result
#'   when applicable. It also includes the selected method and
#'   detection engine information.
#'
#' @details
#' The function validates the input and dispatches the request
#' to the corresponding ODAT-R detection function.
#'
#' The selected method is matched against the available choices.
#' Additional arguments supplied through \code{...} are forwarded
#' to the selected method.
#'
#' The returned object retains the structure of the selected
#' detection method and receives the additional fields
#' \code{engine} and \code{selected_method}.
#'
#' @examples
#' x <- c(10, 11, 12, 13, 14, 15, 16, 100)
#'
#' result <- odat_detect(x, method = "IQR")
#' result$summary
#'
#' result <- odat_detect(x, method = "Z-score", threshold = 3)
#' result$outliers
#'
#' @export

odat_detect <- function(data,
                        variable = NULL,
                        method = "IQR",
                        ...) {
  
  # ----------------------------------------------------------
  # 1. Validate method
  # ----------------------------------------------------------
  
  available_methods <- c(
    "IQR",
    "Z-score",
    "MAD",
    "Tukey",
    "Grubbs"
  )
  
  if (!is.character(method) ||
      length(method) != 1 ||
      is.na(method)) {
    stop("Please specify exactly one detection method.")
  }
  
  method <- match.arg(
    method,
    choices = available_methods
  )
  
  # ----------------------------------------------------------
  # 2. Validate input
  # ----------------------------------------------------------
  
  if (is.null(data)) {
    stop("Data cannot be NULL.")
  }
  
  if (is.data.frame(data)) {
    
    if (is.null(variable)) {
      
      numeric_vars <- names(data)[
        vapply(data, is.numeric, logical(1))
      ]
      
      if (length(numeric_vars) != 1) {
        stop("Please specify one numerical variable.")
      }
      
      variable <- numeric_vars[1]
    }
    
    if (!variable %in% names(data)) {
      stop("Selected variable does not exist.")
    }
    
    if (!is.numeric(data[[variable]]) ||
        is.complex(data[[variable]])) {
      stop("Selected variable must be real numerical data.")
    }
    
  } else if (is.atomic(data) && is.null(dim(data))) {
    
    if (!is.numeric(data) || is.complex(data)) {
      stop("Input vector must contain real numerical values.")
    }
    
  } else {
    
    stop("Input must be a numerical vector or data frame.")
  }
  
  # ----------------------------------------------------------
  # 3. Execute selected method
  # ----------------------------------------------------------
  
  result <- switch(
    method,
    
    "IQR" = odat_detect_iqr(
      data = data,
      variable = variable,
      ...
    ),
    
    "Z-score" = odat_detect_zscore(
      data = data,
      variable = variable,
      ...
    ),
    
    "MAD" = odat_detect_mad(
      data = data,
      variable = variable,
      ...
    ),
    
    "Tukey" = odat_detect_tukey(
      data = data,
      variable = variable,
      ...
    ),
    
    "Grubbs" = odat_detect_grubbs(
      data = data,
      variable = variable,
      ...
    )
  )
  
  # ----------------------------------------------------------
  # 4. Add unified metadata
  # ----------------------------------------------------------
  
  result$engine <- "ODAT-R Unified Detection Engine"
  result$selected_method <- method
  
  # ----------------------------------------------------------
  # 5. Return standardized detection object
  # ----------------------------------------------------------
  
  class(result) <- c(
    "odat_unified_detection",
    "odat_detection"
  )
  
  return(result)
}


# ============================================================
# ODAT-R: Print method for unified detection results
# ============================================================

#' Print ODAT-R Unified Detection Results
#'
#' Displays a formatted summary of an ODAT-R unified
#' outlier-detection result.
#'
#' @param x An object of class `odat_unified_detection`.
#' @param ... Additional arguments passed to the print method.
#'
#' @return Invisibly returns the original detection result object.
#' 
#' @examples
#' data <- c(10, 12, 11, 13, 12, 14, 11, 100)
#' result <- odat_detect(data, method = "IQR")
#' print(result)
#' 
#' @export
print.odat_unified_detection <- function(x, ...) {
  
  cat("\n========================================\n")
  cat("       ODAT-R DETECTION RESULTS\n")
  cat("========================================\n")
  
  cat("Engine :", x$engine, "\n")
  cat("Method :", x$selected_method, "\n")
  
  cat("\nSummary:\n")
  print(x$summary)
  
  cat("\nDetected Outliers:\n")
  print(x$outliers)
  
  cat("\n========================================\n")
  
  invisible(x)
}
