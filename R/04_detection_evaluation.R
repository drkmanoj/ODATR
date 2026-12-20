
# ============================================================
# ODAT-R: Detection Comparison and Evaluation
# Revised comparison function
# ============================================================

#' Compare Multiple Univariate Outlier Detection Methods
#'
#' Applies multiple univariate outlier detection methods to a
#' selected numerical variable and summarizes their results.
#'
#' @param data A data frame containing the numerical variable
#'   to be analysed.
#' @param variable A character string specifying the numerical
#'   variable for outlier detection.
#' @param methods A character vector specifying the detection
#'   methods to compare. Available methods are \code{"IQR"},
#'   \code{"Z-score"}, \code{"MAD"}, \code{"Tukey"}, and
#'   \code{"Grubbs"}. Defaults to all five methods.
#'
#' @return An object of class \code{odat_method_comparison},
#'   containing:
#'   \itemize{
#'     \item \code{variable}: Name of the selected variable.
#'     \item \code{comparison}: A data frame summarizing the
#'       valid observations, detected outliers, execution
#'       status, and error messages for each method.
#'     \item \code{individual_results}: A named list containing
#'       the individual detection results or error information
#'       for each method.
#'   }
#'
#' @details
#' Each selected method is executed independently using
#' \code{odat_detect()}. Errors encountered by an individual
#' method are captured without preventing the remaining methods
#' from executing.
#'
#' Duplicate method names are removed before execution.
#'
#' @examples
#' data <- data.frame(
#'   Value = c(10, 12, 11, 13, 14, 15, 16, 100)
#' )
#'
#' result <- odat_compare_methods(
#'   data,
#'   variable = "Value"
#' )
#'
#' result$comparison
#'
#' @export

odat_compare_methods <- function(data,
                                 variable,
                                 methods = c(
                                   "IQR",
                                   "Z-score",
                                   "MAD",
                                   "Tukey",
                                   "Grubbs"
                                 )) {
  
  # 1. Validate input
  
  if (!is.data.frame(data)) {
    stop("Data must be a data frame.")
  }
  
  if (!variable %in% names(data)) {
    stop("Selected variable does not exist.")
  }
  
  if (!is.numeric(data[[variable]]) ||
      is.complex(data[[variable]])) {
    stop("Selected variable must be real numerical data.")
  }
  
  available_methods <- c(
    "IQR",
    "Z-score",
    "MAD",
    "Tukey",
    "Grubbs"
  )
  
  methods <- unique(methods)
  
  if (length(methods) == 0 ||
      anyNA(methods) ||
      any(!methods %in% available_methods)) {
    stop("Please select valid detection methods.")
  }
  
  # 2. Execute selected detection methods
  
  results <- lapply(methods, function(m) {
    
    tryCatch({
      
      odat_detect(
        data = data,
        variable = variable,
        method = m
      )
      
    }, error = function(e) {
      
      list(
        error = conditionMessage(e),
        selected_method = m
      )
    })
  })
  
  names(results) <- methods
  
  # 3. Create standardized comparison table
  
  comparison_list <- lapply(methods, function(m) {
    
    result <- results[[m]]
    
    # Handle failed methods
    
    if (!is.null(result$error)) {
      
      return(data.frame(
        Method = m,
        Valid_Observations = NA_integer_,
        Outliers_Detected = NA_integer_,
        Execution_Status = "Failed",
        Error = result$error
      ))
    }
    
    # Obtain valid observation count
    
    if ("Valid_Observations" %in%
        names(result$summary)) {
      
      valid_count <- result$summary$Valid_Observations[1]
      
    } else {
      
      valid_count <- sum(
        is.finite(data[[variable]])
      )
    }
    
    # Obtain outlier count consistently
    # This also works for Tukey's summary format.
    
    if (!is.null(result$outliers)) {
      
      outlier_count <- nrow(result$outliers)
      
    } else if (!is.null(result$results$Outlier)) {
      
      outlier_count <- sum(
        result$results$Outlier,
        na.rm = TRUE
      )
      
    } else {
      
      outlier_count <- NA_integer_
    }
    
    data.frame(
      Method = m,
      Valid_Observations = valid_count,
      Outliers_Detected = outlier_count,
      Execution_Status = "Successful",
      Error = NA_character_
    )
  })
  
  comparison <- do.call(rbind, comparison_list)
  
  rownames(comparison) <- NULL
  
  # 4. Return comparison object
  
  output <- list(
    variable = variable,
    comparison = comparison,
    individual_results = results
  )
  
  class(output) <- "odat_method_comparison"
  
  return(output)
}
