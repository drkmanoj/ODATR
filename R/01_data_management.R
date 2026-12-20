
# ============================================================
# ODAT-R
# Outlier Detection and Accommodation Toolkit for R
#
# Version   : 0.1.0
# Module    : Data Management and Classification
# Developer : ODAT-R Research Project
# ============================================================


# ------------------------------------------------------------
# 1. DATA IMPORT FUNCTION
# ------------------------------------------------------------
#' Import a Dataset into ODAT-R
#'
#' Imports a dataset from a CSV or Excel file.
#'
#' @param file_path Path to the input file.
#' @param sheet Excel sheet number or name. Defaults to 1.
#' @return A data frame containing the imported dataset.
#' @export
#' @examples
#' tmp <- tempfile(fileext = ".csv")
#' write.csv(data.frame(x = 1:5, y = 6:10),
#'           tmp, row.names = FALSE)
#' imported_data <- odat_import(tmp)
#' head(imported_data)
#' unlink(tmp)
odat_import <- function(file_path, sheet = 1) {
  
  if (!file.exists(file_path)) {
    stop("Error: File does not exist.")
  }
  
  extension <- tolower(tools::file_ext(file_path))
  
  if (extension == "csv") {
    
    data <- utils::read.csv(
      file_path,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
    
  } else if (extension %in% c("xlsx", "xls")) {
    
    if (!requireNamespace("readxl", quietly = TRUE)) {
      stop("Please install the readxl package.")
    }
    
    data <- as.data.frame(
      readxl::read_excel(file_path, sheet = sheet)
    )
    
  } else {
    
    stop("Unsupported file format. Use CSV or Excel.")
  }
  
  if (nrow(data) == 0 || ncol(data) == 0) {
    stop("The uploaded dataset is empty.")
  }
  
  if (anyDuplicated(names(data))) {
    names(data) <- make.unique(names(data))
  }
  
  message("ODAT-R: Dataset imported successfully.")
  
  return(as.data.frame(data))
}


# ------------------------------------------------------------
# 2. DATA VALIDATION FUNCTION
# ------------------------------------------------------------

#' Validate a Dataset
#'
#' Performs basic structural validation of a dataset before
#' applying ODAT-R data analysis and outlier detection methods.
#'
#' @param data A data frame to be validated.
#'
#' @return Logical value TRUE if all validation conditions
#'   are satisfied. Otherwise, an error is generated.
#'
#' @details
#' The function checks that the input is a data frame,
#' contains at least two observations and one variable,
#' and has unique variable names.
#'
#' @examples
#' data <- data.frame(
#'   X1 = c(10, 12, 15),
#'   X2 = c(20, 22, 25)
#' )
#' odat_validate(data)
#'
#' @export

odat_validate <- function(data) {
  
  if (!is.data.frame(data)) {
    stop("Input must be a data frame.")
  }
  
  if (nrow(data) < 2) {
    stop("At least two observations are required.")
  }
  
  if (ncol(data) < 1) {
    stop("Dataset must contain at least one variable.")
  }
  
  if (anyDuplicated(names(data))) {
    stop("Variable names must be unique.")
  }
  
  message("ODAT-R: Basic data validation completed.")
  
  return(TRUE)
}


# ------------------------------------------------------------
# 3. AUTOMATIC VARIABLE IDENTIFICATION
# ------------------------------------------------------------

#' Identify Numeric Variables
#'
#' Identifies the numeric variables available in a dataset.
#'
#' @param data A data frame containing the variables to be examined.
#'
#' @return A character vector containing the names of numeric variables.
#'
#' @details
#' The function uses \code{is.numeric()} to identify numeric
#' columns and returns their corresponding variable names.
#'
#' @examples
#' data <- data.frame(
#'   Age = c(25, 30, 35),
#'   Gender = c("M", "F", "M"),
#'   Score = c(80, 85, 90)
#' )
#' odat_numeric_variables(data)
#'
#' @export


odat_numeric_variables <- function(data) {
  
  numeric_vars <- names(data)[
    vapply(data, is.numeric, logical(1))
  ]
  
  return(numeric_vars)
}


# ------------------------------------------------------------
# 4. DATA CLASSIFICATION FUNCTION
# ------------------------------------------------------------

#' Classify Numerical Data
#'
#' Identifies and classifies numerical data as univariate
#' or multivariate based on the selected numerical variables.
#'
#' @param data A data frame containing the variables to be classified.
#' @param variables Optional character vector specifying the
#'   numerical variables to include. If NULL, all available
#'   numerical variables are selected.
#'
#' @return A list of class \code{odat_classification} containing:
#'   \describe{
#'     \item{data_type}{Classification as univariate or multivariate numerical data.}
#'     \item{n_observations}{Number of observations.}
#'     \item{n_selected_variables}{Number of selected numerical variables.}
#'     \item{selected_variables}{Names of selected numerical variables.}
#'     \item{excluded_variables}{Names of variables excluded from analysis.}
#'   }
#'
#' @details
#' The function validates the input dataset and checks the
#' selected variables. Duplicate selections, missing variable
#' names, and non-numerical variables are not permitted.
#'
#' A dataset with one selected numerical variable is classified
#' as univariate numerical data. A dataset with two or more
#' selected numerical variables is classified as multivariate
#' numerical data.
#'
#' @examples
#' data <- data.frame(
#'   Age = c(25, 30, 35),
#'   Score = c(70, 80, 90),
#'   Gender = c("M", "F", "M")
#' )
#'
#' odat_classify(data)
#' odat_classify(data, variables = c("Age", "Score"))
#'
#' @export

odat_classify <- function(data, variables = NULL) {
  
  odat_validate(data)
  
  available_vars <- odat_numeric_variables(data)
  
  if (is.null(variables)) {
    
    selected_vars <- available_vars
    
  } else {
    
    if (!is.character(variables) ||
        length(variables) == 0) {
      stop("Please provide valid numerical variable names.")
    }
    
    if (anyDuplicated(variables)) {
      stop("Duplicate variable selections are not allowed.")
    }
    
    if (!all(variables %in% names(data))) {
      stop("One or more selected variables do not exist.")
    }
    
    non_numeric <- variables[
      !variables %in% available_vars
    ]
    
    if (length(non_numeric) > 0) {
      stop(
        "Selected variables must be numerical: ",
        paste(non_numeric, collapse = ", ")
      )
    }
    
    selected_vars <- variables
  }
  
  if (length(selected_vars) == 0) {
    stop("No numerical variables available for analysis.")
  }
  
  data_type <- if (length(selected_vars) == 1) {
    "Univariate Numerical Data"
  } else {
    "Multivariate Numerical Data"
  }
  
  result <- list(
    data_type = data_type,
    n_observations = nrow(data),
    n_selected_variables = length(selected_vars),
    selected_variables = selected_vars,
    excluded_variables = setdiff(
      names(data), selected_vars
    )
  )
  
  class(result) <- "odat_classification"
  
  return(result)
}


# ------------------------------------------------------------
# 5. DATA PROFILE FUNCTION
# ------------------------------------------------------------

#' Generate a Numerical Data Profile
#'
#' Generates descriptive summaries for selected numerical
#' variables in a dataset.
#'
#' @param data A data frame containing the variables to be profiled.
#' @param variables Optional character vector specifying the
#'   numerical variables to profile. If NULL, all available
#'   numerical variables are selected.
#'
#' @return A list containing:
#'   \describe{
#'     \item{classification}{The data classification returned by
#'       \code{odat_classify()}.}
#'     \item{profile}{A data frame containing variable-wise
#'       descriptive statistics and data-quality indicators.}
#'   }
#'
#' @details
#' The profile includes the number of observations, missing
#' values, non-finite values, valid values, distinct values,
#' mean, standard deviation, and an indicator of whether a
#' variable is constant.
#'
#' Mean and standard deviation are calculated using finite
#' observations. The standard deviation is returned as NA
#' when fewer than two finite observations are available.
#'
#' @examples
#' data <- data.frame(
#'   X1 = c(10, 12, 15, 18),
#'   X2 = c(20, 22, 25, 28)
#' )
#'
#' odat_profile(data)
#' odat_profile(data, variables = "X1")
#'
#' @export

odat_profile <- function(data, variables = NULL) {
  
  classification <- odat_classify(data, variables)
  
  selected_vars <- classification$selected_variables
  
  profile <- do.call(
    rbind,
    lapply(selected_vars, function(v) {
      
      x <- data[[v]]
      
      finite_x <- x[is.finite(x)]
      
      data.frame(
        Variable = v,
        Observations = length(x),
        Missing = sum(is.na(x)),
        Non_Finite = sum(!is.na(x) & !is.finite(x)),
        Valid_Values = length(finite_x),
        Distinct_Values = length(unique(finite_x)),
        Mean = if (length(finite_x) > 0) {
          mean(finite_x)
        } else {
          NA_real_
        },
        SD = if (length(finite_x) > 1) {
          stats::sd(finite_x)
        } else {
          NA_real_
        },
        Constant = length(unique(finite_x)) <= 1,
        row.names = NULL
      )
    })
  )
  
  return(list(
    classification = classification,
    profile = profile
  ))
}


# ============================================================
# END OF MODULE 01
# ============================================================


# ============================================================
# ODAT-R
# MODULE 01 - ADVANCED DATA VALIDATION
# Function: odat_validate_advanced()
# ============================================================

#' Perform Advanced Dataset Validation
#'
#' Performs comprehensive dataset and variable-level validation,
#' including missing-value analysis, numerical variable
#' classification, duplicate observation detection, and
#' identification of possible identifier variables.
#'
#' @param data A data frame to be examined.
#' @param id_unique_threshold Numeric threshold between 0 and 1
#'   used to identify possible sequential identifier variables.
#'   Defaults to 0.9.
#' @param min_valid Minimum number of valid observations required
#'   for a variable to be considered sufficient for analysis.
#'   Must be at least 2. Defaults to 2.
#'
#' @return A list of class \code{odat_validation} containing:
#'   \describe{
#'     \item{dataset_report}{Dataset-level summary, including
#'       observation counts, variable counts, and duplicate rows.}
#'     \item{variable_report}{Variable-level report containing
#'       data class, variable type, missing values, NaN values,
#'       infinite values, valid values, distinct values,
#'       constant-variable indicators, possible ID indicators,
#'       and insufficient-data indicators.}
#'     \item{suspected_id_variables}{Names of variables identified
#'       as possible identifiers.}
#'   }
#'
#' @details
#' Numerical variables are classified as integer-valued or
#' continuous-valued based on their finite observations.
#'
#' Possible identifier variables are detected using variable-name
#' patterns or, for numerical variables, a high proportion of
#' distinct values combined with sequential integer values.
#'
#' Missing values, NaN values, and infinite values are reported
#' separately. Duplicate observations are identified at the
#' dataset level.
#'
#' @examples
#' data <- data.frame(
#'   ID = 1:5,
#'   Age = c(25, 30, 35, 40, 45),
#'   Score = c(70, 80, 90, 85, 95)
#' )
#'
#' result <- odat_validate_advanced(data)
#' result$dataset_report
#' result$variable_report
#' @export
odat_validate_advanced <- function(
    data,
    id_unique_threshold = 0.90,
    min_valid = 2) {
  
  # 1. Basic input validation
  
  if (!is.data.frame(data)) {
    stop("Input must be a data frame.")
  }
  
  if (nrow(data) < 2 || ncol(data) < 1) {
    stop("Dataset must contain at least 2 rows and 1 column.")
  }
  
  if (id_unique_threshold <= 0 ||
      id_unique_threshold > 1) {
    stop("ID threshold must be between 0 and 1.")
  }
  
  if (min_valid < 2) {
    stop("Minimum valid observations must be at least 2.")
  }
  
  # 2. Identify variables
  
  variable_report <- lapply(
    names(data),
    function(v) {
      
      x <- data[[v]]
      
      is_numeric <- is.numeric(x)
      
      # Initialize output
      
      missing_na <- sum(is.na(x) & !is.nan(x))
      nan_count <- 0
      infinite_count <- 0
      valid_count <- 0
      unique_count <- NA_integer_
      constant <- NA
      variable_type <- "Non-numerical"
      possible_id <- FALSE
      id_reason <- "Not applicable"
      
      if (is_numeric) {
        
        nan_count <- sum(is.nan(x))
        infinite_count <- sum(is.infinite(x))
        
        finite_x <- x[is.finite(x)]
        
        valid_count <- length(finite_x)
        
        unique_count <- length(unique(finite_x))
        
        # Identify variable type
        
        if (valid_count > 0) {
          
          integer_valued <- all(
            finite_x == trunc(finite_x)
          )
          
          if (integer_valued) {
            variable_type <- "Integer-valued"
          } else {
            variable_type <- "Continuous-valued"
          }
          
          constant <- unique_count == 1
        }
        
      } else {
        
        valid_x <- x[!is.na(x)]
        
        valid_count <- length(valid_x)
        
        unique_count <- length(unique(valid_x))
        
        if (valid_count > 0) {
          constant <- unique_count == 1
        }
      }
      
      # 3. Identify possible ID variables
      
      name_pattern <- grepl(
        "(^id$|_id$|^id_|identifier|serial|record|case.?no)",
        v,
        ignore.case = TRUE
      )
      
      if (is_numeric && valid_count > 0) {
        
        unique_ratio <- unique_count / valid_count
        
        sequential_id <- (
          variable_type == "Integer-valued" &&
            unique_count == valid_count &&
            length(finite_x) > 1 &&
            all(diff(finite_x) == 1)
        )
        
        if (name_pattern) {
          
          possible_id <- TRUE
          id_reason <- "Identifier-like variable name"
          
        } else if (
          unique_ratio >= id_unique_threshold &&
          sequential_id
        ) {
          
          possible_id <- TRUE
          id_reason <- "Sequential integer values"
          
        }
      }
      
      if (!is_numeric && name_pattern) {
        possible_id <- TRUE
        id_reason <- "Identifier-like variable name"
      }
      
      # 4. Generate variable report
      
      data.frame(
        Variable = v,
        Data_Class = paste(class(x), collapse = "/"),
        Variable_Type = variable_type,
        Observations = length(x),
        Missing = missing_na + nan_count,
        `NaN` = nan_count,
        Infinite = infinite_count,
        Valid_Values = valid_count,
        Distinct_Values = unique_count,
        Constant = constant,
        Possible_ID = possible_id,
        ID_Reason = id_reason,
        Insufficient_Data = valid_count < min_valid,
        stringsAsFactors = FALSE
      )
    }
  )
  
  variable_report <- do.call(
    rbind,
    variable_report
  )
  
  rownames(variable_report) <- NULL
  
  # 5. Dataset-level report
  
  duplicate_rows <- sum(duplicated(data))
  
  dataset_report <- list(
    Total_Observations = nrow(data),
    Total_Variables = ncol(data),
    Numerical_Variables = sum(
      vapply(data, is.numeric, logical(1))
    ),
    Non_Numerical_Variables = sum(
      !vapply(data, is.numeric, logical(1))
    ),
    Duplicate_Observations = duplicate_rows,
    Possible_ID_Variables = sum(
      variable_report$Possible_ID
    )
  )
  
  # 6. Return results
  
  result <- list(
    dataset_report = dataset_report,
    variable_report = variable_report,
    suspected_id_variables =
      variable_report$Variable[
        variable_report$Possible_ID
      ]
  )
  
  class(result) <- "odat_validation"
  
  message(
    "ODAT-R: Advanced data validation completed."
  )
  
  return(result)
}

# ============================================================
# END OF ADVANCED VALIDATION MODULE
# ============================================================