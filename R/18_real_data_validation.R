# ============================================================
# ODAT-R: OUTLIER DETECTION AND ACCOMMODATION TOOLKIT
# MODULE 18: REAL-DATA VALIDATION
# ============================================================

# Objective:
# To evaluate the performance of ODAT-R multivariate
# outlier detection methods using real-world benchmark data.

# Dataset:
# Vertebral Column Dataset (ODDS Repository)

# Dataset characteristics:
# Total observations       : 240
# Original numerical variables: 6
# Selected numerical variables: 5
# Benchmark inliers        : 210
# Benchmark outliers       : 30

# Detection methods:
# 1. Classical Mahalanobis Distance
# 2. Robust Mahalanobis Distance (MCD)
# 3. PCA Score
# 4. Original PCA Orthogonal Distance
# 5. Calibrated PCA Orthogonal Distance

# Experimental design:
# Separate reference, calibration and test subsets
# Constructed from the same benchmark dataset.
# The subsets do not overlap.
# Benchmark labels are used to identify clean inliers
# for reference and calibration sample construction.
# Therefore, the evaluation is semi-supervised.

# Performance measures:
# Sensitivity, Specificity, Precision,
# Accuracy and F1-score

# ============================================================
# END OF MODULE HEADER
# ============================================================

# ============================================================
# 1. REAL-DATA TRAINING, CALIBRATION AND TEST SPLITTING
# ============================================================

#' Create Reference, Calibration, and Test Splits for Vertebral Data
#'
#' Divides a labelled numerical dataset into reference, calibration,
#' and test subsets for real-data outlier-detection evaluation.
#'
#' Inlier observations are randomly divided into a reference subset
#' (50%), a calibration subset (25% of the remaining inliers),
#' and the remaining test inliers. All labelled outliers are
#' included in the test subset.
#'
#' @param data A data frame or matrix containing numerical predictor
#'   variables. All columns must be numeric.
#' @param labels A logical vector identifying outliers. `TRUE`
#'   indicates an outlier and `FALSE` indicates an inlier.
#'   Its length must equal the number of rows in `data`.
#' @param seed Optional random-number seed for reproducibility.
#'   Defaults to `NULL`.
#'
#' @return A list containing:
#'   \item{reference_data}{The reference subset of inlier observations.}
#'   \item{calibration_data}{The calibration subset of inlier observations.}
#'   \item{test_data}{The test subset containing remaining inliers
#'   and all outliers.}
#'   \item{test_labels}{Logical outlier labels corresponding to
#'   the test observations.}
#'   \item{reference_indices}{Original row indices selected for
#'   the reference subset.}
#'   \item{calibration_indices}{Original row indices selected for
#'   the calibration subset.}
#'   \item{test_indices}{Original row indices selected for
#'   the test subset.}
#'
#' @details
#' The function requires at least four inlier observations and
#' at least one outlier observation. The random split is performed
#' using the supplied seed when provided.
#'
#' @examples
#' \dontrun{
#' split <- odat_vertebral_split(
#'   data = vertebral_data,
#'   labels = vertebral_labels,
#'   seed = 19000
#' )
#' }
#'
#' @export

odat_vertebral_split <- function(data, labels, seed = NULL) {
  
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  if (nrow(data) != length(labels)) {
    stop("Number of labels must match number of observations.")
  }
  
  if (anyNA(labels) || !is.logical(labels)) {
    stop("Labels must be a logical vector without missing values.")
  }
  
  if (!all(vapply(data, is.numeric, logical(1)))) {
    stop("All predictor variables must be numerical.")
  }
  
  inlier_indices <- which(!labels)
  outlier_indices <- which(labels)
  
  if (length(inlier_indices) < 4 || length(outlier_indices) == 0) {
    stop("Insufficient inlier or outlier observations.")
  }
  
  # Reference sample: 50% of inliers
  reference_indices <- sample(
    inlier_indices,
    floor(length(inlier_indices) * 0.50)
  )
  
  remaining_inliers <- setdiff(
    inlier_indices,
    reference_indices
  )
  
  # Calibration sample: 25% of remaining inliers
  calibration_indices <- sample(
    remaining_inliers,
    floor(length(remaining_inliers) * 0.25)
  )
  
  # Remaining inliers + all labelled outliers
  test_inlier_indices <- setdiff(
    remaining_inliers,
    calibration_indices
  )
  
  test_indices <- c(
    test_inlier_indices,
    outlier_indices
  )
  
  list(
    reference_data = data[reference_indices, , drop = FALSE],
    calibration_data = data[calibration_indices, , drop = FALSE],
    test_data = data[test_indices, , drop = FALSE],
    test_labels = labels[test_indices],
    reference_indices = reference_indices,
    calibration_indices = calibration_indices,
    test_indices = test_indices
  )
}

# ============================================================
# END OF SECTION 1
# ============================================================

# ============================================================
# 2. MULTIVARIATE OUTLIER DETECTION PERFORMANCE EVALUATION
# ============================================================

#' Evaluate Outlier Detection Against True Labels
#'
#' Evaluates an outlier-detection result by comparing predicted
#' outlier classifications with known true labels.
#'
#' The function extracts the logical `Outlier` column from the
#' detector's results data frame and calculates confusion-matrix
#' counts and classification performance measures.
#'
#' @param result A list returned by an ODAT-R detection function.
#'   It must contain a data frame named `results` with a logical
#'   column named `Outlier`.
#' @param true_labels A non-empty logical vector containing the
#'   actual outlier labels. `TRUE` indicates an outlier and
#'   `FALSE` indicates an inlier.
#'
#' @return A data frame containing:
#'   \item{TP}{True positives.}
#'   \item{FP}{False positives.}
#'   \item{FN}{False negatives.}
#'   \item{TN}{True negatives.}
#'   \item{Sensitivity}{Proportion of actual outliers correctly detected.}
#'   \item{Specificity}{Proportion of actual inliers correctly classified.}
#'   \item{Precision}{Proportion of predicted outliers that are actual outliers.}
#'   \item{Accuracy}{Proportion of all observations correctly classified.}
#'   \item{F1_Score}{Harmonic mean of precision and sensitivity.}
#'
#' @details
#' Both predicted and true labels must be logical vectors of equal
#' non-zero length without missing values.
#'
#' Sensitivity and specificity are returned as `NA` when their
#' respective denominators are zero. Precision and F1 score are
#' returned as zero when their denominators are zero.
#'
#' @examples
#' \dontrun{
#' evaluation <- odat_evaluate_real_data(
#'   result = detection_result,
#'   true_labels = actual_labels
#' )
#' evaluation
#' }
#'
#' @export

odat_evaluate_real_data <- function(result, true_labels) {
  
  # 1. Validate detector output structure
  if (!is.list(result)) {
    stop("result must be a list returned by an ODAT-R detection function.")
  }
  
  if (is.null(result$results) ||
      !is.data.frame(result$results)) {
    stop("result must contain a data frame named 'results'.")
  }
  
  if (!"Outlier" %in% names(result$results)) {
    stop("The detector output must contain an 'Outlier' column.")
  }
  
  predicted <- result$results$Outlier
  
  # 2. Validate prediction and label types
  if (!is.logical(predicted)) {
    stop("Predicted Outlier values must be logical (TRUE/FALSE).")
  }
  
  if (!is.logical(true_labels)) {
    stop("True labels must be a logical vector (TRUE/FALSE).")
  }
  
  # 3. Validate vector lengths
  if (length(predicted) != length(true_labels)) {
    stop("Predicted values and true labels have different lengths.")
  }
  
  if (length(true_labels) == 0) {
    stop("Predictions and true labels cannot be empty.")
  }
  
  # 4. Check missing values
  if (anyNA(predicted) || anyNA(true_labels)) {
    stop("Missing values found in predictions or labels.")
  }
  
  # 5. Calculate confusion matrix components
  TP <- sum(predicted & true_labels)
  FP <- sum(predicted & !true_labels)
  FN <- sum(!predicted & true_labels)
  TN <- sum(!predicted & !true_labels)
  
  # 6. Calculate performance measures
  Sensitivity <- if (TP + FN == 0) {
    NA_real_
  } else {
    TP / (TP + FN)
  }
  
  Specificity <- if (TN + FP == 0) {
    NA_real_
  } else {
    TN / (TN + FP)
  }
  
  Precision <- if (TP + FP == 0) {
    0
  } else {
    TP / (TP + FP)
  }
  
  Accuracy <- (TP + TN) / length(true_labels)
  
  F1_Score <- if (2 * TP + FP + FN == 0) {
    0
  } else {
    2 * TP / (2 * TP + FP + FN)
  }
  
  # 7. Return evaluation results
  data.frame(
    TP = TP,
    FP = FP,
    FN = FN,
    TN = TN,
    Sensitivity = Sensitivity,
    Specificity = Specificity,
    Precision = Precision,
    Accuracy = Accuracy,
    F1_Score = F1_Score
  )
}

# ============================================================
# END OF SECTION 2
# ============================================================

# ============================================================
# 3. FIVE-METHOD REAL-DATA VALIDATION ENGINE
# ============================================================

#' Compare Multivariate Outlier Detection Methods on Vertebral Data
#'
#' Performs one real-data evaluation of five multivariate
#' outlier-detection methods using a reference, calibration,
#' and test split.
#'
#' The function fits common reference models and a separate
#' calibrated PCA model, applies five detection methods to
#' the test observations, and evaluates their predictions
#' against the known test labels.
#'
#' The methods compared are:
#' \itemize{
#'   \item Classical Mahalanobis Distance
#'   \item Robust Minimum Covariance Determinant (MCD)
#'   \item PCA Score Distance
#'   \item Original PCA Orthogonal Distance
#'   \item Calibrated PCA Orthogonal Distance
#' }
#'
#' @param data A data frame containing numerical predictor
#'   variables.
#' @param labels A logical vector identifying outliers.
#'   `TRUE` indicates an outlier and `FALSE` indicates an inlier.
#' @param seed Optional random-number seed for reproducibility.
#' @param variance_threshold Proportion of variance used to
#'   determine the number of retained PCA components.
#'   Defaults to 0.8.
#' @param alpha Significance level used for detection and
#'   orthogonal-distance calibration. Defaults to 0.05.
#' @param mcd_alpha Coverage proportion used in robust MCD
#'   estimation. Defaults to 0.5.
#'
#' @return A list containing:
#'   \item{performance}{A data frame containing TP, FP, FN, TN,
#'   sensitivity, specificity, precision, accuracy, and F1 score
#'   for each of the five detection methods.}
#'   \item{split_information}{A list containing the numbers of
#'   reference, calibration, and test observations, together
#'   with the numbers of test outliers and inliers.}
#'   \item{components_retained}{Number of principal components
#'   retained by the PCA reference model.}
#'   \item{status}{Execution status, returned as `"Success"`
#'   when the comparison completes.}
#'
#' @details
#' The reference and calibration subsets contain inlier
#' observations only. All labelled outliers are included
#' in the test subset.
#'
#' The calibrated PCA orthogonal-distance method uses a
#' separate PCA reference model and calibration subset.
#' The other four methods use common reference models.
#'
#' @examples
#' \dontrun{
#' result <- odat_vertebral_comparison_once(
#'   data = vertebral_data,
#'   labels = vertebral_labels,
#'   seed = 19000
#' )
#' result$performance
#' }
#'
#' @export

odat_vertebral_comparison_once <- function(
    data,
    labels,
    seed = NULL,
    variance_threshold = 0.80,
    alpha = 0.05,
    mcd_alpha = 0.50) {
  
  # Step 1: Generate independent data partitions
  split_data <- odat_vertebral_split(
    data = data,
    labels = labels,
    seed = seed
  )
  
  # Step 2: Fit common-reference models
  reference_models <- odat_fit_common_reference_models(
    reference_data = split_data$reference_data,
    variables = colnames(split_data$reference_data),
    variance_threshold = variance_threshold,
    alpha = alpha,
    mcd_alpha = mcd_alpha,
    scale_data = TRUE
  )
  
  # Step 3: Fit PCA reference model
  pca_reference <- odat_pca_reference_model(
    data = split_data$reference_data,
    variables = colnames(split_data$reference_data),
    variance_threshold = variance_threshold,
    scale_data = TRUE
  )
  
  # Step 4: Independent PCA OD calibration
  pca_calibration <- odat_pca_calibrate_orthogonal(
    reference_model = pca_reference,
    calibration_data = split_data$calibration_data,
    alpha = alpha
  )
  
  # Step 5: Apply five detection methods
  md_result <- odat_detect_md_reference(
    data = split_data$test_data,
    reference_model = reference_models
  )
  
  mcd_result <- odat_detect_mcd_reference(
    data = split_data$test_data,
    reference_model = reference_models
  )
  
  score_result <- odat_detect_pca_score_reference(
    data = split_data$test_data,
    reference_model = reference_models
  )
  
  od_result <- odat_detect_pca_od_reference(
    data = split_data$test_data,
    reference_model = reference_models
  )
  
  calibrated_od_result <- odat_detect_pca_orthogonal_calibrated(
    data = split_data$test_data,
    reference_model = pca_reference,
    calibration_model = pca_calibration
  )
  
  # Step 6: Evaluate all five methods
  performance <- rbind(
    Classical_MD = odat_evaluate_real_data(
      md_result, split_data$test_labels
    ),
    Robust_MCD = odat_evaluate_real_data(
      mcd_result, split_data$test_labels
    ),
    PCA_Score = odat_evaluate_real_data(
      score_result, split_data$test_labels
    ),
    Original_PCA_OD = odat_evaluate_real_data(
      od_result, split_data$test_labels
    ),
    Calibrated_PCA_OD = odat_evaluate_real_data(
      calibrated_od_result, split_data$test_labels
    )
  )
  
  list(
    performance = performance,
    split_information = list(
      reference_n = nrow(split_data$reference_data),
      calibration_n = nrow(split_data$calibration_data),
      test_n = nrow(split_data$test_data),
      test_outliers = sum(split_data$test_labels),
      test_inliers = sum(!split_data$test_labels)
    ),
    components_retained = pca_reference$components_retained,
    status = "Success"
  )
}

# ============================================================
# END OF SECTION 3
# ============================================================

# ============================================================
# 4. REPEATED REAL-DATA VALIDATION ENGINE
# ============================================================

#' Run Repeated Real-Data Comparisons on the Vertebral Dataset
#'
#' Performs repeated evaluations of multivariate outlier-detection
#' methods using the vertebral dataset and summarises their
#' classification performance across successful replications.
#'
#' Each replication calls [odat_vertebral_comparison_once()]
#' with a replication-specific random-number seed. Failed
#' replications are recorded, while successful results are
#' combined for performance analysis.
#'
#' @param data A data frame containing numerical predictor
#'   variables.
#' @param labels A logical vector identifying outliers.
#'   `TRUE` indicates an outlier and `FALSE` indicates an inlier.
#' @param B Number of simulation replications. Must be a
#'   positive integer. Defaults to 100.
#' @param seed Initial random-number seed. Replication `b`
#'   uses `seed + b`. Defaults to 19000.
#'
#' @return A list containing:
#'   \item{summary}{A data frame containing the mean and standard
#'   deviation of sensitivity, specificity, precision, accuracy,
#'   and F1 score for each detection method.}
#'   \item{replications}{A combined data frame containing
#'   performance results from successful replications, including
#'   replication numbers and method names.}
#'   \item{failures}{Character vector containing error messages
#'   from failed replications.}
#'   \item{total_replications}{Total number of requested replications.}
#'   \item{successful_replications}{Number of successful replications.}
#'   \item{failed_replications}{Number of failed replications.}
#'
#' @details
#' The function stops with an error if all replications fail.
#' Summary statistics are calculated across successful
#' replications. Missing metric values are excluded when
#' calculating means and standard deviations.
#'
#' The random-number seed for replication `b` is calculated
#' as `seed + b`.
#'
#' @examples
#' \dontrun{
#' result <- odat_run_repeated_vertebral(
#'   data = vertebral_data,
#'   labels = vertebral_labels,
#'   B = 100,
#'   seed = 19000
#' )
#' result$summary
#' }
#'
#' @export

odat_run_repeated_vertebral <- function(
    data,
    labels,
    B = 100,
    seed = 19000) {
  
  if (B < 1 || B != as.integer(B)) {
    stop("B must be a positive integer.")
  }
  
  results_list <- vector("list", B)
  failures <- character(B)
  
  for (b in seq_len(B)) {
    
    current_seed <- seed + b
    
    tryCatch({
      
      result <- odat_vertebral_comparison_once(
        data = data,
        labels = labels,
        seed = current_seed
      )
      
      performance <- result$performance
      
      performance$Replication <- b
      performance$Method <- rownames(performance)
      rownames(performance) <- NULL
      
      results_list[[b]] <- performance
      
    }, error = function(e) {
      
      failures[b] <<- conditionMessage(e)
      
    })
  }
  
  successful_results <- Filter(
    Negate(is.null),
    results_list
  )
  
  if (length(successful_results) == 0) {
    stop("All replications failed. Check the error messages.")
  }
  
  replication_results <- do.call(
    rbind,
    successful_results
  )
  
  metric_names <- c(
    "Sensitivity",
    "Specificity",
    "Precision",
    "Accuracy",
    "F1_Score"
  )
  
  summary_list <- lapply(
    split(replication_results,
          replication_results$Method),
    function(x) {
      
      values <- lapply(
        metric_names,
        function(metric) {
          c(
            Mean = mean(x[[metric]], na.rm = TRUE),
            SD = sd(x[[metric]], na.rm = TRUE)
          )
        }
      )
      
      output <- as.data.frame(
        do.call(rbind, values)
      )
      
      output$Metric <- metric_names
      output
    }
  )
  
  summary_results <- do.call(
    rbind,
    lapply(names(summary_list), function(method) {
      
      output <- summary_list[[method]]
      output$Method <- method
      output
    })
  )
  
  rownames(summary_results) <- NULL
  
  list(
    summary = summary_results,
    replications = replication_results,
    failures = failures[!is.na(failures) & failures != ""],
    total_replications = B,
    successful_replications = length(successful_results),
    failed_replications = B - length(successful_results)
  )
}

# ============================================================
# END OF SECTION 4
# ============================================================

# ============================================================
# 5. CONFIDENCE INTERVALS FOR REPEATED REAL-DATA VALIDATION
# ============================================================

#' Calculate Confidence Intervals for Real-Data Performance Metrics
#'
#' Calculates confidence intervals for the mean performance
#' metrics of each outlier-detection method across repeated
#' real-data evaluation replications.
#'
#' The function calculates the mean, standard deviation,
#' standard error, and Student's t-based confidence interval
#' for sensitivity, specificity, precision, accuracy, and
#' F1 score.
#'
#' @param replication_results A data frame containing repeated
#'   performance results. It must include a `Method` column
#'   and the following metric columns: `Sensitivity`,
#'   `Specificity`, `Precision`, `Accuracy`, and `F1_Score`.
#' @param confidence_level Confidence level for the intervals,
#'   expressed as a proportion between 0 and 1.
#'   Defaults to 0.95.
#'
#' @return A data frame with one row for each method and
#'   performance metric, containing:
#'   \item{Method}{Outlier-detection method.}
#'   \item{Metric}{Performance metric name.}
#'   \item{N}{Number of finite observations used.}
#'   \item{Mean}{Mean performance value.}
#'   \item{SD}{Sample standard deviation.}
#'   \item{SE}{Standard error of the mean.}
#'   \item{Lower_95_CI}{Lower confidence interval bound.}
#'   \item{Upper_95_CI}{Upper confidence interval bound.}
#'
#' @details
#' Non-finite metric values are excluded before calculating
#' the summary statistics. Confidence intervals are calculated
#' using the Student's t-distribution with `N - 1` degrees
#' of freedom.
#'
#' The confidence interval column names use the suffix
#' `95_CI`, although the interval level is controlled by
#' `confidence_level`.
#'
#' @examples
#' \dontrun{
#' ci_results <- odat_real_data_confidence_intervals(
#'   replication_results,
#'   confidence_level = 0.95
#' )
#' ci_results
#' }
#'
#' @export
odat_real_data_confidence_intervals <- function(
    replication_results,
    confidence_level = 0.95) {
  
  metrics <- c(
    "Sensitivity",
    "Specificity",
    "Precision",
    "Accuracy",
    "F1_Score"
  )
  
  if (!is.numeric(confidence_level) ||
      length(confidence_level) != 1 ||
      is.na(confidence_level) ||
      confidence_level <= 0 ||
      confidence_level >= 1) {
    stop("confidence_level must be between 0 and 1.")
  }
  
  required_columns <- c("Method", metrics)
  
  if (!all(required_columns %in% names(replication_results))) {
    stop("Required columns are missing from replication_results.")
  }
  
  results <- list()
  counter <- 1
  
  for (method in unique(replication_results$Method)) {
    
    method_data <- replication_results[
      replication_results$Method == method,
    ]
    
    for (metric in metrics) {
      
      values <- method_data[[metric]]
      values <- values[is.finite(values)]
      
      n <- length(values)
      
      if (n < 2) {
        warning(
          paste("Insufficient finite values for",
                method, "-", metric)
        )
        next
      }
      
      mean_value <- mean(values)
      sd_value <- sd(values)
      se_value <- sd_value / sqrt(n)
      
      alpha <- 1 - confidence_level
      
      t_critical <- qt(
        1 - alpha / 2,
        df = n - 1
      )
      
      lower_ci <- mean_value - t_critical * se_value
      upper_ci <- mean_value + t_critical * se_value
      
      results[[counter]] <- data.frame(
        Method = method,
        Metric = metric,
        N = n,
        Mean = mean_value,
        SD = sd_value,
        SE = se_value,
        Lower_95_CI = lower_ci,
        Upper_95_CI = upper_ci
      )
      
      counter <- counter + 1
    }
  }
  
  if (length(results) == 0) {
    stop("No valid confidence intervals could be calculated.")
  }
  
  do.call(rbind, results)
}
