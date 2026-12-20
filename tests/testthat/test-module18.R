
# ============================================================
# ODAT-R MODULE 18: AUTOMATED UNIT TESTS
# ============================================================

library(testthat)

# ------------------------------------------------------------
# TEST 1: Data splitting function
# ------------------------------------------------------------

test_that("Vertebral data splitting works correctly", {
  
  set.seed(100)
  
  test_data <- as.data.frame(
    matrix(rnorm(100), nrow = 20, ncol = 5)
  )
  
  test_labels <- c(
    rep(FALSE, 15),
    rep(TRUE, 5)
  )
  
  split_result <- odat_vertebral_split(
    data = test_data,
    labels = test_labels,
    seed = 18001
  )
  
  expect_equal(nrow(split_result$reference_data), 7)
  expect_equal(nrow(split_result$calibration_data), 2)
  expect_equal(nrow(split_result$test_data), 11)
  
  expect_equal(sum(split_result$test_labels), 5)
  
  expect_equal(
    length(intersect(
      split_result$reference_indices,
      split_result$calibration_indices
    )),
    0
  )
  
  expect_equal(
    length(intersect(
      split_result$reference_indices,
      split_result$test_indices
    )),
    0
  )
})


# ------------------------------------------------------------
# TEST 2: Performance evaluation function
# ------------------------------------------------------------

test_that("Performance metrics are calculated correctly", {
  
  mock_result <- list(
    results = data.frame(
      Outlier = c(TRUE, FALSE, TRUE, FALSE)
    )
  )
  
  true_labels <- c(
    TRUE, TRUE, FALSE, FALSE
  )
  
  evaluation <- odat_evaluate_real_data(
    result = mock_result,
    true_labels = true_labels
  )
  
  expect_equal(evaluation$TP, 1)
  expect_equal(evaluation$FP, 1)
  expect_equal(evaluation$FN, 1)
  expect_equal(evaluation$TN, 1)
  
  expect_equal(evaluation$Sensitivity, 0.5)
  expect_equal(evaluation$Specificity, 0.5)
  expect_equal(evaluation$Precision, 0.5)
  expect_equal(evaluation$Accuracy, 0.5)
  expect_equal(evaluation$F1_Score, 0.5)
})

# ============================================================
# END OF MODULE 18 UNIT TESTS
# ============================================================

# ------------------------------------------------------------
# TEST 3: Invalid label length
# ------------------------------------------------------------

test_that("Data splitting rejects incorrect label length", {
  
  test_data <- data.frame(
    X1 = rnorm(20),
    X2 = rnorm(20)
  )
  
  test_labels <- rep(FALSE, 10)
  
  expect_error(
    odat_vertebral_split(
      data = test_data,
      labels = test_labels,
      seed = 100
    ),
    "Number of labels must match"
  )
})


# ------------------------------------------------------------
# TEST 4: Missing labels
# ------------------------------------------------------------

test_that("Data splitting rejects missing labels", {
  
  test_data <- data.frame(
    X1 = rnorm(20),
    X2 = rnorm(20)
  )
  
  test_labels <- c(
    rep(FALSE, 15),
    rep(TRUE, 4),
    NA
  )
  
  expect_error(
    odat_vertebral_split(
      data = test_data,
      labels = test_labels
    ),
    "logical vector without missing values"
  )
})


# ------------------------------------------------------------
# TEST 5: Invalid non-numerical predictors
# ------------------------------------------------------------

test_that("Data splitting rejects non-numerical predictors", {
  
  test_data <- data.frame(
    X1 = rnorm(20),
    X2 = letters[1:20]
  )
  
  test_labels <- c(
    rep(FALSE, 15),
    rep(TRUE, 5)
  )
  
  expect_error(
    odat_vertebral_split(
      data = test_data,
      labels = test_labels
    ),
    "All predictor variables must be numerical"
  )
})


# ------------------------------------------------------------
# TEST 6: Reproducibility of data splitting
# ------------------------------------------------------------

test_that("Data splitting is reproducible with the same seed", {
  
  test_data <- data.frame(
    X1 = rnorm(40),
    X2 = rnorm(40),
    X3 = rnorm(40)
  )
  
  test_labels <- c(
    rep(FALSE, 30),
    rep(TRUE, 10)
  )
  
  split_1 <- odat_vertebral_split(
    data = test_data,
    labels = test_labels,
    seed = 19001
  )
  
  split_2 <- odat_vertebral_split(
    data = test_data,
    labels = test_labels,
    seed = 19001
  )
  
  expect_identical(
    split_1$reference_indices,
    split_2$reference_indices
  )
  
  expect_identical(
    split_1$calibration_indices,
    split_2$calibration_indices
  )
  
  expect_identical(
    split_1$test_indices,
    split_2$test_indices
  )
})


# ------------------------------------------------------------
# TEST 7: Reject non-logical predictions
# ------------------------------------------------------------

test_that("Performance evaluation rejects numeric predictions", {

  bad_result <- list(
    results = data.frame(
      Outlier = c(1, 0, 1, 0, 0)
    )
  )

  true_labels <- c(TRUE, FALSE, FALSE, FALSE, TRUE)

  expect_error(
    odat_evaluate_real_data(
      result = bad_result,
      true_labels = true_labels
    ),
    "Predicted Outlier values must be logical"
  )
})


# ------------------------------------------------------------
# TEST 8: Reject non-logical true labels
# ------------------------------------------------------------

test_that("Performance evaluation rejects non-logical true labels", {

  mock_result <- list(
    results = data.frame(
      Outlier = c(TRUE, FALSE, TRUE, FALSE, FALSE)
    )
  )

  expect_error(
    odat_evaluate_real_data(
      result = mock_result,
      true_labels = c(1, 0, 0, 0, 1)
    ),
    "True labels must be a logical vector"
  )
})


# ------------------------------------------------------------
# TEST 9: Reject missing Outlier column
# ------------------------------------------------------------

test_that("Performance evaluation rejects missing Outlier column", {

  bad_result <- list(
    results = data.frame(
      Score = c(1, 2, 3, 4, 5)
    )
  )

  true_labels <- c(TRUE, FALSE, FALSE, FALSE, TRUE)

  expect_error(
    odat_evaluate_real_data(
      result = bad_result,
      true_labels = true_labels
    ),
    "must contain an 'Outlier' column"
  )
})


# ------------------------------------------------------------
# TEST 10: Reject mismatched prediction and label lengths
# ------------------------------------------------------------

test_that("Performance evaluation rejects mismatched vector lengths", {

  mock_result <- list(
    results = data.frame(
      Outlier = c(TRUE, FALSE, TRUE, FALSE, FALSE)
    )
  )

  expect_error(
    odat_evaluate_real_data(
      result = mock_result,
      true_labels = c(TRUE, FALSE, TRUE)
    ),
    "different lengths"
  )
})


# ------------------------------------------------------------
# TEST 11: Reject missing prediction values
# ------------------------------------------------------------

test_that("Performance evaluation rejects missing predictions", {

  missing_result <- list(
    results = data.frame(
      Outlier = c(TRUE, FALSE, NA, FALSE, TRUE)
    )
  )

  true_labels <- c(TRUE, FALSE, FALSE, FALSE, TRUE)

  expect_error(
    odat_evaluate_real_data(
      result = missing_result,
      true_labels = true_labels
    ),
    "Missing values found"
  )
})


# ------------------------------------------------------------
# TEST 12: Reject missing true labels
# ------------------------------------------------------------

test_that("Performance evaluation rejects missing true labels", {

  mock_result <- list(
    results = data.frame(
      Outlier = c(TRUE, FALSE, TRUE, FALSE, TRUE)
    )
  )

  expect_error(
    odat_evaluate_real_data(
      result = mock_result,
      true_labels = c(TRUE, FALSE, NA, FALSE, TRUE)
    ),
    "Missing values found"
  )
})


# ------------------------------------------------------------
# TEST 13: Reject empty prediction and label vectors
# ------------------------------------------------------------

test_that("Performance evaluation rejects empty inputs", {

  empty_result <- list(
    results = data.frame(
      Outlier = logical(0)
    )
  )

  expect_error(
    odat_evaluate_real_data(
      result = empty_result,
      true_labels = logical(0)
    ),
    "cannot be empty"
  )
})
