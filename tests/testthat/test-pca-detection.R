library(testthat)

test_that("PCA orthogonal detection rejects all-components-retained case", {
  
  set.seed(20261222)
  
  test_data <- data.frame(
    X1 = rnorm(100),
    X2 = rnorm(100),
    X3 = rnorm(100)
  )
  
  expect_error(
    ODATR::odat_detect_pca_orthogonal(
      data = test_data,
      variables = c("X1", "X2", "X3"),
      variance_threshold = 1,
      alpha = 0.05,
      scale_data = TRUE
    ),
    "requires at least one discarded component"
  )
})