test_that("ODATR classifies univariate data", {
  
  data_uni <- data.frame(
    Measurement = c(23, 24, 25, 22, 24, 23, 26, 25, 24, 89)
  )
  
  expect_s3_class(odat_classify(data_uni), "odat_classification")
  expect_type(odat_profile(data_uni), "list")
  
})


test_that("ODATR classifies multivariate data", {
  
  data_multi <- data.frame(
    X1 = c(23, 24, 25, 22, 24, 89),
    X2 = c(45, 46, 43, 44, 47, 95),
    X3 = c(12, 13, 11, 14, 12, 56)
  )
  
  expect_s3_class(odat_classify(data_multi), "odat_classification")
  expect_type(odat_profile(data_multi), "list")
  
})


test_that("ODATR supports selected numeric variables", {
  
  data_mixed <- data.frame(
    ID = 1:6,
    Age = c(23, 24, 25, 22, 24, 89),
    Income = c(20000, 22000, 21000, 19000, 23000, 95000),
    Gender = c("M", "F", "M", "F", "M", "F")
  )
  
  expect_s3_class(
    odat_classify(data_mixed, variables = c("Age", "Income")),
    "odat_classification"
  )
  
  expect_type(
    odat_profile(data_mixed, variables = c("Age", "Income")),
    "list"
  )
  
})