# ODATR: Outlier Detection and Analysis Toolkit for R

<p align="center">
  <img src="man/figures/ODATR_logo.png" width="450" alt="ODATR Package Logo">
</p>

<p align="center">
  <a href="https://github.com/drkmanoj/ODATR/actions/workflows/R-CMD-check.yaml">
    <img src="https://github.com/drkmanoj/ODATR/actions/workflows/R-CMD-check.yaml/badge.svg" alt="R-CMD-check">
  </a>
</p>

**Version:** 0.1.0

## Overview

ODATR (Outlier Detection and Analysis Toolkit for R) is an R package developed to support the identification, analysis, comparison, and evaluation of outliers in univariate and multivariate datasets.

The package provides a collection of statistical and computational methods for outlier detection, including conventional statistical approaches, robust methods, Mahalanobis distance, and Principal Component Analysis (PCA)-based techniques.

ODATR also provides tools for data profiling, method comparison, simulation studies, and performance evaluation.

## Key Features

- Univariate outlier detection.
- Multivariate outlier detection.
- Robust Mahalanobis distance methods.
- PCA Score Distance detection.
- PCA Orthogonal Distance detection.
- Combined PCA-based outlier detection.
- Reference-based detection approaches.
- Simulation and method comparison.
- Detection performance evaluation.
- Data validation and profiling.

## Package Status

ODATR version 0.1.0 has successfully passed `R CMD check` with **Status: OK**.

## Installation

### Install from the local source package

Download or obtain the ODATR source package and install it using:

``` r
install.packages(
  "ODATR_0.1.0.tar.gz",
  repos = NULL,
  type = "source"
)
```
### Install ODATR from GitHub

``` r
install.packages("remotes")
remotes::install_github("drkmanoj/ODATR")
```
### Load the package

``` r
library(ODATR)
```

### Verify the installed version

``` r
packageVersion("ODATR")
```

## Basic Usage

The following example demonstrates univariate outlier detection using the Interquartile Range (IQR) method.

``` r
library(ODATR)

set.seed(123)

data <- data.frame(
  X = c(rnorm(99), 8)
)

result <- odat_detect_iqr(
  data = data,
  variables = "X"
)

print(result)
```

## Available Detection Methods

### 1. Univariate Outlier Detection

ODATR provides the following methods:

- Interquartile Range (IQR): `odat_detect_iqr()`
- Z-score: `odat_detect_zscore()`
- Tukey's Fences: `odat_detect_tukey()`
- Grubbs' Test: `odat_detect_grubbs()`
- Median Absolute Deviation (MAD): `odat_detect_mad()`

### 2. Multivariate Outlier Detection

Available methods include:

- Mahalanobis Distance: `odat_detect_mahalanobis()`
- Robust Mahalanobis Distance: `odat_detect_robust_mahalanobis()`
- Reference-based Mahalanobis methods: `odat_detect_md_reference()` and `odat_detect_mcd_reference()`

### 3. PCA-Based Outlier Detection

ODATR implements three complementary PCA-based approaches:

- **PCA Score Distance:** Identifies observations unusual within the retained principal component space.
- **PCA Orthogonal Distance:** Identifies observations deviating from the retained principal component subspace.
- **Combined PCA Detection:** Combines Score and Orthogonal flags to classify observations.

Functions:

``` r
odat_detect_pca_score()
odat_detect_pca_orthogonal()
odat_detect_pca_combined()
```

### 4. Data Profiling and Validation

- `odat_classify()`
- `odat_profile()`
- `odat_validate()`
- `odat_validate_advanced()`

### 5. Simulation and Performance Evaluation

ODATR also provides simulation, method-comparison, and performance-evaluation functions for studying outlier detection under different data conditions.

## PCA-Based Outlier Detection: Example

The following example demonstrates PCA Score Distance, PCA Orthogonal Distance, and Combined PCA Detection.

### Generate sample data

```r
library(ODATR)

set.seed(123)

pca_data <- data.frame(
  X1 = rnorm(100),
  X2 = rnorm(100),
  X3 = rnorm(100)
)

# Introduce an unusual observation
pca_data[100, ] <- c(8, 9, 10)
```

### 1. PCA Score Distance

```r
score_result <- odat_detect_pca_score(
  data = pca_data,
  variables = c("X1", "X2", "X3"),
  variance_threshold = 0.75,
  alpha = 0.05,
  scale_data = TRUE
)

print(score_result$summary)
```

### 2. PCA Orthogonal Distance

```r
orthogonal_result <- odat_detect_pca_orthogonal(
  data = pca_data,
  variables = c("X1", "X2", "X3"),
  variance_threshold = 0.75,
  alpha = 0.05,
  scale_data = TRUE
)

print(orthogonal_result$summary)
```

### 3. Combined PCA Detection

```r
combined_result <- odat_detect_pca_combined(
  data = pca_data,
  variables = c("X1", "X2", "X3"),
  variance_threshold = 0.75,
  alpha = 0.05,
  scale_data = TRUE
)

print(combined_result$summary)

# Classification counts
table(combined_result$results$Classification)
```

The combined approach integrates Score and Orthogonal detection flags to classify observations as Normal, Score Distance Only, Orthogonal Distance Only, or Both.

**Note:** PCA detection results depend on the data structure, retained components, and selected parameters. The example is illustrative and does not imply that every unusual observation will be detected by both PCA methods.

## Author and Maintainer

**K. Manoj**

Author and Maintainer of ODATR

Email: manojstatms@gmail.com

## Citation

If you use ODATR in academic research, please cite the software as follows:

Manoj, K. (2026). *ODATR: Outlier Detection and Analysis Toolkit for R* (Version 0.1.0) [R package].

A permanent software DOI or repository URL can be added after public release.

## License

ODATR is distributed under the MIT License.

## Acknowledgements

The package is developed to support statistical research, methodological investigation, and practical applications of outlier detection in univariate and multivariate data.