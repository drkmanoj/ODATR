# ODATR 0.1.1

## Maintenance Release

### Improvements

- Moved `MASS` to Imports to ensure reliable execution of PCA simulation functions.
- Improved error diagnostics in repeated PCA orthogonal distance simulations.
- Added executable examples for data import and unified outlier detection.
- Improved package documentation and dependency management.
- Strengthened package validation across Windows, Linux and macOS ARM64 environments.

### Validation

- Expanded automated testing and package checks.
- Validated optional dependency handling using the `nosuggests` environment.
- Passed additional memory and undefined-behaviour checks using ASAN, UBSAN and Valgrind.

# ODATR 0.1.0

## Initial Release

The first release of ODATR (Outlier Detection and Analysis Toolkit for R).

### Features

- Univariate outlier detection methods: IQR, Z-score, Tukey's Fences, Grubbs' test, and MAD.
- Multivariate outlier detection using Mahalanobis distance and robust methods.
- PCA-based outlier detection using score distance and orthogonal distance.
- Combined PCA-based outlier classification.
- Data profiling and validation utilities.
- Simulation and performance evaluation tools.
- Automated package testing and documentation.
