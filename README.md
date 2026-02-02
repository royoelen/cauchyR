cauchyR
======

Minimal R package providing a Cauchy combination test implemented in C++ via Rcpp + Armadillo.

Based on SAIGE-QTL implementation

Installation (devtools)
-----

```r
devtools:install_github('')
```

Usage
-----

```r
library(cauchyR)
# p-values vector
pvals <- c(0.01, 0.05, 0.2)
# compute combined p-value
cauchy(pvals)
```



Manual build
-----------

Prerequisites
- R (>= 4.x)
- Rtools / Xcode command line tools for building packages on your platform

R packages
- Rcpp
- RcppArmadillo
- devtools (for `devtools::document()` / build helpers)

System libraries
- Boost (used for precise Cauchy tail calculation)


Generate documentation and compile

```r
# from package root in R
devtools::document()
# optionally build and install locally
devtools::install()

```

License
-------
See the `LICENSE` file in the project root (GPL v3.0).
