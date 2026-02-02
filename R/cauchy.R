#' Cauchy Combination Test
#'
#' Performs a Cauchy combination test on a vector of p-values.
#'
#' @useDynLib cauchyR, .registration = TRUE
#' @importFrom Rcpp evalCpp
#'
#' @param pval A numeric vector of p-values between 0 and 1
#'
#' @return A numeric value representing the combined p-value from the Cauchy test
#'
#' @examples
#' \dontrun{
#' pvals <- c(0.01, 0.05, 0.1)
#' cauchy(pvals)
#' }
#'
#' @export
cauchy <- function(pval) {
    # check for NAs
    if(any(is.na(pval))){
        stop("Input p-values contain NA values. Please remove or impute missing values before proceeding.")
    }
    # check that all p-values are between 0 and 1
    if(any(pval < 0) || any(pval > 1)){
        stop("All input p-values must be between 0 and 1.")
    }
    # replace 1 with 1-1/n
    n <- length(pval)
    pval[pval == 1] <- 1 - 1/n
    # replace 0 with 1e-15
    pval[pval == 0] <- 1e-15
    # call the C++ function (registered in the package namespace)
    .Call(`_cauchyR_cauchy`, pval, PACKAGE = "cauchyR")
}
