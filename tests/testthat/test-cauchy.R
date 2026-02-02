test_that("cauchy combines p-values as expected", {
  pvals <- c(0.01, 0.05, 0.2)
  res <- cauchy(pvals)
  expect_type(res, "double")
  # regression check: previously observed value
  expect_equal(res, 0.02412263, tolerance = 1e-7)
})

test_that("cauchy errors on NA p-values", {
  pvals <- c(0.01, NA, 0.2)
  expect_error(cauchy(pvals), "Input p-values contain NA")
})

test_that("cauchy errors on p-values outside [0,1]", {
  expect_error(cauchy(c(-0.1, 0.2)), "must be between 0 and 1")
  expect_error(cauchy(c(0.5, 1.5)), "must be between 0 and 1")
})
