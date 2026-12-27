test_that("Epanechnikov bands use zero-endpoint centering and two-sided quantiles", {
  critical <- VCMoE:::.vcmoe_dev_epanechnikov_critical
  kernel <- function(x) 0.75 * (1 - x^2)
  energy <- stats::integrate(function(x) kernel(x)^2, -1, 1)$value
  roughness <- stats::integrate(function(x) (-1.5 * x)^2, -1, 1)$value
  constant <- sqrt(roughness / energy) / (2 * pi)

  band <- critical(0.21, level = 0.95)
  expect_equal(band$kernel_constant, constant, tolerance = 1e-12)
  expect_equal(band$dvn, 0.985761710537678, tolerance = 1e-12)
  expect_equal(band$critical, 3.059290517157113, tolerance = 1e-12)

  scaled <- critical(2.2, level = 0.90, domain_length = 10)
  expect_equal(scaled$h_eff, 0.22)
  expect_equal(scaled$critical, 2.638816823508293, tolerance = 1e-12)
  expect_equal(critical(0.55, level = 0.95)$critical, 3.181878397038657,
               tolerance = 1e-12)

  custom <- critical(0.21, level = 0.95, kernel_constant = 1)
  expect_identical(custom$kernel_constant_source, "user_supplied")
  expect_equal(custom$dvn, custom$s)
  expect_equal(exp(-2 * exp(-custom$s * (custom$critical - custom$dvn))), 0.95)
})

analytic_band_fit <- function(bandwidth) {
  data <- read.csv(testthat::test_path("fixtures", "v010", "gaussian-training.csv"))
  vcmoe_fit(
    y ~ z1 | x1, data = data, u = "u", bandwidth = bandwidth,
    u_grid = c(0.25, 0.50, 0.75),
    control = list(maxit = 200L, n_starts = 3L, seed = 62001L, warn_ambiguous = FALSE)
  )
}

test_that("analytic bands apply the path cutoff only to simultaneous limits", {
  fit <- analytic_band_fit(0.45)
  band <- vcmoe_confband(fit, type = "simultaneous", level = 0.95, strict = FALSE)
  rows <- subset(band$intervals, block == "intercept")
  expect_gt(nrow(rows), 0L)
  expect_true(all(is.finite(rows$se) & rows$se > 0))
  cutoff <- 3.070769735624221
  expect_equal(rows$lower, rows$estimate - cutoff * rows$se)
  expect_equal(rows$upper, rows$estimate + cutoff * rows$se)
  expect_equal(rows$pointwise_lower, rows$estimate - stats::qnorm(0.975) * rows$se)
  expect_equal(rows$pointwise_upper, rows$estimate + stats::qnorm(0.975) * rows$se)
  expect_equal(band$diagnostics$simultaneous_critical, rep(cutoff, length(fit$u_grid)))
})

test_that("a nonpositive analytic cutoff blocks only simultaneous limits", {
  fit <- analytic_band_fit(0.9)
  expect_warning(
    band <- vcmoe_confband(fit, type = "simultaneous", level = 0.5, strict = FALSE),
    "critical value is nonpositive"
  )
  expect_silent(
    point <- vcmoe_confband(fit, type = "pointwise", level = 0.5, strict = FALSE)
  )
  b <- band$intervals
  p <- point$intervals
  valid <- vcmoe_confband(fit, type = "simultaneous", level = 0.95, strict = FALSE)
  expect_identical(names(b), names(valid$intervals))
  expect_identical(names(p), names(valid$intervals))
  expect_true(any(is.finite(valid$intervals$lower)))
  ok <- p$status != "blocked"
  expect_true(any(ok))
  expect_true(all(b$status == "blocked"))
  expect_true(all(b$block_reason[ok] == "invalid_analytic_critical"))
  expect_true(all(is.na(b$simultaneous_critical)))
  expect_true(all(is.na(b$lower) & is.na(b$upper)))
  expect_true(all(is.na(p$simultaneous_lower) & is.na(p$simultaneous_upper)))
  expect_true(all(is.finite(p$lower[ok]) & p$lower[ok] < p$upper[ok]))
  expect_equal(p$lower, p$estimate - stats::qnorm(0.75) * p$se)
  expect_equal(p$upper, p$estimate + stats::qnorm(0.75) * p$se)
  expect_identical(b$pointwise_lower, p$lower)
  expect_identical(b$pointwise_upper, p$upper)
})
