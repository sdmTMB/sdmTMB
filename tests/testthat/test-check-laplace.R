test_that("check_laplace() simulates new data and random effects", {
  skip_on_cran()
  mesh <- make_mesh(pcod_2011, c("X", "Y"), cutoff = 20)
  fit <- sdmTMB(density ~ 1, data = pcod_2011, mesh = mesh,
    family = tweedie(), time = "year", spatiotemporal = "iid")
  set.seed(1)
  chk <- check_laplace(fit, n = 8)
  expect_s3_class(chk, "sdmTMB_laplace_check")
  expect_s3_class(chk, "checkConsistency")
  expect_output(print(chk), "Marginal p-value")
  expect_named(attr(chk, "se"), names(fit$model$par))
  expect_length(chk, 8L)
  g <- do.call(rbind, lapply(chk, `[[`, "gradient"))
  # the marginal gradient is zero at the MLE for the original data
  expect_true(all(abs(g) > 1e-4))
  expect_false(is.null(chk[[1]]$gradientJoint))
  s <- summary(chk)
  expect_named(s$marginal$bias, names(fit$model$par))
  set.seed(1)
  expect_identical(
    check_laplace_impl(fit, n = 8, fast = FALSE)[[1]]$gradient,
    chk[[1]]$gradient, tolerance = 1e-6)
})

test_that("check_laplace() falls back when the response can't be taped", {
  skip_on_cran()
  mesh <- make_mesh(pcod_2011, c("X", "Y"), cutoff = 20)
  fit <- sdmTMB(density ~ 1, data = pcod_2011, mesh = mesh,
    family = delta_gamma(type = "poisson-link"))
  set.seed(1)
  chk <- check_laplace(fit, n = 3)
  expect_true(all(is.finite(chk[[1]]$gradient)))
})

test_that("check_laplace() rejects models it can't check", {
  skip_on_cran()
  fit <- sdmTMB(density ~ 1, data = pcod_2011, spatial = "off",
    family = tweedie())
  expect_error(check_laplace(fit), "no random effects")
  mesh <- make_mesh(pcod_2011, c("X", "Y"), cutoff = 20)
  fit <- sdmTMB(density ~ 1, data = pcod_2011, mesh = mesh,
    family = tweedie(), reml = TRUE)
  expect_error(check_laplace(fit), "reml")
})
