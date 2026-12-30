test_that("Basic cross validation works", {
  skip_on_ci()
  skip_on_cran()
  d <- pcod
  spde <- make_mesh(d, c("X", "Y"), cutoff = 15)

  set.seed(2)
  # library(future) # for parallel processing
  # plan(multisession) # for parallel processing
  x <- sdmTMB_cv(
    density ~ 0 + depth_scaled + depth_scaled2 + as.factor(year),
    data = d, mesh = spde, spatial = "off", spatiotemporal = "off",
    family = tweedie(link = "log"), time = "year", k_folds = 2
  )
  print(x)
  expect_equal(class(x$sum_loglik), "numeric")
  expect_equal(x$sum_loglik, sum(x$data$cv_loglik))
  expect_equal(x$sum_loglik, sum(x$fold_loglik))
  expect_true("data.frame" %in% class(x$data))
  expect_equal(class(x$models[[1]]), "sdmTMB")

  # Use fold_ids:
  x <- sdmTMB_cv(
    density ~ 1,
    data = d, mesh = spde, spatial = "off",
    family = tweedie(link = "log"),
    fold_ids = rep(seq(1, 2), nrow(d))[seq(1, nrow(d))])
  expect_equal(class(x$models[[1]]), "sdmTMB")

  # student-t: was broken at one time, must deal with `df`
  d <- subset(d, density > 0)
  d$log_density <- log(d$density)
  spde <- make_mesh(d, c("X", "Y"), cutoff = 15)
  x <- sdmTMB_cv(
    log_density ~ 0 + depth_scaled + depth_scaled2 + as.factor(year),
    data = d, mesh = spde, spatial = "off",
    family = sdmTMB::student(df = 9), time = "year", k_folds = 2
  )
  expect_equal(class(x$models[[1]]), "sdmTMB")

  # Try passing family as a variable -- this is per Issue #127
  fam <- gaussian(link = "identity")
  x <- sdmTMB_cv(
    log_density ~ 0 + depth_scaled + depth_scaled2 + as.factor(year),
    data = d, mesh = spde, spatial = "off", spatiotemporal = "off",
    family = fam, time = "year", k_folds = 2
  )
  expect_equal(class(x$models[[1]]), "sdmTMB")
})

test_that("Cross validation in parallel with globals", {
  skip_on_cran()
  skip_on_ci()
  # https://github.com/sdmTMB/sdmTMB/issues/127
  d <- pcod
  spde <- make_mesh(d, c("X", "Y"), cutoff = 15)
  set.seed(2)
  future::plan(future::multisession, workers = 2L)
  fam <- tweedie(link = "log")
  x <- sdmTMB_cv(
    density ~ 0 + depth_scaled + depth_scaled2 + as.factor(year),
    data = d, mesh = spde,
    family = fam, time = "year", k_folds = 2L, future_globals = 'fam'
  )
  expect_s3_class(x$models[[1]], "sdmTMB")
  future::plan(future::sequential)
})

test_that("Leave future out cross validation works", {
  skip_on_cran()
  skip_on_ci()
  x <- sdmTMB_cv(
    present ~ 1,
    data = pcod_2011,
    mesh = pcod_mesh_2011,
    lfo = TRUE,
    lfo_forecast = 1,
    lfo_validations = 2,
    family = binomial(),
    time = "year",
    predictive = "mle-eb"
  )
  expect_equal(class(x$sum_loglik), "numeric")
  expect_equal(x$sum_loglik, sum(x$data$cv_loglik))
  expect_equal(x$sum_loglik, sum(x$fold_loglik))

  expected_loglik <- stats::dbinom(
    x = x$data$present,
    size = 1,
    prob = x$data$cv_predicted,
    log = TRUE
  )
  expected_fold_loglik <- vapply(
    seq_along(x$models),
    function(k) sum(expected_loglik[x$data$cv_fold == k + 1L]),
    numeric(1L)
  )
  expect_equal(x$data$cv_loglik, expected_loglik, tolerance = 1e-8)
  expect_equal(x$fold_loglik, expected_fold_loglik, tolerance = 1e-8)
  expect_equal(x$sum_loglik, sum(expected_loglik), tolerance = 1e-8)

  expect_true("data.frame" %in% class(x$data))
  expect_true(inherits(x$models[[1]], "sdmTMB"))

  # Can see how the folds are assigned with
  table(x$models[[1]]$data$cv_fold, x$models[[1]]$data$year)

  expect_equal(length(x$models), 2)
  expect_equal(length(x$fold_loglik), 2)
  expect_equal(length(x$max_gradients), 2)
  expect_equal(cor(x$data$cv_fold[x$data$cv_fold!=1], x$data$year[x$data$cv_fold!=1]), 1.0)
})

test_that("LFO fold assignments follow documented structure", {
  skip_on_cran()
  skip_on_ci()

  # Test the documented example from help: 9 time steps, lfo_forecast = 2, lfo_validations = 3
  # Expected:
  # - Fit data to time steps 1 to 5, predict and validate step 7.
  # - Fit data to time steps 1 to 6, predict and validate step 8.
  # - Fit data to time steps 1 to 7, predict and validate step 9.

  # Use pcod data which has 9 time steps: 2003, 2004, 2005, 2007, 2009, 2011, 2013, 2015, 2017
  time_steps <- sort(unique(pcod$year))
  expect_equal(length(time_steps), 9)

  # This should work if we have enough validation periods
  # With lfo_forecast = 2 and lfo_validations = 2 instead of 3
  mesh <- make_mesh(pcod, c("X", "Y"), cutoff = 25)
  x <- sdmTMB_cv(
    present ~ 1,
    data = pcod,
    mesh = mesh,
    lfo = TRUE,
    lfo_forecast = 2,
    lfo_validations = 2,  # Reduced to 2 to fit in 9 time steps
    family = binomial(),
    spatiotemporal = "off",
    time = "year"
  )

  # Check fold structure
  fold_table <- table(x$data$cv_fold, x$data$year)

  # Validation 1: Should train on years 2003-2011 (time steps 1-5), validate on 2015 (step 7)
  # Validation 2: Should train on years 2003-2013 (time steps 1-6), validate on 2017 (step 8)

  # Check that validation years have the right fold assignments
  # For lfo_forecast = 2, validation data should be in folds k + lfo_forecast
  expect_true(all(x$data$cv_fold[x$data$year == 2015] == 3))  # fold 1 + 2
  expect_true(all(x$data$cv_fold[x$data$year == 2017] == 4))  # fold 2 + 2

  # Check that training years are properly assigned
  # For validation 1: years 2003-2011 should have fold <= 1
  train_years_1 <- c(2003, 2004, 2005, 2007, 2009, 2011)
  expect_true(all(x$data$cv_fold[x$data$year %in% train_years_1] <= 1))

  # For validation 2: years 2003-2013 should have fold <= 2
  train_years_2 <- c(2003, 2004, 2005, 2007, 2009, 2011, 2013)
  expect_true(all(x$data$cv_fold[x$data$year %in% train_years_2] <= 2))
})

test_that("LFO CV scores delta observations with explicit validation masks", {
  skip_on_cran()
  skip_on_ci()

  d <- subset(pcod, year %in% c(2003, 2004, 2005, 2007, 2009))
  d$cv_row <- seq_len(nrow(d))
  mesh <- make_mesh(d, c("X", "Y"), cutoff = 25)
  cv_args <- list(
    formula = density ~ depth_scaled,
    data = d,
    mesh = mesh,
    spatial = "off",
    spatiotemporal = "off",
    lfo = TRUE,
    lfo_forecast = 2,
    lfo_validations = 2,
    time = "year",
    parallel = FALSE
  )
  validation_years <- tail(sort(unique(d$year)), 2)

  x_delta <- do.call(sdmTMB_cv, c(list(family = delta_gamma()), cv_args))
  expect_equal(sort(unique(x_delta$data$year)), validation_years)
  expect_false(any(x_delta$data$year == 2005))

  for (k in seq_along(x_delta$models)) {
    object <- x_delta$models[[k]]
    validation_fold <- k + cv_args$lfo_forecast
    validation <- object$data$cv_fold == validation_fold
    validation_data <- object$data[validation, , drop = FALSE]
    predicted <- predict(object, newdata = validation_data, type = "response")
    shape <- exp(object$model$par[["ln_phi"]])
    expected <- ifelse(
      validation_data$density == 0,
      log1p(-predicted$est1),
      log(predicted$est1) + stats::dgamma(
        validation_data$density,
        shape = shape,
        scale = predicted$est2 / shape,
        log = TRUE
      )
    )
    actual <- x_delta$data$cv_loglik[
      match(validation_data$cv_row, x_delta$data$cv_row)
    ]

    expect_true(any(validation_data$density == 0))
    expect_true(any(validation_data$density > 0))
    expect_equal(actual, expected, tolerance = 1e-8)
    expect_equal(x_delta$fold_loglik[[k]], sum(expected), tolerance = 1e-8)

    scoring_data <- object$tmb_data
    scoring_data$weights_i <- as.numeric(validation)
    scoring_obj <- make_sdmTMB_adfun(scoring_data, get_pars(object),
      object$tmb_map, object$tmb_random)
    report <- scoring_obj$report(object$tmb_obj$env$last.par.best)
    expect_equal(report$jnll_obs[!validation], rep(0, sum(!validation)))
  }

  x_poisson <- do.call(
    sdmTMB_cv,
    c(list(family = delta_gamma(type = "poisson-link")), cv_args)
  )
  expect_equal(sort(unique(x_poisson$data$year)), validation_years)
  expect_true(all(is.finite(x_poisson$data$cv_loglik)))
  expect_equal(x_poisson$sum_loglik, sum(x_poisson$data$cv_loglik), tolerance = 1e-8)
  expect_equal(x_poisson$sum_loglik, sum(x_poisson$fold_loglik), tolerance = 1e-8)
  expect_false(isTRUE(all.equal(x_poisson$sum_loglik, x_delta$sum_loglik)))
})

test_that("CV report likelihood respects row order and user weights", {
  skip_on_cran()
  skip_on_ci()

  set.seed(1234)
  d <- subset(pcod, year %in% c(2003, 2004, 2005, 2007))
  d <- d[sample(nrow(d)), , drop = FALSE]
  mesh <- make_mesh(d, c("X", "Y"), cutoff = 25)
  weights <- seq(1, 2, length.out = nrow(d))
  x <- sdmTMB_cv(
    present ~ depth_scaled,
    data = d,
    mesh = mesh,
    spatial = "off",
    spatiotemporal = "off",
    family = binomial(),
    time = "year",
    k_folds = 2,
    weights = weights,
    parallel = FALSE
  )
  expected <- weights * stats::dbinom(
    x = d$present,
    size = 1,
    prob = x$data$cv_predicted,
    log = TRUE
  )

  expect_equal(x$data$cv_loglik, expected, tolerance = 1e-8)
  expect_equal(x$sum_loglik, sum(expected), tolerance = 1e-8)
  expect_equal(x$sum_loglik, sum(x$fold_loglik), tolerance = 1e-8)
  for (k in seq_along(x$models)) {
    object <- x$models[[k]]
    expected_fit_weights <- weights[object$data[["_sdm_order_"]]] *
      (object$data$cv_fold != k)
    expect_equal(object$tmb_data$weights_i, expected_fit_weights)
  }
})

test_that("Random CV folds keep data aligned with the mesh if unsorted by time #564", {
  skip_on_cran()

  set.seed(1)
  d <- pcod_2011[sample(nrow(pcod_2011)), , drop = FALSE]
  mesh <- make_mesh(d, c("X", "Y"), cutoff = 20)
  fit_cv <- function(...) {
    sdmTMB_cv(
      present ~ depth_scaled,
      data = d,
      mesh = mesh,
      time = "year",
      spatial = "on",
      spatiotemporal = "off",
      family = binomial(),
      predictive = "mle-eb",
      parallel = FALSE,
      ...
    )
  }
  x <- fit_cv(k_folds = 2)
  y <- fit_cv(fold_ids = x$data$cv_fold)

  expect_equal(x$models[[1]]$data$X, mesh$loc_xy[, 1], ignore_attr = TRUE)
  expect_equal(x$data$cv_loglik, y$data$cv_loglik, tolerance = 1e-6)
})

test_that("CV report likelihood preserves binomial trial sizes", {
  d <- pcod_2011
  d$proportion <- (d$present + 1) / 3
  trials <- rep(3, nrow(d))
  fold <- rep(1:2, length.out = nrow(d))

  x <- sdmTMB_cv(
    proportion ~ depth_scaled,
    data = d,
    mesh = pcod_mesh_2011,
    spatial = "off",
    spatiotemporal = "off",
    family = binomial(),
    fold_ids = fold,
    weights = trials,
    parallel = FALSE
  )
  expected <- stats::dbinom(
    x$data$proportion * trials,
    size = trials,
    prob = x$data$cv_predicted,
    log = TRUE
  )

  expect_equal(x$data$cv_loglik, expected, tolerance = 1e-8)
  expect_equal(x$sum_loglik, sum(expected), tolerance = 1e-8)
})

test_that("LFO parameter validation works", {
  skip_on_cran()
  skip_on_ci()

  mesh <- make_mesh(pcod_2011, c("X", "Y"), cutoff = 25)

  # Should error when lfo_validations + lfo_forecast > number of time steps
  expect_error(
    sdmTMB_cv(
      present ~ 1,
      data = pcod_2011,  # Only 2 time steps
      mesh = mesh,
      lfo = TRUE,
      lfo_forecast = 2,
      lfo_validations = 3,  # 3 + 2 = 5 > 2 time steps
      family = binomial(),
      time = "year"
    ),
    "Not enough time steps"
  )
})

test_that("Cross validation with offsets works", {
  skip_on_cran()
  skip_on_ci()
  skip_if_not_installed("future")
  skip_if_not_installed("future.apply")

  set.seed(1)
  d <- pcod_2011
  d$log_effort <- rnorm(nrow(d))

  # library(future)
  # future::plan(future::multisession)

  expect_error(
    fit_cv_off1 <- sdmTMB_cv(
      density ~ 1,
      data = d,
      mesh = pcod_mesh_2011,
      family = tweedie(),
      spatial = "off",
      offset = d$log_effort, #<
      k_folds = 2,
      parallel = TRUE #<
    ))

  set.seed(1)
  fit_cv_off1 <- sdmTMB_cv(
    density ~ 1,
    data = d,
    mesh = pcod_mesh_2011,
    family = tweedie(),
    spatial = "off",
    offset = "log_effort", #<
    k_folds = 2,
    parallel = TRUE #<
  )

  set.seed(1)
  fit_cv_off2 <- sdmTMB_cv(
    density ~ 1,
    data = d,
    mesh = pcod_mesh_2011,
    family = tweedie(),
    spatial = "off",
    offset = "log_effort", #<
    k_folds = 2,
    parallel = FALSE #<
  )

  set.seed(1)
  fit_cv_off3 <- sdmTMB_cv(
    density ~ 1,
    data = d,
    mesh = pcod_mesh_2011,
    family = tweedie(),
    spatial = "off",
    offset = "log_effort", #<
    k_folds = 2,
    use_initial_fit = TRUE, #<
    parallel = TRUE #<
  )

  set.seed(1)
  fit_cv_off4 <- sdmTMB_cv(
    density ~ 1,
    data = d,
    mesh = pcod_mesh_2011,
    family = tweedie(),
    spatial = "off",
    offset = "log_effort", #<
    k_folds = 2,
    use_initial_fit = TRUE, #<
    parallel = FALSE #<
  )

  # now without offset
  set.seed(1)
  fit_cv_off5 <- sdmTMB_cv(
    density ~ 1,
    data = d,
    mesh = pcod_mesh_2011,
    family = tweedie(),
    spatial = "off",
    k_folds = 2,
    use_initial_fit = TRUE, #<
    parallel = TRUE #<
  )

  set.seed(1)
  fit_cv_off6 <- sdmTMB_cv(
    density ~ 1,
    data = d,
    mesh = pcod_mesh_2011,
    family = tweedie(),
    spatial = "off",
    k_folds = 2,
    use_initial_fit = TRUE, #<
    parallel = FALSE #<
  )

  set.seed(1)
  fit_cv_off7 <- sdmTMB_cv(
    density ~ 1,
    data = d,
    mesh = pcod_mesh_2011,
    family = tweedie(),
    spatial = "off",
    k_folds = 2,
    use_initial_fit = FALSE, #<
    parallel = FALSE #<
  )

  set.seed(1)
  fit_cv_off8 <- sdmTMB_cv(
    density ~ 1,
    data = d,
    mesh = pcod_mesh_2011,
    family = tweedie(),
    spatial = "off",
    k_folds = 2,
    use_initial_fit = TRUE, #<
    parallel = FALSE #<
  )

  expect_equal(round(fit_cv_off1$models[[1]]$model$par, 4), round(fit_cv_off2$models[[1]]$model$par, 4))
  expect_equal(round(fit_cv_off1$models[[1]]$model$par, 4), round(fit_cv_off3$models[[1]]$model$par, 4))
  expect_equal(round(fit_cv_off1$models[[1]]$model$par, 4), round(fit_cv_off4$models[[1]]$model$par, 4))

  # with/without offset:
  expect_false(identical(fit_cv_off1$models[[1]]$model$par, fit_cv_off5$models[[1]]$model$par))

  expect_equal(round(fit_cv_off5$models[[1]]$model$par, 4), round(fit_cv_off6$models[[1]]$model$par, 4))
  expect_equal(round(fit_cv_off5$models[[1]]$model$par, 4), round(fit_cv_off7$models[[1]]$model$par, 4))
  expect_equal(round(fit_cv_off5$models[[1]]$model$par, 4), round(fit_cv_off8$models[[1]]$model$par, 4))

  # future::plan(future::sequential)
})

test_that("Delta model cross validation works", {
  skip_on_cran()
  skip_on_ci()
  set.seed(1)
  n <- nrow(pcod_2011)
  folds <- sample(rep(1:2, length.out = n))
  out_tw <- sdmTMB_cv(
    density ~ depth_scaled,
    data = pcod_2011, mesh = pcod_mesh_2011, spatial = "off",
    family = tweedie(), fold_ids = folds
  )
  out_dg <- sdmTMB_cv(
    density ~ depth_scaled,
    data = pcod_2011, mesh = pcod_mesh_2011, spatial = "off",
    family = delta_gamma(), fold_ids = folds
  )
  diff_ll <- out_tw$sum_loglik - out_dg$sum_loglik
  expect_equal(round(diff_ll, 4), round(-19.8025, 4))

  out_dpg <- sdmTMB_cv(
    density ~ depth_scaled,
    data = pcod_2011, mesh = pcod_mesh_2011, spatial = "off",
    family = delta_gamma(type = "poisson-link"), fold_ids = folds
  )
  diff_ll <- out_dpg$sum_loglik - out_dg$sum_loglik
  expect_equal(round(diff_ll, 4), round(-4.5477, 4))
})

test_that("Cross validation with weights works", {
  skip_on_cran()
  skip_on_ci()

  # Test with constant mesh
  set.seed(123)
  d <- pcod_2011

  # Create some example weights
  weights_vec <- runif(nrow(d), 0.5, 1.5)

  # CV with weights
  set.seed(1)
  x_weighted <- sdmTMB_cv(
    density ~ depth_scaled,
    data = d,
    mesh = pcod_mesh_2011,
    family = tweedie(),
    spatial = "off",
    k_folds = 2,
    weights = weights_vec
  )

  # CV without weights (default)
  set.seed(1)
  x_unweighted <- sdmTMB_cv(
    density ~ depth_scaled,
    data = d,
    mesh = pcod_mesh_2011,
    family = tweedie(),
    spatial = "off",
    k_folds = 2
  )

  # Check that CV runs successfully with weights
  expect_s3_class(x_weighted, "sdmTMB_cv")
  expect_equal(class(x_weighted$sum_loglik), "numeric")
  expect_equal(x_weighted$sum_loglik, sum(x_weighted$data$cv_loglik))
  expect_equal(x_weighted$sum_loglik, sum(x_weighted$fold_loglik))
  expect_true("data.frame" %in% class(x_weighted$data))
  expect_equal(class(x_weighted$models[[1]]), "sdmTMB")

  # Weighted and unweighted CV should give different results
  expect_false(isTRUE(all.equal(x_weighted$sum_loglik, x_unweighted$sum_loglik)))

  # Test that predictions exist
  expect_true("cv_predicted" %in% names(x_weighted$data))
  expect_true("cv_loglik" %in% names(x_weighted$data))

  # Test with use_initial_fit = TRUE
  set.seed(1)
  x_weighted_init <- sdmTMB_cv(
    density ~ depth_scaled,
    data = d,
    mesh = pcod_mesh_2011,
    family = tweedie(),
    spatial = "off",
    k_folds = 2,
    weights = weights_vec,
    use_initial_fit = TRUE
  )
  expect_s3_class(x_weighted_init, "sdmTMB_cv")
  expect_equal(class(x_weighted_init$sum_loglik), "numeric")

  # Test error handling for mismatched weights length
  expect_error(
    sdmTMB_cv(
      density ~ depth_scaled,
      data = d,
      mesh = pcod_mesh_2011,
      family = tweedie(),
      spatial = "off",
      k_folds = 2,
      weights = c(1, 2, 3)  # Wrong length
    ),
    "same length as the number of rows"
  )

  # Test error handling for non-positive weights
  expect_error(
    sdmTMB_cv(
      density ~ depth_scaled,
      data = d,
      mesh = pcod_mesh_2011,
      family = tweedie(),
      spatial = "off",
      k_folds = 2,
      weights = c(rep(1, nrow(d) - 1), 0)  # Zero weight
    ),
    "must be positive"
  )

  expect_error(
    sdmTMB_cv(
      density ~ depth_scaled,
      data = d,
      mesh = pcod_mesh_2011,
      family = tweedie(),
      spatial = "off",
      k_folds = 2,
      weights = c(rep(1, nrow(d) - 1), -1)  # Negative weight
    ),
    "must be positive"
  )
})

test_that("Cross validation returns deviance residuals", {
  skip_on_cran()
  skip_on_ci()

  set.seed(123)
  d <- pcod_2011
  mesh <- make_mesh(d, c("X", "Y"), cutoff = 10)

  # Test with Gaussian family (simple case)
  d_pos <- subset(d, density > 0)
  d_pos$log_density <- log(d_pos$density)

  x_gauss <- sdmTMB_cv(
    log_density ~ depth_scaled,
    data = d_pos,
    mesh = mesh,
    family = gaussian(),
    spatial = "off",
    k_folds = 2
  )

  # Check that cv_deviance_resid column exists
  expect_true("cv_deviance_resid" %in% names(x_gauss$data))

  # Check that deviance residuals are numeric and not all NA
  expect_true(is.numeric(x_gauss$data$cv_deviance_resid))
  expect_false(all(is.na(x_gauss$data$cv_deviance_resid)))

  # Check that we have the same number of residuals as rows
  expect_equal(length(x_gauss$data$cv_deviance_resid), nrow(d_pos))

  # Test with Tweedie family
  set.seed(123)
  x_tweedie <- sdmTMB_cv(
    density ~ depth_scaled,
    data = d,
    mesh = mesh,
    family = tweedie(),
    spatial = "off",
    k_folds = 2
  )

  expect_true("cv_deviance_resid" %in% names(x_tweedie$data))
  expect_false(all(is.na(x_tweedie$data$cv_deviance_resid)))

  # Test with binomial family
  set.seed(123)
  x_binom <- sdmTMB_cv(
    present ~ depth_scaled,
    data = d,
    mesh = mesh,
    family = binomial(),
    spatial = "off",
    k_folds = 2
  )

  expect_true("cv_deviance_resid" %in% names(x_binom$data))
  expect_false(all(is.na(x_binom$data$cv_deviance_resid)))
})

test_that("Deviance residuals work with different families", {
  skip_on_cran()
  skip_on_ci()

  set.seed(456)
  d <- pcod_2011
  mesh <- make_mesh(d, c("X", "Y"), cutoff = 10)

  # Gamma family
  d_pos <- subset(d, density > 0)
  x_gamma <- sdmTMB_cv(
    density ~ depth_scaled,
    data = d_pos,
    mesh = mesh,
    family = Gamma(link = "log"),
    spatial = "off",
    k_folds = 2
  )

  expect_true("cv_deviance_resid" %in% names(x_gamma$data))
  expect_false(all(is.na(x_gamma$data$cv_deviance_resid)))

  # Lognormal family
  x_lognormal <- sdmTMB_cv(
    density ~ depth_scaled,
    data = d_pos,
    mesh = mesh,
    family = lognormal(),
    spatial = "off",
    k_folds = 2
  )

  expect_true("cv_deviance_resid" %in% names(x_lognormal$data))
  expect_false(all(is.na(x_lognormal$data$cv_deviance_resid)))

  # Negative binomial (nbinom2)
  d$count <- round(d$density)
  x_nbinom2 <- sdmTMB_cv(
    count ~ depth_scaled,
    data = d,
    mesh = mesh,
    family = nbinom2(),
    spatial = "off",
    k_folds = 2
  )

  expect_true("cv_deviance_resid" %in% names(x_nbinom2$data))
  expect_false(all(is.na(x_nbinom2$data$cv_deviance_resid)))
})

test_that("Deviance residuals work with delta models", {
  skip_on_cran()
  skip_on_ci()

  set.seed(789)
  d <- pcod_2011
  mesh <- make_mesh(d, c("X", "Y"), cutoff = 10)

  # Delta-gamma model
  x_delta <- sdmTMB_cv(
    density ~ depth_scaled,
    data = d,
    mesh = mesh,
    family = delta_gamma(),
    spatial = "off",
    k_folds = 2
  )

  # Check that cv_deviance_resid column exists for delta models
  expect_true("cv_deviance_resid" %in% names(x_delta$data))
  expect_false(all(is.na(x_delta$data$cv_deviance_resid)))

  # Delta-lognormal model
  x_delta_lnorm <- sdmTMB_cv(
    density ~ depth_scaled,
    data = d,
    mesh = mesh,
    family = delta_lognormal(),
    spatial = "off",
    k_folds = 2
  )

  expect_true("cv_deviance_resid" %in% names(x_delta_lnorm$data))
  expect_false(all(is.na(x_delta_lnorm$data$cv_deviance_resid)))
})

test_that("Deviance residuals work with non-constant mesh", {
  skip_on_cran()
  skip_on_ci()

  set.seed(321)
  d <- pcod_2011

  # Use mesh_args instead of mesh to create non-constant mesh
  x_nc <- sdmTMB_cv(
    density ~ depth_scaled,
    data = d,
    mesh_args = list(xy_cols = c("X", "Y"), cutoff = 10),
    family = tweedie(),
    spatial = "off",
    k_folds = 2
  )

  # Check that cv_deviance_resid column exists with non-constant mesh
  expect_true("cv_deviance_resid" %in% names(x_nc$data))
  expect_false(all(is.na(x_nc$data$cv_deviance_resid)))
})

test_that("Deviance residuals work with LFO cross-validation", {
  skip_on_cran()
  skip_on_ci()

  set.seed(654)
  x_lfo <- sdmTMB_cv(
    present ~ 1,
    data = pcod_2011,
    mesh = pcod_mesh_2011,
    lfo = TRUE,
    lfo_forecast = 1,
    lfo_validations = 2,
    family = binomial(),
    spatial = "off",
    time = "year"
  )

  # Check that cv_deviance_resid exists for LFO
  expect_true("cv_deviance_resid" %in% names(x_lfo$data))
  # For LFO, deviance residuals might not be available (uses old method)
  # Just check the column exists
})

test_that("Deviance residuals match single-model residuals", {
  skip_on_cran()
  skip_on_ci()

  set.seed(111)
  d <- pcod_2011
  mesh <- make_mesh(d, c("X", "Y"), cutoff = 10)

  # Fit a single model
  fit <- sdmTMB(
    density ~ depth_scaled,
    data = d,
    mesh = mesh,
    family = tweedie(),
    spatial = "off"
  )

  # Get deviance residuals from the fit
  dev_res_fit <- residuals(fit, type = "deviance")

  # Do CV with k_folds = 2
  set.seed(111)
  x_cv <- sdmTMB_cv(
    density ~ depth_scaled,
    data = d,
    mesh = mesh,
    family = tweedie(),
    spatial = "off",
    k_folds = 2
  )

  # The CV deviance residuals should be calculated from models
  # fitted without the held-out fold, so they won't exactly match
  # the full-data residuals. But they should be in a similar range
  # and have similar properties.
  expect_true(is.numeric(x_cv$data$cv_deviance_resid))
  expect_false(all(is.na(x_cv$data$cv_deviance_resid)))

  # Check that the range is reasonable (not wildly different)
  # This is a soft check - just ensuring they're in the same ballpark
  expect_true(
    max(abs(x_cv$data$cv_deviance_resid), na.rm = TRUE) <
    max(abs(dev_res_fit)) * 3
  )
})

make_cv_nonlocal_data <- function() {
  set.seed(303)
  n_t <- 4L
  n_s <- 5L
  year <- rep(seq_len(n_t), each = n_s)
  X <- rep(seq_len(n_s), times = n_t)
  Y <- rep(seq_len(2L), length.out = n_t * n_s)
  x1 <- as.numeric(scale(sin(year / 2) + X / max(X)))
  eta <- 0.1 + 0.6 * x1

  data.frame(
    y = eta + stats::rnorm(length(eta), sd = 0.05),
    x1 = x1,
    year = year,
    X = X,
    Y = Y
  )
}

test_that("Cross validation handles covariate diffusion under year-based folds", {
  skip_on_cran()

  dat <- make_cv_nonlocal_data()
  mesh <- make_mesh(dat, xy_cols = c("X", "Y"), cutoff = 0.2)
  nonlocal_grid <- make_nl_covariate_grid(mesh, sort(unique(dat$year)), "x1")
  fold_ids <- as.integer(factor(dat$year))

  fit_base <- sdmTMB_cv(
    y ~ x1,
    data = dat,
    mesh = mesh,
    time = "year",
    fold_ids = fold_ids,
    family = gaussian(),
    spatial = "off",
    spatiotemporal = "off",
    parallel = FALSE
  )

  suppressWarnings(fit_time <- sdmTMB_cv(
    y ~ x1,
    data = dat,
    mesh = mesh,
    time = "year",
    fold_ids = fold_ids,
    family = gaussian(),
    spatial = "off",
    spatiotemporal = "off",
    parallel = FALSE,
    nonlocal_formula = ~ time_lag(x1),
    nonlocal_data = nonlocal_grid,
    control = sdmTMBcontrol(newton_loops = 0)
  ))

  suppressWarnings(
  fit_space <- sdmTMB_cv(
    y ~ x1,
    data = dat,
    mesh = mesh,
    time = "year",
    fold_ids = fold_ids,
    family = gaussian(),
    spatial = "off",
    spatiotemporal = "off",
    parallel = FALSE,
    nonlocal_formula = ~ diffusion(x1),
    nonlocal_data = nonlocal_grid,
    control = sdmTMBcontrol(newton_loops = 0)
  ))

  expect_s3_class(fit_base, "sdmTMB_cv")
  expect_s3_class(fit_time, "sdmTMB_cv")
  expect_s3_class(fit_space, "sdmTMB_cv")

  expect_equal(nrow(fit_time$data), nrow(dat))
  expect_false(anyNA(fit_time$data$cv_predicted))
  expect_true(all(is.finite(fit_time$data$cv_predicted)))
  expect_true(is.finite(fit_time$sum_loglik))

  expect_equal(nrow(fit_space$data), nrow(dat))
  expect_false(anyNA(fit_space$data$cv_predicted))
  expect_true(all(is.finite(fit_space$data$cv_predicted)))
  expect_true(is.finite(fit_space$sum_loglik))
})

test_that("CV fold models skip the joint precision and cached Cholesky factor", {
  skip_on_cran()
  d <- pcod[pcod$year %in% c(2003, 2004, 2005), ]
  mesh <- make_mesh(d, c("X", "Y"), cutoff = 20)
  set.seed(1)
  x <- sdmTMB_cv(density ~ 1, data = d, mesh = mesh, family = tweedie(),
    k_folds = 2, parallel = FALSE)
  m <- x$models[[1]]
  expect_false("jointPrecision" %in% names(m$sd_report))
  expect_null(m$tmb_obj$env$L.created.by.newton)

  # serialized fold models (saved or returned from parallel workers) reload
  # without the cached Cholesky factor instead of segfaulting
  m2 <- unserialize(serialize(m, NULL))
  expect_output(print(m2), "Spatial SD")
  expect_equal(predict(m2)$est, predict(m)$est)

  # MVN draws still work
  r <- residuals(m, type = "mle-mvn")
  expect_length(r, nrow(d))
  p <- suppressMessages(predict(m, nsim = 2))
  expect_equal(dim(p), c(nrow(d), 2L))

  # a user-supplied `control` is respected
  set.seed(1)
  x <- sdmTMB_cv(density ~ 1, data = d, mesh = mesh, family = tweedie(),
    k_folds = 2, parallel = FALSE, control = sdmTMBcontrol())
  expect_true("jointPrecision" %in% names(x$models[[1]]$sd_report))

})

test_that("Integrated predictive: mle-eb is unchanged and outputs are well formed", {
  skip_on_cran()
  skip_on_ci()

  d <- pcod_2011
  fold <- rep(1:2, length.out = nrow(d))
  fit_cv <- function(...) {
    sdmTMB_cv(density ~ 1, data = d, mesh = pcod_mesh_2011,
      family = delta_gamma(), fold_ids = fold, parallel = FALSE, ...)
  }
  eb <- fit_cv(predictive = "mle-eb")
  expect_identical(eb$predictive, "mle-eb")
  expect_identical(eb$data$cv_loglik, eb$data$cv_loglik_mle_eb)
  expect_identical(eb$sum_loglik, eb$sum_loglik_mle_eb)

  for (p in c("mle-mvn", "joint")) {
    set.seed(1)
    x <- fit_cv(predictive = p, nsim = 50)
    expect_identical(x$predictive, p)
    expect_equal(x$data$cv_loglik_mle_eb, eb$data$cv_loglik_mle_eb)
    expect_equal(x$sum_loglik_mle_eb, eb$sum_loglik_mle_eb)
    expect_equal(length(x$data$cv_loglik), nrow(d))
    expect_true(all(is.finite(x$data$cv_loglik)))
    expect_equal(x$sum_loglik, sum(x$fold_loglik))
    expect_false(isTRUE(all.equal(x$sum_loglik, x$sum_loglik_mle_eb)))
  }
  expect_error(fit_cv(predictive = "mle-mvn", nsim = 2.5), regexp = "nsim")
})

test_that("Integrated predictive handles models without random effects", {
  skip_on_cran()
  skip_on_ci()

  d <- pcod_2011
  fold <- rep(1:2, length.out = nrow(d))
  fit_cv <- function(...) {
    sdmTMB_cv(present ~ depth_scaled, data = d, mesh = pcod_mesh_2011,
      spatial = "off", family = binomial(), fold_ids = fold,
      parallel = FALSE, ...)
  }
  x <- fit_cv(predictive = "mle-mvn", nsim = 10)
  expect_identical(x$data$cv_loglik, x$data$cv_loglik_mle_eb)
  set.seed(1)
  x <- fit_cv(predictive = "joint", nsim = 50)
  expect_true(all(is.finite(x$data$cv_loglik)))
})

test_that("Integrated predictive matches the analytic Gaussian predictive", {
  skip_on_cran()
  skip_on_ci()

  set.seed(1)
  mesh <- make_mesh(pcod_2011, c("X", "Y"), cutoff = 30)
  d <- sdmTMB_simulate(~ 1, data = pcod_2011, mesh = mesh, family = gaussian(),
    range = 30, sigma_O = 1, phi = 0.2, B = 0.5)
  fold <- rep(1:2, length.out = nrow(d))
  weights <- seq(1, 2, length.out = nrow(d))
  set.seed(2)
  x <- sdmTMB_cv(observed ~ 1, data = d, mesh = mesh, fold_ids = fold,
    weights = weights, parallel = FALSE, predictive = "mle-mvn", nsim = 5000)

  expected <- numeric(nrow(d))
  for (k in 1:2) {
    object <- x$models[[k]]
    obj <- object$tmb_obj
    par <- obj$env$last.par.best
    H <- obj$env$spHess(par, random = TRUE)
    A <- object$tmb_data$A_st[object$tmb_data$A_spatial_index + 1L, , drop = FALSE]
    held <- which(object$data$cv_fold == k)
    a <- A[held, , drop = FALSE]
    field_var <- Matrix::colSums(Matrix::t(a) * Matrix::solve(H, Matrix::t(a)))
    mu <- as.vector(par[["b_j"]] + a %*% par[names(par) == "omega_s"])
    sd <- sqrt(field_var + exp(par[["ln_phi"]])^2)
    rows <- object$data[["_sdm_order_"]][held]
    expected[rows] <- weights[rows] *
      stats::dnorm(d$observed[rows], mu, sd, log = TRUE)
  }
  expect_equal(x$data$cv_loglik, expected, tolerance = 0.01)
  expect_gt(x$sum_loglik, x$sum_loglik_mle_eb)
})

test_that("elpd() hands sdmTMB_cv() output to loo", {
  skip_on_cran()
  skip_if_not_installed("loo")

  d <- pcod_2011
  fold <- rep(1:2, length.out = nrow(d))
  fit_cv <- function(formula) {
    sdmTMB_cv(formula, data = d, mesh = pcod_mesh_2011, spatial = "off",
      family = tweedie(), fold_ids = fold, parallel = FALSE)
  }
  m1 <- fit_cv(density ~ 1)
  m2 <- fit_cv(density ~ depth_scaled + depth_scaled2)
  e2 <- loo::elpd(m2)
  expect_s3_class(e2, "elpd_generic")
  expect_equal(e2$pointwise[, "elpd"], m2$data$cv_loglik)
  expect_equal(e2$estimates["elpd", "Estimate"], m2$sum_loglik)

  comp <- loo::loo_compare(list(null = loo::elpd(m1), depth = e2))
  diff <- m2$data$cv_loglik - m1$data$cv_loglik
  expect_equal(abs(comp[2, "elpd_diff"]), abs(sum(diff)))
  expect_equal(comp[2, "se_diff"], sqrt(length(diff)) * stats::sd(diff))

  m2$data$cv_loglik[1] <- NA
  expect_error(loo::elpd(m2), regexp = "NA")
})

test_that("Cross validation works without a mesh", {
  skip_on_cran()
  skip_on_ci()
  d <- pcod_2011
  mesh <- make_mesh(d, c("X", "Y"), cutoff = 30)
  fold_ids <- rep(1:2, length.out = nrow(d))
  cv <- sdmTMB_cv(density ~ depth_scaled, data = d, family = tweedie(),
    time = "year", fold_ids = fold_ids)
  expect_identical(cv$models[[1]]$spatial, "off")
  expect_identical(cv$models[[1]]$spatiotemporal, "off")
  # same as with a placeholder mesh and the fields turned off:
  cv_mesh <- sdmTMB_cv(density ~ depth_scaled, data = d, family = tweedie(),
    time = "year", fold_ids = fold_ids, mesh = mesh,
    spatial = "off", spatiotemporal = "off")
  expect_equal(cv$sum_loglik, cv_mesh$sum_loglik, tolerance = 1e-6)
  expect_equal(cv$data$cv_predicted, cv_mesh$data$cv_predicted, tolerance = 1e-6)

  cv_delta <- sdmTMB_cv(density ~ depth_scaled, data = d,
    family = delta_gamma(), time = "year", fold_ids = fold_ids)
  expect_identical(cv_delta$models[[1]]$spatial, c("off", "off"))
  expect_true(is.finite(cv_delta$sum_loglik))
  expect_error(
    sdmTMB_cv(density ~ 1, data = d, family = tweedie(), fold_ids = fold_ids,
      spatial = "on"),
    regexp = "mesh"
  )
})

test_that("CV deviance residuals are calculated for held-out rows", {
  skip_on_cran()

  d <- pcod_2011
  w <- seq(0.5, 1.5, length.out = nrow(d))
  x <- sdmTMB_cv(
    present ~ depth_scaled,
    data = d,
    spatial = "off",
    family = binomial(),
    fold_ids = rep(1:2, length.out = nrow(d)),
    weights = w,
    parallel = FALSE
  )
  p <- x$data$cv_predicted
  expected <- sign(d$present - p) *
    sqrt(-2 * w * stats::dbinom(d$present, 1, p, log = TRUE))
  expect_equal(x$data$cv_deviance_resid, expected, tolerance = 1e-6)
})

test_that("CV with use_initial_fit matches independent fits if meshes or fields differ by fold", {
  skip_on_cran()

  d <- pcod_2011
  d$fold <- rep(1:3, length.out = nrow(d))
  fit_cv <- function(...) {
    sdmTMB_cv(
      data = d,
      fold_ids = "fold",
      spatiotemporal = "off",
      predictive = "mle-eb",
      parallel = FALSE,
      ...
    )
  }

  # a mesh per fold, with differing numbers of vertices
  args <- list(present ~ depth_scaled, family = binomial(),
    mesh_args = list(xy_cols = c("X", "Y"), cutoff = 25))
  x <- do.call(fit_cv, args)
  y <- do.call(fit_cv, c(args, use_initial_fit = TRUE))
  n_s <- vapply(x$models, function(m) m$spde$mesh$n, numeric(1L))
  expect_gt(length(unique(n_s)), 1L)
  expect_equal(y$data$cv_predicted, x$data$cv_predicted, tolerance = 1e-4)

  # the spatial field collapses only in the first fold
  set.seed(1)
  mesh <- make_mesh(d, c("X", "Y"), cutoff = 25)
  d$z <- stats::rnorm(nrow(d), sd = 0.3)
  signal <- sin(d$X / 15) + cos(d$Y / 15)
  d$z[d$fold == 1] <- d$z[d$fold == 1] + 2 * signal[d$fold == 1]
  d$fold[d$fold == 3] <- 2
  args <- list(z ~ 1, mesh = mesh,
    control = sdmTMBcontrol(collapse_spatial_variance = TRUE))
  x <- do.call(fit_cv, args)
  y <- do.call(fit_cv, c(args, use_initial_fit = TRUE))
  expect_identical(vapply(x$models, function(m) m$spatial, ""), c("off", "on"))
  expect_equal(y$fold_loglik, x$fold_loglik, tolerance = 1e-4)

  # and only in a later fold
  d$fold <- 3 - d$fold
  x <- do.call(fit_cv, args)
  y <- do.call(fit_cv, c(args, use_initial_fit = TRUE))
  expect_identical(vapply(y$models, function(m) m$spatial, ""), c("on", "off"))
  expect_equal(y$fold_loglik, x$fold_loglik, tolerance = 1e-4)
  expect_true(all(y$pdHess))
})

test_that("CV arguments in `...` are found when passed through a wrapper", {
  skip_on_cran()

  d <- pcod_2011
  fold <- rep(1:2, length.out = nrow(d))
  wrapper <- function(data, ...) {
    w <- rep(100, nrow(data)) # must not mask the caller's `w`
    sdmTMB_cv(data = data, ...)
  }
  caller <- function() {
    w <- rep(1, nrow(d))
    fam <- binomial()
    off <- "log_effort"
    d$log_effort <- 0.1
    wrapper(d, formula = present ~ 1, spatial = "off", family = fam,
      weights = w, offset = off, fold_ids = fold, parallel = FALSE)
  }
  x <- caller()
  expect_equal(
    x$data$cv_loglik,
    stats::dbinom(d$present, 1, x$data$cv_predicted, log = TRUE)
  )
})

test_that("CV works with any fold labels", {
  skip_on_cran()

  d <- pcod_2011
  id <- rep(1:3, length.out = nrow(d))
  fit_cv <- function(fold_ids, data = d) {
    sdmTMB_cv(present ~ depth_scaled, data = data, spatial = "off",
      family = binomial(), fold_ids = fold_ids, parallel = FALSE)
  }
  x <- fit_cv(id)
  for (labels in list(2:4, c(0, 5, 10), c("a", "b", "c"), factor(c("a", "b", "c")))) {
    y <- fit_cv(labels[id])
    expect_equal(y$data$cv_loglik, x$data$cv_loglik)
    expect_equal(y$fold_loglik, x$fold_loglik)
    expect_identical(y$data$cv_fold, labels[id])
  }
  expect_equal(
    sdmTMB_stacking(list(y, y)),
    sdmTMB_stacking(list(x, x))
  )

  # output from a previous call
  y <- fit_cv("cv_fold", data = x$data)
  expect_equal(y$data$cv_loglik, x$data$cv_loglik)

  expect_error(fit_cv(c(id, 1)), "fold_ids")
  expect_error(fit_cv(rep(1, nrow(d))), "at least two folds")
  d$present[id == 2] <- NA
  expect_error(fit_cv(id, data = d), "no rows")
})

test_that("Random CV folds are balanced within and across time steps", {
  set.seed(1)
  for (n in c(1, 3, 8, 10)) {
    time <- sample(rep(seq_len(20), each = n))
    fold <- cv_random_folds(time, k_folds = 8)
    expect_lte(diff(range(table(factor(fold, levels = 1:8)))), 1)
    within <- table(time, factor(fold, levels = 1:8))
    expect_true(all(apply(within, 1, function(x) diff(range(x))) <= 1))
  }
  # with one row per time step, groupings should still vary and not only labels
  together <- replicate(50, {
    fold <- cv_random_folds(1:24, k_folds = 4)
    fold[1] == fold[5]
  })
  expect_true(any(together) && !all(together))
})

test_that("CV fold arguments are validated", {
  expect_error(sdmTMB_cv(present ~ 1, data = pcod_2011, k_folds = 1), "k_folds")
  expect_error(sdmTMB_cv(present ~ 1, data = pcod_2011, k_folds = 2.5), "k_folds")
  expect_error(
    sdmTMB_cv(present ~ 1, data = pcod_2011[1:3, ], k_folds = 4), "k_folds")
  expect_error(
    sdmTMB_cv(present ~ 1, data = pcod_2011, time = "year", lfo = TRUE,
      lfo_forecast = 0, lfo_validations = 2),
    "lfo_forecast"
  )
})

test_that("CV returns NA if a fold's posterior can't be sampled", {
  local_mocked_bindings(cv_param_sampler = function(...) function(n) stop("not positive"))
  expect_warning(
    ll <- cv_integrated_loglik(NULL, NULL, 1:3, "joint", nsim = 10L),
    "returning NA"
  )
  expect_identical(ll, rep(NA_real_, 3))
})
