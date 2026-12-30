test_that("rmvnorm sim prediction works with no random effects", {
  skip_on_cran()
  m <- sdmTMB(
    data = pcod_2011,
    formula = density ~ 0 + as.factor(year),
    mesh = pcod_mesh_2011, family = tweedie(link = "log"),
    spatial = "off", spatiotemporal = "off"
  )
  set.seed(1)
  nd <- replicate_df(qcs_grid_small, "year", unique(pcod_2011$year))
  p <- predict(m, newdata = nd, nsim = 30L)
  p1 <- predict(m, newdata = nd)
  expect_identical(class(p)[[1]], "matrix")
  expect_identical(ncol(p), 30L)
  .mean <- apply(p, 1, mean)
  expect_gt(sd(p[1, , drop = TRUE]), 0.1)
  expect_gt(cor(.mean, p1$est), 0.99)

  # still works with type = "response"
  # p2 <- predict(m, newdata = nd[nd$year >= 2011, ], nsim = 30L, type = "response")
  # .mean2 <- apply(p2, 1, mean)
  # expect_gt(cor(.mean2, exp(p1$est)), 0.99)
})

test_that("rmvnorm sim prediction works", {
  skip_on_cran()
  m <- sdmTMB(
    data = pcod_2011,
    formula = density ~ 0 + as.factor(year),
    mesh = pcod_mesh_2011, family = tweedie(link = "log"))
  set.seed(1)
  nd <- replicate_df(qcs_grid_small, "year", unique(pcod_2011$year))
  p <- predict(m, newdata = nd, nsim = 15L)
  p1 <- predict(m, newdata = nd)
  expect_identical(class(p)[[1]], "matrix")
  expect_identical(ncol(p), 15L)

  # expect_equal(round(p[1:2, 1:10], 5),
  #   structure(c(1.71569, 1.83575, -1.33492, -1.27293, 0.38908, 0.70163,
  #     1.45686, 1.60475, 2.30503, 2.1425, 1.34876, 1.33194, 4.38547,
  #     4.14214, 1.29596, 1.0981, 0.50995, 0.37118, 1.85081, 1.80129), .Dim = c(2L,
  #       10L), .Dimnames = list(c("0", "0"), NULL)))

  .mean <- apply(p, 1, mean)
  .sd <- apply(p, 1, sd)
  expect_gt(cor(.mean, p1$est), 0.99)
})

test_that("get_index_sims works", {
  skip_on_cran()
  m <- sdmTMB(density ~ 0 + as.factor(year),
    data = pcod_2011, mesh = pcod_mesh_2011, family = tweedie(link = "log"),
    time = "year", spatiotemporal = "off"
  )
  qcs_grid_2011 <- replicate_df(qcs_grid_small, "year", unique(pcod_2011$year))
  set.seed(1029)
  p <- predict(m, newdata = qcs_grid_2011, nsim = 50L)
  expect_equal(ncol(p), 50L)
  expect_equal(nrow(p), nrow(qcs_grid_2011))

  # library(dplyr)
  # a <- reshape2::melt(p)
  # a <- group_by(a, Var1, Var2) |> summarize(est = sum(exp(value)))
  # a <- group_by(a, Var1) |> summarise(est = median(est))

  x <- get_index_sims(p)
  expect_equal(nrow(x), length(unique(qcs_grid_2011$year)))
  expect_true(sum(is.na(x$se)) == 0L)


  x_sims <- get_index_sims(p, return_sims = TRUE)
  expect_equal(nrow(x_sims), nrow(x) * ncol(p))

  # all areas doubled:
  xa2 <- get_index_sims(p, area = rep(2, nrow(p)))
  expect_equal(xa2$est / x$est, rep(2, 4))

  # 1 year different:
  areas <- rep(1, nrow(p))
  areas[qcs_grid_2011$year == 2011] <- 3.14
  xpi <- get_index_sims(p, area = areas)
  expect_equal(xpi$est / x$est, c(3.14, 1, 1, 1))

  # 5 cells different:
  areas[1:5] <- 0.01
  xpi2 <- get_index_sims(p, area = areas)
  expect_lt(xpi2$est[1], xpi$est[1])
  expect_equal(xpi2$est[-1], xpi$est[-1])

  # check that index still works with type = response
  expect_match(attr(p,"link"), "log")

  # p_response <- predict(m, newdata = qcs_grid_2011, nsim = 50L, type = "response")
  # expect_match(attr(p_response,"link"), "response")
  # expect_warning(get_index_sims(p_response))
  # suppressWarnings(
  #   x_response <- get_index_sims(p_response, agg_function = function(x) sum(x))
  #   )
  # x_sims2 <- get_index_sims(p)
  # # x_response$est
  # # x_sims2$est
  # expect_equal(mean(x_response$est/x_sims2$est), 1, tolerance = 0.01)
  #
  # # # check that area still works with type = response
  # suppressWarnings(
  # xpi2_response <- get_index_sims(p_response,
  #                                 area = areas,
  #                                 area_function = function(x, area) x * area,
  #                                 agg_function = function(x) sum(x ))
  # )
  # expect_equal(mean(xpi2$est[-1]/xpi2_response$est[-1]), 1, tolerance = 0.01)
  # expect_equal(xpi2$est[1]/xpi2_response$est[1], 1, tolerance = 0.05)

  # arg checking:
  expect_error(get_index_sims(3))
  expect_error(get_index_sims(level = 1.1))
  expect_error(get_index_sims(level = -0.1))
  expect_error(get_index_sims(area = c(1, 2)))
  expect_error(get_index_sims(area = rep(NA, nrow(p))))
  expect_error(get_index_sims(est_function = 3))
  expect_error(get_index_sims(agg_function = 3))

  # check that doesn't fail when attribute is missing, but does give warning
  attr(p,"link") <- NULL
  expect_warning(get_index_sims(p))
})

test_that("predict link attribute and get_index_sims work with delta", {
  skip_on_cran()
  m <- sdmTMB(density ~ 0 + as.factor(year),
              data = pcod_2011, mesh = pcod_mesh_2011, family = delta_gamma(),
              time = "year", spatiotemporal = "off"
  )
  qcs_grid_2011 <- replicate_df(qcs_grid_small, "year", unique(pcod_2011$year))
  set.seed(1029)

  p <- predict(m, newdata = qcs_grid_2011, nsim = 50L, model = 1)
  expect_equal(ncol(p), 50L)
  expect_equal(nrow(p), nrow(qcs_grid_2011))
  expect_match(attr(p,"link"), "logit")
  range(p)
  expect_lt(min(p),0)

  p <- predict(m, newdata = qcs_grid_2011, nsim = 50L, model = 2)
  expect_equal(ncol(p), 50L)
  expect_equal(nrow(p), nrow(qcs_grid_2011))
  expect_match(attr(p,"link"), "log")
  expect_no_match(attr(p,"link"), "logit")
  range(p)
  expect_gt(min(p),0)

  # p1 <- predict(m, newdata = qcs_grid_2011, nsim = 50L, model = 1, type = "response")
  # expect_equal(ncol(p1), 50L)
  # expect_equal(nrow(p1), nrow(qcs_grid_2011))
  # expect_no_match(attr(p1,"link"), "log")
  # expect_no_match(attr(p1,"link"), "logit")
  # expect_match(attr(p1,"link"), "response")
  #
  # p2 <- predict(m, newdata = qcs_grid_2011, nsim = 50L, model = 2, type = "response")
  # expect_equal(ncol(p2), 50L)
  # expect_equal(nrow(p2), nrow(qcs_grid_2011))
  # expect_no_match(attr(p2,"link"), "log")
  # expect_no_match(attr(p2,"link"), "logit")
  # expect_match(attr(p2,"link"), "response")
  #
  # p3 <- predict(m, newdata = qcs_grid_2011, nsim = 50L, model = 1, type = "response")
  # expect_equal(ncol(p3), 50L)
  # expect_equal(nrow(p3), nrow(qcs_grid_2011))
  # expect_no_match(attr(p3,"link"), "log")
  # expect_no_match(attr(p3,"link"), "logit")
  # expect_match(attr(p3,"link"), "response")
  #
  # # check the predictions in response space are indeed in the correct ranges
  # expect_lt(max(p1),1)
  # expect_gt(min(p1),0)
  # expect_gt(min(p2),1)
  # expect_lt(min(p3),1)
  # expect_gt(min(p3),0)
  # expect_lt(max(p3),max(p2))

  p <- predict(m, newdata = qcs_grid_2011, nsim = 50L)
  expect_equal(ncol(p), 50L)
  expect_equal(nrow(p), nrow(qcs_grid_2011))
  expect_match(attr(p,"link"), "log")
  expect_no_match(attr(p,"link"), "logit")
  range(p)
  expect_lt(min(p),0)

  x <- get_index_sims(p)
  expect_equal(nrow(x), length(unique(qcs_grid_2011$year)))
  expect_true(sum(is.na(x$se)) == 0L)

  x_regular <- get_index(m, newdata = qcs_grid_2011, bias_correct = TRUE)

  x_sims <- get_index_sims(p, return_sims = TRUE)
  expect_equal(nrow(x_sims), nrow(x) * ncol(p))
  expect_equal(mean(x$est/x_regular$est), 1, tolerance = 0.05)
})

test_that("rmvnorm sim prediction works with various sims_vars", {
  skip_on_cran()

  # https://github.com/sdmTMB/sdmTMB/issues/107
  d <- subset(pcod, year == 2003)
  pcod_spde <- make_mesh(d, c("X", "Y"), cutoff = 12)
  m1 <- sdmTMB(
    density ~ 1, data = d,
    mesh = pcod_spde, family = tweedie(link = "log"),
    spatial_varying = ~ 0 + depth_mean,
  )
  p1b <- predict(m1, nsim = 10, sims_var = 'zeta_s')
  expect_identical(dim(p1b), c(nrow(d), 10L))

  m2 <- sdmTMB(
    density ~ 1, data = d, control = sdmTMBcontrol(multiphase = FALSE),
    mesh = pcod_spde, family = tweedie(link = "log"),
    spatial_varying = ~ 0 + depth_mean + depth_sd,
  )
  p2b <- predict(m2, nsim = 10, sims_var = 'zeta_s')
  expect_identical(dim(p2b[[1]]), c(nrow(d), 10L))
  expect_identical(dim(p2b[[2]]), c(nrow(d), 10L))
  expect_identical(length(p2b), 2L)

  p2b <- predict(m2, nsim = 10, sims_var = 'est_rf')
  expect_identical(dim(p2b), c(nrow(d), 10L))

  p2b <- predict(m2, nsim = 10, sims_var = 'omega_s')
  expect_identical(dim(p2b), c(nrow(d), 10L))

  # no time column, so no spatiotemporal fields:
  expect_error(predict(m2, nsim = 2, sims_var = 'epsilon_st'), "no \"epsilon_st\"")
  expect_error(predict(m2, nsim = 2, sims_var = 'omega_s_A'), "must be one of")

  expect_error(
    predict(m2, nsim = 2, sims_var = 'omega_s', type = 'response'),
    "only supported with `sims_var = 'est'`"
  )

  # Delta models:

  # need more data to converge:
  d <- pcod
  pcod_spde <- make_mesh(d, c("X", "Y"), cutoff = 15)
  m3 <- sdmTMB(
    density ~ 1, data = d,
    mesh = pcod_spde, family = delta_gamma(),
    spatial_varying = ~ 0 + depth_mean + depth_sd,
  )
  p3b <- predict(m3, nsim = 3, sims_var = 'zeta_s', model = 1)
  expect_identical(dim(p3b[[1]]), c(nrow(d), 3L))
  expect_identical(dim(p3b[[2]]), c(nrow(d), 3L))
  expect_identical(length(p3b), 2L)

  expect_warning(p3b <- predict(m3, nsim = 3, sims_var = 'zeta_s', model = NA))
  expect_identical(dim(p3b[[1]]), c(nrow(d), 3L))
  expect_identical(dim(p3b[[2]]), c(nrow(d), 3L))
  expect_identical(length(p3b), 2L)

  p3b <- predict(m3, nsim = 3, sims_var = 'zeta_s', model = 2)
  expect_identical(dim(p3b[[1]]), c(nrow(d), 3L))
  expect_identical(dim(p3b[[2]]), c(nrow(d), 3L))
  expect_identical(length(p3b), 2L)

  p3c <- predict(m3, nsim = 3, sims_var = 'omega_s', model = 1)
  expect_identical(dim(p3c), c(nrow(d), 3L))

  expect_error(predict(m3, nsim = 3, sims_var = 'epsilon_st', model = 1), "component 1")
})

test_that("non-spatial models return est_non_rf predictions and draws", {
  set.seed(42)
  d <- data.frame(x = seq(-1, 1, length.out = 40))
  d$y <- 1 + 2 * d$x + rnorm(nrow(d), sd = 0.3)

  fit <- sdmTMB(y ~ x, data = d, spatial = "off")
  for (nd in list(NULL, d[c(3, 1, 7), ])) {
    p <- predict(fit, newdata = nd)
    expect_equal(p$est_non_rf, p$est)

    set.seed(1)
    reports <- predict(fit, newdata = nd, nsim = 3,
      return_tmb_report = TRUE)
    expected <- do.call(cbind, lapply(reports, function(r) r$proj_fe[, 1]))
    set.seed(1)
    draws <- predict(fit, newdata = nd, nsim = 3, sims_var = "est_non_rf")
    expect_equal(dim(draws), c(nrow(p), 3L))
    expect_equal(draws, expected)
    expect_true(all(is.finite(draws)))
  }
  expect_error(predict(fit, nsim = 2, sims_var = "est_rf"),
    'no "est_rf"')
})

test_that("nsim with s() and no other random effects works", {
  # https://github.com/sdmTMB/sdmTMB/issues/233
  # non-spatial model with smooth
  fit <- sdmTMB(
    density ~ s(depth),
    spatial = "off",
    data = pcod_2011,
    family = tweedie(link = "log")
  )
  p <- predict(fit, nsim = 3L)
  expect_true(ncol(p) == 3L)
})

test_that("gather/spread sims work", {
  skip_on_cran()

  m <- sdmTMB(density ~ 0 + depth_scaled + depth_scaled2,
    data = pcod_2011, mesh = pcod_mesh_2011, family = tweedie(),
    spatiotemporal = "off")
  x <- spread_sims(m, nsim = 10)
  expect_true(nrow(x) == 10L)
  expect_s3_class(x, "data.frame")

  x <- gather_sims(m, nsim = 10)
  expect_true(ncol(x) == 3L)
  expect_s3_class(x, "data.frame")
})

test_that("spread_sims() works without random effects", {
  skip_on_cran()
  m <- sdmTMB(density ~ depth_scaled, data = pcod_2011, spatial = "off",
    family = tweedie())
  set.seed(1)
  x <- spread_sims(m, nsim = 2000)
  expect_equal(nrow(x), 2000L)
  expect_equal(unname(sapply(x[2:3], sd)),
    tidy(m)$std.error, tolerance = 0.05)
})

test_that("spread_sims() labels draws when parameters precede b_j", {
  skip_on_cran()
  # ln_H_input comes before b_j in the parameter vector
  m <- sdmTMB(density ~ depth_scaled, data = pcod_2011, mesh = pcod_mesh_2011,
    family = tweedie(), anisotropy = TRUE)
  set.seed(1)
  x <- spread_sims(m, nsim = 2000)
  expect_equal(unname(sapply(x[c("X.Intercept.", "depth_scaled")], sd)),
    tidy(m)$std.error, tolerance = 0.1)

  # smoother linear terms and mapped coefficients get their own names
  m <- sdmTMB(density ~ depth_scaled + s(depth_scaled2, k = 4),
    data = pcod_2011, spatial = "off", family = tweedie(),
    control = sdmTMBcontrol(map = list(b_j = factor(c(1, NA)))))
  x <- expect_no_warning(spread_sims(m, nsim = 2))
  expect_true(all(c("X.Intercept.", "sdepth_scaled2") %in% names(x)))
  expect_false("depth_scaled" %in% names(x))
})

test_that("predict() can draw random effects only with sample_fe = FALSE", {
  skip_on_cran()
  m <- sdmTMB(
    density ~ depth_scaled, data = pcod_2011, mesh = pcod_mesh_2011,
    family = tweedie(link = "log"), time = "year", spatiotemporal = "iid"
  )
  nd <- replicate_df(qcs_grid_small, "year", unique(pcod_2011$year))
  p <- predict(m, newdata = nd)

  set.seed(1)
  r <- predict(m, newdata = nd, nsim = 5, sample_fe = FALSE, return_tmb_report = TRUE)
  expect_false(isTRUE(all.equal(r[[1]]$proj_omega_s_A, r[[2]]$proj_omega_s_A)))

  # fixed effects are held at the MLE:
  set.seed(1)
  s <- predict(m, newdata = nd, nsim = 50, sims_var = "est_non_rf",
    sample_fe = FALSE)
  expect_equal(s[, 1], p$est_non_rf)
  expect_equal(apply(s, 1, sd), rep(0, nrow(nd)))

  # random effects vary, with less total uncertainty than the joint draws:
  set.seed(1)
  s_re <- predict(m, newdata = nd, nsim = 50, sample_fe = FALSE)
  set.seed(1)
  s_joint <- predict(m, newdata = nd, nsim = 50)
  expect_gt(cor(rowMeans(s_re), p$est), 0.99)
  expect_lt(mean(apply(s_re, 1, sd)), mean(apply(s_joint, 1, sd)))

  expect_error(predict(m, newdata = nd, nsim = 2, sample_fe = NA), "sample_fe")
  m_fe <- sdmTMB(density ~ depth_scaled, data = pcod_2011,
    family = tweedie(link = "log"), spatial = "off")
  expect_error(
    predict(m_fe, newdata = nd, nsim = 2, sample_fe = FALSE),
    "requires a model with random effects"
  )
})

test_that("spread_sims() uses each field's own range and SD", {
  skip_on_cran()
  set.seed(3)
  d <- data.frame(year = rep(1:5, each = 200), X = runif(1000), Y = runif(1000),
    a = rnorm(1000), b = rnorm(1000))
  mesh <- make_mesh(d, c("X", "Y"), cutoff = 0.1)
  s <- simulate_new(~1, data = d, mesh = mesh, time = "year", range = c(0.8, 0.25),
    sigma_O = 0.6, sigma_E = 0.4, phi = 0.1, B = 0.2, seed = 2)
  d$y <- s$observed
  mle <- function(fit, term) {
    td <- tidy(fit, "ran_pars")
    td$estimate[td$term == term]
  }
  fit <- sdmTMB(y ~ 1, data = d, mesh = mesh, time = "year", share_range = FALSE)
  set.seed(1)
  x <- spread_sims(fit, nsim = 1000)
  expect_equal(c(median(x$range), median(x$range_spatiotemporal)),
    mle(fit, "range"), tolerance = 0.1)
  expect_equal(median(x$sigma_O), mle(fit, "sigma_O"), tolerance = 0.1)
  expect_equal(median(x$sigma_E), mle(fit, "sigma_E"), tolerance = 0.1)
  expect_false(any(grepl("ln_kappa", names(x))))

  d$y <- d$y + d$a * sin(5 * d$X) / 2 + d$b * cos(5 * d$Y)
  fit <- sdmTMB(y ~ 1, data = d, mesh = mesh, spatial_varying = ~ 0 + a + b)
  set.seed(1)
  x <- spread_sims(fit, nsim = 1000)
  expect_equal(c(median(x$sigma_Z_a), median(x$sigma_Z_b)), mle(fit, "sigma_Z"),
    tolerance = 0.1)
  expect_false(any(grepl("ln_tau", names(x))))

  # one SD shared by all coefficients isn't named after the first
  fit <- update(fit, control = sdmTMBcontrol(map = list(ln_tau_Z = factor(c(1, 1)))))
  x <- spread_sims(fit, nsim = 2)
  expect_equal(grep("sigma_Z", names(x), value = TRUE), "sigma_Z")
})

test_that("spread_sims() keeps fixed effects integrated out by `profile`", {
  skip_on_cran()
  m <- sdmTMB(density ~ depth_scaled, data = pcod_2011, mesh = pcod_mesh_2011,
    family = tweedie(), control = sdmTMBcontrol(profile = "b_j"))
  set.seed(1)
  x <- spread_sims(m, nsim = 2000)
  expect_equal(unname(sapply(x[c("X.Intercept.", "depth_scaled")], sd)),
    tidy(m)$std.error, tolerance = 0.1)
})
