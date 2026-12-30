# library(glmmTMB)
# library(sdmTMB)
# library(lme4)
# test_that("RE group factor levels are properly checked.", {
#   expect_error(check_valid_factor_levels(c(1, 2, 3), "test"))
#   expect_error(check_valid_factor_levels(c("A", "B")))
#   x <- factor(c("a", "b", "c"))
#   expect_true(check_valid_factor_levels(x))
#   x <- x[-1]
#   expect_error(check_valid_factor_levels(x, "test"))
# })

test_that("predict() handles NA values in response column of newdata", {
  skip_on_cran()

  set.seed(42)
  n <- 120
  d <- data.frame(
    cpue = ifelse(stats::runif(n) < 0.4, 0, exp(stats::rnorm(n))),
    x = stats::rnorm(n),
    g = factor(sample(letters[1:6], n, replace = TRUE))
  )
  fit <- sdmTMB(
    cpue ~ x + (1 | g),
    data = d,
    spatial = "off",
    family = delta_lognormal(),
    silent = TRUE
  )

  nd <- d
  nd$cpue[1] <- NA_real_
  p_with_response <- predict(fit, newdata = nd)
  p_without_response <- predict(fit, newdata = nd[, setdiff(names(nd), "cpue"), drop = FALSE])

  expect_equal(p_with_response$est1, p_without_response$est1, tolerance = 1e-10)
  expect_equal(p_with_response$est2, p_without_response$est2, tolerance = 1e-10)
})

test_that("Model with random intercepts fits appropriately.", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  skip_if_not_installed("lme4")
  # Classic lme4 random effects model
  data("sleepstudy", package="lme4")
  lmer_fit <- lme4::lmer(Reaction ~ Days + (Days | Subject), sleepstudy, REML = FALSE)
  glmmTMB_fit <- glmmTMB::glmmTMB(Reaction ~ Days + (Days | Subject), sleepstudy, REML = FALSE)
  # Same model in sdmTMB
  sdmTMB_fit <- sdmTMB(Reaction ~ Days + (Days | Subject), sleepstudy, spatial="off")

  # with smoothers! (was broken)
  sdmTMB_fit_smooth <- sdmTMB(Reaction ~ s(Days) + (Days | Subject), sleepstudy, spatial="off")

  # demo MVN draws:
  if (FALSE) {
    object <- sdmTMB_fit
    n_sims <- 200
    tmb_sd <- object$sd_report
    set.seed(1)
    samps <- rmvnorm_prec(object$tmb_obj$env$last.par.best, tmb_sd, n_sims)
    pars <- c(tmb_sd$par.fixed, tmb_sd$par.random)
    pn <- names(pars)
    samps[1:20,1:3]
    b_j <- which(pn == "b_j")[2]
    re_b_pars <- which(pn == "re_b_pars") # intercepts followed by random slopes here...
    re <- samps[re_b_pars, ]
    intercepts <- re[1:18,]
    slopes <- re[19:36,]
    b <- samps[b_j,,drop=FALSE]
    out <- matrix(nrow = nrow(slopes), ncol = ncol(slopes))
    for (i in 1:ncol(slopes)) {
      out[,i] <- b[,i] + slopes[,i]
    }
    med <- apply(out, 1, quantile, probs = 0.50)
    lwr <- apply(out, 1, quantile, probs = 0.05)
    upr <- apply(out, 1, quantile, probs = 0.95)
    plot(med, 1:18, xlim = range(c(lwr, upr)))
    segments(lwr, 1:18, upr, 1:18)
  }

  ps1 <- predict(sdmTMB_fit_smooth)
  ps2 <- predict(sdmTMB_fit_smooth, newdata = sleepstudy)
  expect_equal(ps1$est, ps2$est, tolerance = 1e-4)

  p0 <- predict(sdmTMB_fit, newdata = NULL)
  p1 <- predict(lmer_fit, newdata = sleepstudy)
  p2 <- predict(sdmTMB_fit, newdata = sleepstudy)
  expect_equal(as.numeric(p1), p2$est, tolerance = 1e-4)
  expect_equal(p0$est, p2$est, tolerance = 1e-4)

  # fixed effect only prediction:
  p0 <- predict(glmmTMB_fit, re.form = NA)
  p1 <- predict(sdmTMB_fit, re_form_iid = NA)
  expect_equal(p0, p1$est, tolerance = 1e-4)

  # missing factor level:
  ndtest <- sleepstudy
  ndtest <- ndtest[ndtest$Subject != "308", ]
  p1 <- predict(lmer_fit, newdata = ndtest)
  p2 <- predict(sdmTMB_fit, newdata = ndtest)
  expect_equal(as.numeric(p1), p2$est, tolerance = 1e-4)

  # levels themselves missing:
  ndtest <- sleepstudy
  ndtest <- ndtest[ndtest$Subject == "308", ]
  ndtest$Subject <- factor(as.character(ndtest$Subject))
  p1 <- predict(lmer_fit, newdata = ndtest)
  p2 <- predict(sdmTMB_fit, newdata = ndtest)
  expect_equal(as.numeric(p1), p2$est, tolerance = 1e-4)

  # Check fixed effects are identical
  expect_equal(lme4::fixef(lmer_fit)[1], coef(sdmTMB_fit)[1])
  expect_equal(lme4::fixef(lmer_fit)[2], coef(sdmTMB_fit)[2])
  # Check likelihood / AIC identical
  expect_equal(AIC(lmer_fit), AIC(sdmTMB_fit))
  # Check variances and covariance of REs is equal
  REs <- sdmTMB_fit$sd_report$value[grep("cov_pars", names(sdmTMB_fit$sd_report$value))]
  expect_equal(as.numeric(attr(summary(lmer_fit)$varcor[[1]], "stddev")),
               as.numeric(exp(REs[c(1,3)])), tolerance = 1.0e-4)
  expect_equal(as.numeric(attr(summary(lmer_fit)$varcor[[1]], "correlation")[1,2]),
               as.numeric(REs[2])/sqrt(1+as.numeric(REs[2])^2), tolerance = 1.0e-4)

  # Check that ranef() returns the same thing
  expect_equal(mean(diag(cor(ranef(sdmTMB_fit)[[1]]$Subject, ranef(lmer_fit)$Subject))), 1)

  # verify model with no random int works
  sdmTMB_fit <- sdmTMB(Reaction ~ Days + (-1 + Days | Subject), sleepstudy, spatial="off")
  lmer_fit <- lme4::lmer(Reaction ~ Days + (-1 + Days | Subject), sleepstudy, REML = FALSE)
  expect_equal(fixef(lmer_fit)[1], coef(sdmTMB_fit)[1])
  expect_equal(fixef(lmer_fit)[2], coef(sdmTMB_fit)[2])
  REs <- sdmTMB_fit$sd_report$value[grep("cov_pars", names(sdmTMB_fit$sd_report$value))]
  expect_equal(as.numeric(attr(summary(lmer_fit)$varcor[[1]], "stddev"))[1],
               as.numeric(exp(REs[c(1)])), tolerance = 1.0e-4)

  # add a new level and verify multiple groups works
  data("sleepstudy", package="lme4")
  sleepstudy$age <- as.factor(rep(letters[1:5],36))
  set.seed(1)
  devs <- rnorm(5,0,1)
  sleepstudy$Reaction <- sleepstudy$Reaction + devs[rep(1:5,36)] + rnorm(nrow(sleepstudy),0,0.03)

  sdmTMB_fit <- sdmTMB(Reaction ~ Days + (1 + Days | Subject) + (1 | age), sleepstudy, spatial="off")
  # glmmtmb_fit <- glmmTMB::glmmTMB(Reaction ~ Days + (Days | Subject) + (1|age), sleepstudy, REML = FALSE)

  x <- capture.output(sdmTMB_fit)
  expect_true(any(grepl("Corr", x)))
  expect_true(any(grepl("Std.Dev.", x)))
  expect_true(any(grepl("Variance", x)))
  expect_true(any(grepl("565.71", x)))
  expect_true(any(grepl("0.08", x)))

  # library(sdmTMB)
  # data("sleepstudy", package="lme4")
  # sleepstudy$age <- as.factor(rep(letters[1:5],36))
  # set.seed(1)
  # devs <- rnorm(5,0,1)
  # sleepstudy$Reaction <- sleepstudy$Reaction + devs[rep(1:5,36)] + rnorm(nrow(sleepstudy),0,0.03)
  #
  # # random slopes and intercepts by subject
  # sdmTMB_fit <- sdmTMB(Reaction ~ Days + (Days | Subject) + (1 | age), sleepstudy, spatial="off")
  # sdmTMB_fit
  #
  # # random intercepts only by subject
  # sdmTMB_fit <- sdmTMB(Reaction ~ Days + (1 | Subject) + (1 | age), sleepstudy, spatial="off")
  # sdmTMB_fit
  #
  # # random slopes only by subject
  # sdmTMB_fit <- sdmTMB(Reaction ~ Days + (0 + Days | Subject) + (1 | age), sleepstudy, spatial="off")
  # sdmTMB_fit

  # sdmTMB_fit <- sdmTMB(Reaction ~ Days + (1 | Subject) + (1 | age), sleepstudy, spatial="off")
  # glmmtmb_fit <- glmmTMB::glmmTMB(Reaction ~ Days + (1 | Subject) + (1 | age), sleepstudy)
  # summary(glmmtmb_fit)
  # sdmTMB_fit


  sdmTMB_fit <- sdmTMB(Reaction ~ Days + (1 + Days | Subject) + (1 | age), sleepstudy, spatial="off")
  glmmtmb_fit <- glmmTMB::glmmTMB(Reaction ~ Days + (Days | Subject) + (1|age), sleepstudy, REML = FALSE)

  expect_equal(glmmTMB::fixef(glmmTMB_fit)$cond[1], coef(sdmTMB_fit)[1], tolerance = 1e-2)
  expect_equal(glmmTMB::fixef(glmmTMB_fit)$cond[2], coef(sdmTMB_fit)[2], tolerance = 1e-2)
  REs <- sdmTMB_fit$sd_report$value[grep("cov_pars", names(sdmTMB_fit$sd_report$value))]
  expect_equal(as.numeric(attr(summary(glmmTMB_fit)$varcor$cond$Subject, 'stddev')),
               as.numeric(exp(REs[c(1,3)])), tolerance = 1.0e-3)

  # Check uncorrelated random intercept and slope
  sdmTMB_fit <- sdmTMB(Reaction ~ Days + (1 + Days || Subject) + (1 | age), sleepstudy, spatial="off")
  expect_equal(tidy(sdmTMB_fit, "ran_vcov")$est[[1]][2,1], NA_real_)

  # Add in spatial field
  set.seed(1)
  x <- stats::runif(500, -1, 1)
  y <- stats::runif(500, -1, 1)
  loc <- data.frame(x = x, y = y)
  spde <- make_mesh(loc, c("x", "y"), n_knots = 50, type = "kmeans")

  s <- sdmTMB_simulate(
    ~1,
    data = loc,
    mesh = spde,
    range = 1.4,
    phi = 0.1,
    sigma_O = 0.2,
    seed = 1,
    B = 0
  )

  g <- rep(gl(30, 10), 999)
  set.seed(134)
  RE_vals <- rnorm(30, 0, 0.4)
  h <- rep(gl(40, 10), 999)
  set.seed(1283)
  RE_vals2 <- rnorm(40, 0, 0.2)
  s$g <- g[seq_len(nrow(s))]
  s$h <- h[seq_len(nrow(s))]
  s$observed <- s$observed + RE_vals[s$g] + RE_vals2[s$h]

  # ignore RE:
  m1 <- sdmTMB(data = s, formula = observed ~ 1, mesh = spde)
  #tidy(m1, "fixed", conf.int = TRUE)
  .t1 <- tidy(m1, "ran_pars", conf.int = TRUE)

  # with RE:
  m <- sdmTMB(
     data = s, time = NULL,
     formula = observed ~ 1 + (1 | g) + (1 | h), mesh = spde
  )
  #tidy(m, "fixed", conf.int = TRUE)
  .t <- tidy(m, "ran_pars", conf.int = TRUE)
  #print(m)

  expect_gt(.t1$estimate[.t1$term == "phi"], .t$estimate[.t$term == "phi"])
  expect_gt(.t1$estimate[.t1$term == "sigma_O"], .t$estimate[.t$term == "sigma_O"])
  expect_equal(nrow(.t1), 3)
  expect_equal(nrow(.t), 5)

  b <- as.list(m$sd_report, "Estimate")
  # a recovery-quality check rather than exact values, which depend on the
  # simulated draw
  .cor <- cor(c(RE_vals, RE_vals2), b$re_b_pars)
  expect_gt(c(.cor), 0.8)
#
#   p <- predict(m)
#   p.nd <- predict(m, newdata = s)
#   # newdata is not the same as fitted data:
#   p.nd2 <- predict(m, newdata = s[1:3, , drop = FALSE])

#   expect_equal(p.nd2$est[1:3], p$est[1:3], tolerance = 1e-4)
#   expect_equal(p.nd2$est_non_rf[1:3], p$est_non_rf[1:3], tolerance = 1e-4)
#   expect_equal(p.nd2$est[1:3], p.nd$est[1:3], tolerance = 1e-9)
#   expect_equal(p$est, p.nd$est, tolerance = 1e-4)
#   expect_equal(p$est_rf, p.nd$est_rf, tolerance = 1e-4)
#   expect_equal(p$est_non_rf, p.nd$est_non_rf, tolerance = 1e-4)
#
#   # prediction with missing level in `newdata` works:
#   s_drop <- s[s$g != 1, , drop = FALSE]
#   p.nd <- predict(m, newdata = s_drop)
#   p <- p[s$g != 1, , drop = FALSE]
#   expect_equal(p$est, p.nd$est, tolerance = 1e-4)
#
#   # prediction without random intercepts included:
#   p.nd.null <- predict(m, newdata = s, re_form_iid = NULL)
#   p.nd.na <- predict(m, newdata = s, re_form_iid = NA)
#   p.nd.0 <- predict(m, newdata = s, re_form_iid = ~0)
#   expect_identical(p.nd.na, p.nd.0)
#   expect_false(identical(p.nd.null$est, p.nd.0$est))
#
  # random ints match glmmTMB exactly:
  m <- sdmTMB(
    data = s,
    formula = observed ~ 1 + (1 | g) + (1 | h), mesh = spde, spatial = "off"
  )
  .t <- tidy(m, "ran_pars")
  m.glmmTMB <- glmmTMB::glmmTMB(
    data = s,
    formula = observed ~ 1 + (1 | g) + (1 | h)
  )
  # .v <- glmmTMB::VarCorr(m.glmmTMB)
  # expect_equal(.t$estimate[.t$term == "sigma_G"][1],
  #   sqrt(as.numeric(.v$cond$g)),
  #   tolerance = 1e-5
  # )
  # expect_equal(.t$estimate[.t$term == "sigma_G"][2],
  #   sqrt(as.numeric(.v$cond$h)),
  #   tolerance = 1e-5
  # )

  sdmTMB_re <- as.list(m$sd_report, "Estimate")
  glmmTMB_re <- glmmTMB::ranef(m.glmmTMB)$cond
  expect_equal(c(glmmTMB_re$g$`(Intercept)`, glmmTMB_re$h$`(Intercept)`),
    sdmTMB_re$re_b_pars[,1],
    tolerance = 1e-5
  )
#
  # predicting with new levels uses population-level predictions:
  m <- sdmTMB(data = s, formula = observed ~ 1 + (1 | g), spatial = "off")
  nd <- data.frame(g = factor(c(800)), observed = 1)
  expect_warning(
    p_warn <- predict(m, newdata = nd),
    regexp = "Found new levels"
  )
  p_silent <- predict(m, newdata = nd, allow_new_levels = TRUE)
  expect_equal(p_warn$est, p_silent$est)
  expect_equal(p_silent$est, as.numeric(coef(m)))
  expect_error(
    predict(m, newdata = nd, allow_new_levels = FALSE),
    regexp = "Found new levels"
  )
  expect_no_warning(predict(m, newdata = nd, re_form_iid = NA,
    allow_new_levels = FALSE))
  expect_error(predict(m, newdata = nd, allow_new_levels = NA),
    regexp = "must be")

  # predicting with missing factors works with the right re_form_iid
  m <- sdmTMB(data = s, formula = observed ~ 1 + (1 | g), spatial = "off")
  nd <- s[, !names(s) %in% "g", drop = FALSE]
  p1 <- predict(m, newdata = nd, re_form_iid = ~0)
  p2 <- predict(m, newdata = nd, re_form_iid = NA)
  # and this fails when not correct
  expect_error(predict(m, newdata = nd), regexp = "missing from `newdata`")
})

test_that("New random effect levels are zeroed per grouping term", {
  set.seed(1)
  d <- data.frame(g = factor(rep(1:20, each = 10)), h = factor(rep(1:5, 40)))
  d$y <- c(-1, -0.5, 0, 0.5, 1)[d$h] + rnorm(20, 0, 0.5)[d$g] +
    rnorm(200, 0, 0.1)
  m <- sdmTMB(y ~ 1 + (1 | g) + (1 | h), data = d, spatial = "off")
  nd <- data.frame(g = factor("new"), h = factor(c("1", "5")))
  p <- predict(m, newdata = nd, allow_new_levels = TRUE)
  b <- m$parlist$re_b_pars[, 1]
  # a new `g` keeps the fitted `h` effects:
  expect_equal(p$est, as.numeric(coef(m)) + b[20 + c(1, 5)], tolerance = 1e-6)
})

test_that("New random effect levels can be sampled in draws", {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(g = factor(rep(1:40, each = 15)), x = rnorm(600))
  b <- matrix(rnorm(80), ncol = 2) %*% chol(matrix(c(0.36, 0.12, 0.12, 0.16), 2))
  d$y <- 1 + 0.5 * d$x + b[d$g, 1] + b[d$g, 2] * d$x + rnorm(600, 0, 0.2)
  m <- sdmTMB(y ~ x + (1 | g), data = d, spatial = "off")
  sigma <- exp(m$parlist$re_cov_pars[1, 1])

  nd <- data.frame(x = 0, g = factor(c("1", "new", "new", "new2")))
  set.seed(2)
  p <- predict(m, newdata = nd, nsim = 2000, allow_new_levels = "sample",
    sample_fe = FALSE)
  # rows sharing a new level share each draw:
  expect_identical(p[2, ], p[3, ])
  expect_equal(sd(p[2, ]), sigma, tolerance = 0.06)
  expect_equal(sd(p[4, ]), sigma, tolerance = 0.06)
  expect_lt(abs(cor(p[2, ], p[4, ])), 0.1)
  # fitted levels keep their draws:
  set.seed(2)
  p_fit <- predict(m, newdata = nd[1, , drop = FALSE], nsim = 2000,
    sample_fe = FALSE)
  expect_identical(p_fit[1, ], p[1, ])

  expect_error(predict(m, newdata = nd, allow_new_levels = "sample"),
    regexp = "requires draws")
  expect_error(predict(m, newdata = nd, allow_new_levels = "sample",
    nsim = 2, se_fit = TRUE), regexp = "requires draws")
})

test_that("Sampled new levels take the estimated correlated slope covariance", {
  skip_on_cran()
  skip_on_ci()
  set.seed(1)
  d <- data.frame(g = factor(rep(1:40, each = 15)), x = rnorm(600))
  b <- matrix(rnorm(80), ncol = 2) %*% chol(matrix(c(0.36, 0.12, 0.12, 0.16), 2))
  d$y <- 1 + 0.5 * d$x + b[d$g, 1] + b[d$g, 2] * d$x + rnorm(600, 0, 0.2)
  nd <- data.frame(x = c(0, 1), g = factor("new"))
  m <- sdmTMB(y ~ x + (1 + x | g), data = d, spatial = "off")
  # expected values from tidy(), separate from the sampling code:
  ran_pars <- tidy(m, "ran_pars")
  sds <- ran_pars$estimate[match(c("sd__(Intercept)", "sd__x"), ran_pars$term)]
  rho <- tidy(m, "ran_vcov")$est[[1]][2, 1]
  set.seed(3)
  p <- predict(m, newdata = nd, nsim = 1000, allow_new_levels = "sample", sample_fe = FALSE)
  draws <- cbind(p[1, ], p[2, ] - p[1, ])
  expect_equal(apply(draws, 2, sd), sds, tolerance = 0.1)
  expect_equal(cor(draws)[2, 1], rho, tolerance = 0.1)
})

test_that("Sampled new levels take each delta component's random effect SD", {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(g = factor(rep(1:40, each = 25)))
  b1 <- rnorm(40, 0, 0.3)
  b2 <- rnorm(40, 0, 1.2)
  d$y <- rbinom(1000, 1, plogis(0.5 + b1[d$g])) * rlnorm(1000, 1 + b2[d$g], 0.2)
  nd <- data.frame(g = factor("new"))
  m <- sdmTMB(
    y ~ 1 + (1 | g),
    data = d,
    family = delta_lognormal(),
    spatial = "off"
  )
  sds <- exp(m$parlist$re_cov_pars[1, ])
  expect_gt(sds[2], 2 * sds[1]) # a mix-up of the components would be caught
  set.seed(2)
  p <- lapply(1:2, function(i) {
    predict(
      m,
      newdata = nd,
      nsim = 500,
      allow_new_levels = "sample",
      sample_fe = FALSE,
      model = i
    )
  })
  expect_equal(sd(p[[1]]), sds[1], tolerance = 0.1)
  expect_equal(sd(p[[2]]), sds[2], tolerance = 0.1)
})

test_that("Grouping columns that were not factors in fitting keep their levels", {
  skip_on_cran()
  skip_on_ci()
  set.seed(1)
  # numeric and alphabetical order differ, and each new level sorts among the
  # fitted ones, so a misaligned level would pick up another level's effect:
  ints <- c(2L, 9L, 10L, 30L)
  chrs <- c("b", "A", "c", "D")
  d <- data.frame(g_int = rep(ints, each = 25), g_chr = rep(chrs, each = 25))
  d$y <- rep(c(-1, 1, -2, 2), each = 25) + rnorm(100, 0, 0.1)
  groups <- list(g_int = list(fit = as.character(ints), new = "5"),
    g_chr = list(fit = chrs, new = "Bb"))
  for (g in names(groups)) {
    m <- sdmTMB(stats::as.formula(paste0("y ~ 1 + (1 | ", g, ")")), data = d)
    est_fit <- predict(m)$est[seq(1, 100, by = 25)]
    expect_gt(max(abs(diff(est_fit))), 1) # the fitted effects differ

    nd_fit <- stats::setNames(data.frame(factor(groups[[g]]$fit)), g)
    expect_equal(predict(m, newdata = nd_fit)$est, est_fit, tolerance = 1e-6)

    vals <- c(groups[[g]]$new, groups[[g]]$fit)
    nd <- stats::setNames(data.frame(factor(vals)), g)
    expect_equal(predict(m, newdata = nd, allow_new_levels = TRUE)$est,
      c(as.numeric(coef(m)), est_fit), tolerance = 1e-6)

    set.seed(2)
    p_fit <- predict(m, newdata = nd_fit, nsim = 500, sample_fe = FALSE)
    set.seed(2)
    p <- predict(m, newdata = nd, nsim = 500, allow_new_levels = "sample",
      sample_fe = FALSE)
    expect_equal(as.numeric(p[-1, ]), as.numeric(p_fit))
    expect_equal(sd(p[1, ]), exp(m$parlist$re_cov_pars[1, 1]), tolerance = 0.1)
  }
  expect_error(predict(m, newdata = d), regexp = "not a factor")
})

test_that("Sampled new levels work for delta models and repeated groups", {
  skip_on_cran()
  d <- pcod_2011
  d$fyear <- as.factor(d$year)
  m <- sdmTMB(density ~ 1 + (1 | fyear), data = d, family = delta_gamma(),
    spatial = "off")
  nd <- data.frame(fyear = factor(c("2099", "2011")))
  p <- predict(m, newdata = nd, nsim = 50, allow_new_levels = "sample",
    type = "response")
  expect_equal(dim(p), c(2L, 50L))
  expect_true(all(is.finite(p) & p > 0))

  skip_if_not_installed("lme4")
  data("sleepstudy", package = "lme4")
  fit <- sdmTMB(Reaction ~ Days + (1 | Subject) + (0 + Days | Subject),
    sleepstudy, spatial = "off", silent = TRUE)
  sds <- exp(fit$parlist$re_cov_pars[1:2, 1])
  nd <- data.frame(Days = c(0, 10), Subject = factor("new"))
  set.seed(1)
  p <- predict(fit, newdata = nd, nsim = 1000, allow_new_levels = "sample",
    sample_fe = FALSE)
  expect_equal(c(sd(p[1, ]), sd(p[2, ] - p[1, ]) / 10), sds, tolerance = 0.06)
})

test_that("Interleaved random-effect groups retain covariance parameter order", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  skip_if_not_installed("lme4")

  data("sleepstudy", package = "lme4")
  sleepstudy$age <- factor(rep(letters[1:5], 36))
  set.seed(1)
  devs <- stats::rnorm(5)
  sleepstudy$Reaction <- sleepstudy$Reaction +
    devs[rep(seq_along(devs), 36)] + stats::rnorm(nrow(sleepstudy), 0, 0.03)

  form <- Reaction ~ Days + (1 | Subject) + (1 | age) + (0 + Days | Subject)
  fit <- sdmTMB(form, sleepstudy, spatial = "off", silent = TRUE)
  fit_glmmTMB <- glmmTMB::glmmTMB(form, sleepstudy, REML = FALSE)

  vc <- tidy(fit, "ran_vcov")$est
  subject <- vc[["Model 1 Group Subject"]]
  age <- vc[["Model 1 Group age"]]
  vc_glmmTMB <- glmmTMB::VarCorr(fit_glmmTMB)$cond
  subject_glmmTMB <- vc_glmmTMB[grepl("^Subject", names(vc_glmmTMB))]

  expect_equal(dim(subject), c(2L, 2L))
  expect_true(all(is.na(subject[row(subject) != col(subject)])))
  expect_equal(
    diag(subject),
    unname(vapply(
      subject_glmmTMB,
      function(x) unname(attr(x, "stddev")),
      numeric(1)
    )),
    tolerance = 1e-3
  )
  expect_equal(age[1, 1], unname(attr(vc_glmmTMB$age, "stddev")), tolerance = 1e-3)

  ran_pars <- tidy(fit, "ran_pars")
  subject_terms <- ran_pars$term[
    !is.na(ran_pars$group_name) & ran_pars$group_name == "Subject"
  ]
  expect_equal(subject_terms, c("sd__(Intercept)", "sd__Days"))

  printed_matrix <- print_int_slope_re(fit)
  expect_equal(unname(printed_matrix[, "Groups"]), c("Subject", "", "age"))
  expect_equal(unname(printed_matrix[, "Name"]), c("(Intercept)", "Days", "(Intercept)"))
  expect_equal(unname(printed_matrix[, "Std.Dev."]), mround(c(diag(subject), age[1, 1]), 2))
  expect_equal(unname(printed_matrix[, "Corr"]), c("", "NA", ""))

  printed <- capture.output(print(fit))
  table_start <- grep("^ Groups", printed)
  table_rows <- printed[table_start + seq_len(nrow(printed_matrix))]
  expect_match(table_rows[1], "Subject.*\\(Intercept\\)")
  expect_match(table_rows[2], "Days.*NA")
  expect_match(table_rows[3], "age.*\\(Intercept\\)")
})

test_that("Random-slope interaction terms preserve random-effect level IDs", {
  skip_on_cran()
  skip_if_not_installed("lme4")

  data("sleepstudy", package = "lme4")
  sleepstudy$a <- sleepstudy$Days
  sleepstudy$b <- sleepstudy$Days + 1
  levels(sleepstudy$Subject)[1] <- "subject:308"

  fit <- sdmTMB(
    Reaction ~ Days + (1 + a:b | Subject),
    sleepstudy,
    spatial = "off",
    silent = TRUE
  )
  re <- tidy(fit, "ran_vals")

  expect_setequal(unique(re$level_ids), levels(sleepstudy$Subject))
  expect_true("a:b" %in% re$term)
})

test_that("Tidy reports correlations for multivariate random-effect blocks", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")

  set.seed(42)
  n_group <- 40L
  n_rep <- 12L
  d <- data.frame(g = factor(rep(seq_len(n_group), each = n_rep)))
  d$a <- stats::rnorm(nrow(d))
  d$b <- stats::rnorm(nrow(d))
  d$c <- stats::rnorm(nrow(d))
  sigma <- matrix(c(
    1, 0.25, -0.2, 0.15,
    0.25, 0.7, 0.1, -0.1,
    -0.2, 0.1, 0.8, 0.2,
    0.15, -0.1, 0.2, 0.6
  ), 4, 4)
  u <- matrix(stats::rnorm(n_group * 4L), n_group, 4L) %*% chol(sigma)
  group_index <- as.integer(d$g)
  d$y <- 1 + 0.4 * d$a - 0.3 * d$b + 0.2 * d$c +
    u[group_index, 1] + u[group_index, 2] * d$a +
    u[group_index, 3] * d$b + u[group_index, 4] * d$c +
    stats::rnorm(nrow(d), sd = 0.5)

  formulas <- list(
    y ~ a + (1 + a | g),
    y ~ a + b + (1 + a + b | g),
    y ~ a + b + c + (1 + a + b + c | g)
  )
  for (form in formulas) {
    fit <- sdmTMB(form, d, spatial = "off", silent = TRUE)
    fit_glmmTMB <- glmmTMB::glmmTMB(form, d, REML = FALSE)
    vc <- tidy(fit, "ran_vcov", conf.int = TRUE)
    correlation_glmmTMB <- attr(glmmTMB::VarCorr(fit_glmmTMB)$cond$g, "correlation")

    expect_equal(
      vc$est[[1]][lower.tri(vc$est[[1]])],
      correlation_glmmTMB[lower.tri(correlation_glmmTMB)],
      tolerance = 1e-3
    )
    if (nrow(correlation_glmmTMB) == 2L) {
      re_indx <- grep("re_cov_pars", names(fit$sd_report$value), fixed = TRUE)
      theta <- fit$sd_report$value[re_indx][2]
      theta_se <- fit$sd_report$sd[re_indx][2]
      crit <- stats::qnorm(0.975)
      transform_cor <- function(x) x / sqrt(1 + x^2)
      expect_equal(vc$lo[[1]][2, 1], unname(transform_cor(theta - crit * theta_se)))
      expect_equal(vc$hi[[1]][2, 1], unname(transform_cor(theta + crit * theta_se)))

      fit_zero <- fit
      fit_zero$sd_report$value[re_indx[2]] <- 0
      vc_zero <- tidy(fit_zero, "ran_vcov", conf.int = FALSE)
      expect_equal(vc_zero$est[[1]][2, 1], 0)
      expect_no_error(print_int_slope_re(fit_zero))
    } else {
      expect_true(all(is.na(vc$lo[[1]][lower.tri(vc$lo[[1]])])))
      expect_true(all(is.na(vc$hi[[1]][lower.tri(vc$hi[[1]])])))
    }

    printed_matrix <- print_int_slope_re(fit)
    expected_correlations <- c("", vapply(2:nrow(correlation_glmmTMB), function(i) {
      paste(mround(correlation_glmmTMB[i, seq_len(i - 1L)], 2), collapse = " ")
    }, character(1)))
    expect_equal(unname(printed_matrix[, "Name"]), colnames(correlation_glmmTMB))
    expect_equal(unname(printed_matrix[, "Corr"]), expected_correlations)

    printed <- capture.output(print(fit))
    table_start <- grep("^ Groups", printed)
    table_rows <- printed[table_start + seq_len(nrow(printed_matrix))]
    for (i in seq_len(nrow(printed_matrix))) {
      expect_true(grepl(printed_matrix[i, "Name"], table_rows[i], fixed = TRUE))
      if (nzchar(expected_correlations[i])) {
        expect_true(grepl(expected_correlations[i], table_rows[i], fixed = TRUE))
      }
    }
  }
})

test_that("Random intercepts and cross validation play nicely", {
  skip_on_cran()
  set.seed(1)
  x <- stats::runif(500, -1, 1)
  y <- stats::runif(500, -1, 1)
  loc <- data.frame(x = x, y = y)
  spde <- make_mesh(loc, c("x", "y"), n_knots = 50, type = "kmeans")
  s <- sdmTMB_simulate(
    ~1,
    data = loc,
    mesh = spde,
    range = 1.4,
    phi = 0.1,
    sigma_O = 0,
    seed = 1,
    B = 0
  )
  g <- rep(gl(3, 10), 999)
  RE_vals <- rnorm(3, 0, 0.4)
  s$g <- g[seq_len(nrow(s))]
  s$observed <- s$observed + RE_vals[s$g]
  # one level in its own fold:
  fold_ids <- as.integer(s$g %in% c(1, 2)) + 1
  out <- sdmTMB_cv(
    observed ~ 1 + (1 | g),
    fold_ids = fold_ids, k_folds = 2L, spatial = "off", data = s, mesh = spde,
    parallel = FALSE, predictive = "mle-eb"
  )
  expect_equal(round(out$sum_loglik, 3), -51.36)
  # Because the function fits with all the data but sets the missing fold to
  # have likelihood weights of 0, the fitted model is aware of all levels and
  # the missing levels just get left at a value of 0 because the data never
  # inform the model, which is exactly what you want.
})

test_that("Tidy returns random intercepts appropriately.", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  set.seed(1)
  x <- stats::runif(500, -1, 1)
  y <- stats::runif(500, -1, 1)
  loc <- data.frame(x = x, y = y)
  spde <- make_mesh(loc, c("x", "y"), n_knots = 50, type = "kmeans")

  s <- sdmTMB_simulate(
    ~1,
    data = loc,
    mesh = spde,
    range = 1.4,
    phi = 0.1,
    sigma_O = 0.2,
    seed = 1,
    B = 0
  )

  g <- rep(gl(30, 10), 999)
  set.seed(134)
  RE_vals <- rnorm(30, 0, 0.4)
  h <- rep(gl(40, 10), 999)
  set.seed(1283)
  RE_vals2 <- rnorm(40, 0, 0.2)
  s$g <- g[seq_len(nrow(s))]
  s$h <- h[seq_len(nrow(s))]
  s$observed <- s$observed + RE_vals[s$g] + RE_vals2[s$h]

  # with RE; check against glmmTMB
  m <- sdmTMB(
    data = s, time = NULL,
    formula = observed ~ 1 + (1 | g) + (1 | h),
    mesh = spde,
    spatial = "off"
  )
  m2 <- glmmTMB::glmmTMB(
    data = s,
    formula = observed ~ 1 + (1 | g) + (1 | h)
  )
  # ranpars <- tidy(m, "ran_pars", conf.int = TRUE)
  # s2 <- as.list(m2$sdr, "Estimate")
  # expect_equal(ranpars$estimate[-1], exp(s2$theta), tolerance = 0.001)
  # s2se <- as.list(m2$sdr, "Std. Error")
  # upr <- exp(s2$theta + 2 * s2se$theta)
  # lwr <- exp(s2$theta - 2 * s2se$theta)
  # expect_equal(ranpars$conf.low[-1], lwr, tolerance = 0.01)
  # expect_equal(ranpars$conf.high[-1], upr, tolerance = 0.01)

  ranint <- tidy(m, "ran_vals", conf.int = TRUE)

  expect_equal(ranef(m2)$cond$g[[1]],
    ranint$estimate[1:30],
    tolerance = 0.01
  )
#
#   # also check that ranef returns the same thing with same names
#   expect_equal(names(ranef(m2)$cond), names(ranef(m)$cond))
#
#   # and check that they return the same values
#   expect_equal(ranef(m2)$cond$g[[1]], ranef(m)$cond$g[[1]], tolerance = 1e-5)
})
#
#
test_that("Random intercept classes in predict() are checked appropriately", {
  skip_on_cran()
  set.seed(1)

  pcod$year_f <- as.factor(pcod$year)
  pcod_yrf_as_num <- pcod_yrf_as_chr <- pcod
  pcod_yrf_as_num$year_f <- as.numeric(pcod$year)
  pcod_yrf_as_chr$year_f <- as.character(pcod$year)

  m_yrf_re <- sdmTMB(
    data = pcod,
    formula = density ~ poly(log(depth), 2) + (1 | year_f),
    family = tweedie(link = "log"),
    spatial = "off"
  )

  expect_error(
    p8 <- predict(m_yrf_re, newdata = pcod_yrf_as_num),
    regexp = "newdata"
  )

  expect_error(
    p9 <- predict(m_yrf_re, newdata = pcod_yrf_as_chr),
    regexp = "newdata"
  )

  expect_error(
    p10 <- predict(m_yrf_re, newdata = pcod_yrf_as_num, re_form = NA),
    regexp = "newdata"
  )

  p11 <- predict(m_yrf_re, newdata = pcod_yrf_as_num,  # This should work
                 re_form = NA, re_form_iid = NA)

  expect_s3_class(p11, "tbl_df")
})

test_that("Delta model works with random effects", {
  skip_on_cran()
  set.seed(1)

  data(pcod)
  pcod$year_f <- as.factor(pcod$year)

  # with single formula, the random effects should get carried through to all pieces
  m_yrf_re <- sdmTMB(
    data = pcod,
    formula = density ~ (1 | year_f),
    family = delta_gamma(),
    spatial = "off"
  )
  expect_equal(nrow(tidy(m_yrf_re, "ran_vals")), length(unique(pcod$year))*2)


  # Explicit list formulas must use the same random-effect structure.
  m_yrf_re_1 <- sdmTMB(
    data = pcod,
    formula = list(density ~ (1 | year_f), density ~ (1|year_f)),
    family = delta_gamma(),
    spatial = "off"
  )
})

test_that("issue breakpt() version of formula doesn't break random effect prediction #423", {
  d <- pcod
  d$year_f <- as.factor(pcod$year)
  # flat likelihood near the breakpoint: the max gradient is ~0.03; this test
  # checks prediction, not convergence quality
  m <- suppressWarnings(sdmTMB(
    data = d,
    formula = density ~ 0 + breakpt(depth_scaled) + (1 | year_f),
    spatial = "off",
    priors = sdmTMBpriors(
      threshold_breakpt_slope = normal(0, 1),
      threshold_breakpt_cut = normal(0, 1)
    ),
    family = tweedie(link = "log")
  ))
  nd <- data.frame(
    depth_scaled = seq(min(pcod$depth_scaled) + 0.5,
      max(pcod$depth_scaled) - 0.2,
      length.out = 100
    ),
    year = 2015L
  )
  # Works because I turn off random intercepts
  p <- predict(m,
    newdata = nd, se_fit = TRUE, re_form = NA,
    re_form_iid = NA, xy_cols = c("X", "Y")
  )
  # Throws breakpoint-related error but it's actually because I
  # don't have the random factor in newdata but trying to predict with it
  expect_error({
  p <- predict(m,
    newdata = nd, se_fit = TRUE, re_form = NA,
    xy_cols = c("X", "Y")
  )}, regexp = "year_f")
})

test_that("random slopes on poly() or scale() terms predict with the fitted basis", {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(g = factor(rep(letters[1:8], each = 40)), x = rnorm(320, 3, 2))
  b <- rnorm(8, 0, 1.5)
  d$y <- 1 + b[d$g] * (d$x - 3) + rnorm(320, 0, 0.3)
  for (f in list(y ~ 1 + (1 + scale(x) | g), y ~ 1 + (0 + poly(x, 2) | g))) {
    fit <- suppressWarnings(sdmTMB(f, data = d, spatial = "off"))
    eta <- fit$tmb_obj$report(fit$last.par.best)$eta_i[, 1]
    i <- which(d$x > 4)
    expect_equal(predict(fit)$est, eta)
    expect_equal(predict(fit, newdata = d[i, ])$est, eta[i])
    expect_equal(predict(fit, newdata = d[i[1], ])$est, eta[i[1]])
  }
})

test_that("predict() errors for NA random effect groups and new slope levels", {
  skip_on_cran()
  set.seed(1)
  d <- data.frame(g = factor(rep(letters[1:8], each = 40)),
    f = factor(rep(c("u", "v"), 160)))
  d$y <- rnorm(8)[d$g] + rnorm(320, 0, 0.3)
  fit <- sdmTMB(y ~ 1 + (1 | g), data = d, spatial = "off")
  nd <- d[1:3, ]
  nd$g[2] <- NA
  expect_error(predict(fit, newdata = nd), regexp = "Missing values")
  expect_error(predict(fit, newdata = nd, allow_new_levels = TRUE), regexp = "Missing values")
  p <- predict(fit, newdata = nd, re_form_iid = NA)
  expect_equal(p$est, rep(fixef(fit)[[1]], 3))
  # missing values in columns the model doesn't use are fine
  nd <- d[1:3, ]
  nd$f[2] <- NA
  expect_equal(predict(fit, newdata = nd)$est, predict(fit)$est[1:3])

  # fixed effects aren't subject to the random effect checks
  d$year_f <- factor(rep(2001:2004, 80))
  fit <- sdmTMB(y ~ as.numeric(as.character(year_f)) + (1 | g), data = d, spatial = "off")
  nd <- d[1, ]
  nd$year_f <- factor(2005)
  b <- fixef(fit)
  expect_equal(predict(fit, newdata = nd, re_form_iid = NA)$est, b[[1]] + b[[2]] * 2005)
  expect_equal(predict(fit, newdata = nd)$est, b[[1]] + b[[2]] * 2005 + ranef(fit)[[1]]$g["a", 1])

  # a slope covariate's new level was treated as its first level
  fit <- suppressWarnings(sdmTMB(y ~ 1 + (0 + f | g), data = d, spatial = "off"))
  nd <- d[1:3, ]
  nd$f <- factor(c("u", "v", "w"))
  expect_error(predict(fit, newdata = nd), regexp = "levels that weren't")
  nd$f <- as.character(nd$f)
  expect_error(predict(fit, newdata = nd), regexp = "levels that weren't")
  # as with a character covariate
  d$f <- as.character(d$f)
  fit <- suppressWarnings(sdmTMB(y ~ 1 + (0 + f | g), data = d, spatial = "off"))
  expect_error(predict(fit, newdata = nd), regexp = "levels that weren't")
  expect_equal(predict(fit, newdata = d[1, ])$est, predict(fit)$est[1])
})
