grouped_pcod <- function(n_groups = 3L) {
  d <- subset(pcod, year %in% c(2003, 2005, 2007))
  d <- d[seq_len(300L), ]
  d$grp <- factor(rep(letters[seq_len(n_groups)], length.out = nrow(d)))
  d
}

test_that("experimental groups is parsed", {
  d <- grouped_pcod()
  mesh <- make_mesh(d, c("X", "Y"), cutoff = 30)
  fit <- sdmTMB(
    density ~ 1,
    data = d,
    time = "year",
    mesh = mesh,
    family = tweedie(link = "log"),
    spatial = "off",
    spatiotemporal = "rw",
    do_fit = FALSE,
    experimental = list(groups = "grp")
  )
  expect_identical(fit$groups, "grp")
  expect_identical(fit$group_levels, levels(d$grp))
  expect_equal(fit$tmb_data$n_groups, nlevels(d$grp))
  expect_identical(fit$tmb_data$group_i, as.integer(d$grp) - 1L)
  expect_equal(dim(fit$tmb_params$upsilon_stg), c(mesh$mesh$n, length(unique(d$year)), 3L, 1L))
  expect_true("upsilon_stg" %in% fit$tmb_random)
  expect_false("epsilon_st" %in% fit$tmb_random)
  expect_true(all(is.na(fit$tmb_map$epsilon_st)))
  expect_false(anyNA(fit$tmb_map$ln_tau_E))
})

test_that("grouped RW parameter mapping coexists with share_range", {
  d <- grouped_pcod()
  mesh <- make_mesh(d, c("X", "Y"), cutoff = 30)
  fit_sr <- sdmTMB(
    density ~ 1,
    data = d,
    time = "year",
    mesh = mesh,
    family = tweedie(link = "log"),
    spatiotemporal = "rw",
    share_range = TRUE,
    do_fit = FALSE,
    experimental = list(groups = "grp")
  )
  fit_no_sr <- update(fit_sr, share_range = FALSE, do_fit = FALSE)
  for (f in list(fit_sr, fit_no_sr)) {
    expect_false(anyNA(f$tmb_map$ln_tau_E))
    expect_true(all(is.na(f$tmb_map$epsilon_st)))
  }
  expect_equal(nlevels(droplevels(fit_sr$tmb_map$ln_kappa)), 1L)
  expect_equal(nlevels(droplevels(fit_no_sr$tmb_map$ln_kappa)), 2L)
})

test_that("experimental groups validates input", {
  d <- pcod_2011
  d$grp <- factor(rep(c("a", "b", "c"), length.out = nrow(d)))
  d$grp_chr <- as.character(d$grp)
  d$grp_na <- d$grp
  d$grp_na[1] <- NA
  check <- function(groups, regexp, family = binomial(), spatiotemporal = "rw") {
    expect_error(
      sdmTMB(
        present ~ depth_scaled,
        data = d,
        mesh = pcod_mesh_2011,
        family = family,
        time = "year",
        spatiotemporal = spatiotemporal,
        do_fit = FALSE,
        experimental = list(groups = groups)
      ),
      regexp = regexp
    )
  }
  check(1, "single column name")
  check("missing", "must match a column")
  check("grp_chr", "must be a factor")
  check("grp_na", "cannot contain `NA` values")
  check("grp", "requires `spatiotemporal = 'rw'`", spatiotemporal = "iid")
  check("grp", "not supported for delta models", family = delta_gamma())
})

test_that("make_groups validates prediction levels against fit levels", {
  x <- factor(c("a", "b", "a"), levels = c("a", "b"))
  expect_identical(make_groups(x, prev_levels = c("a", "b")), c(0L, 1L, 0L))
  expect_error(
    make_groups(factor(c("a", "b"), levels = c("a", "b", "unused"))),
    regexp = "Extra factor levels found"
  )
  expect_error(make_groups(c("a", "b")), regexp = "not a factor")
  expect_error(
    make_groups(factor(c("a", NA), levels = c("a", "b"))),
    regexp = "cannot contain `NA` values"
  )
  # a subset of the fitted levels:
  x_missing <- factor(c("a", "a"), levels = "a")
  expect_identical(make_groups(x_missing, prev_levels = c("a", "b")), c(0L, 0L))
  x_unused <- factor(c("a", "b"), levels = c("a", "b", "unused"))
  expect_error(
    make_groups(x_unused, prev_levels = c("a", "b")),
    regexp = "Extra factor levels found"
  )
  x_reordered <- factor(c("a", "b"), levels = c("b", "a"))
  expect_identical(make_groups(x_reordered, prev_levels = c("a", "b")), c(0L, 1L))
})

test_that("one group matches an ungrouped random walk field", {
  d <- grouped_pcod(n_groups = 1L)
  mesh <- make_mesh(d, c("X", "Y"), cutoff = 30)
  fit <- sdmTMB(
    density ~ 1,
    data = d,
    time = "year",
    mesh = mesh,
    family = tweedie(link = "log"),
    spatial = "off",
    spatiotemporal = "rw",
    do_fit = FALSE
  )
  fit_g <- update(fit, experimental = list(groups = "grp"))
  par <- fit$tmb_obj$par + 0.1
  expect_equal(fit_g$tmb_obj$fn(par), fit$tmb_obj$fn(par), tolerance = 1e-8)
  expect_equal(fit_g$tmb_obj$gr(par), fit$tmb_obj$gr(par), tolerance = 1e-8)
})

test_that("grouped RW fits, predicts, and simulates", {
  skip_on_cran()

  set.seed(1)
  d <- data.frame(
    X = runif(120),
    Y = runif(120),
    year = rep(1:4, each = 30)
  )
  d$grp <- factor(rep(c("a", "b"), each = nrow(d) / 2))
  mesh <- make_mesh(d, c("X", "Y"), cutoff = 0.15)
  s <- sdmTMB_simulate(
    formula = ~1,
    data = d,
    time = "year",
    mesh = mesh,
    family = gaussian(),
    range = 0.4,
    sigma_E = 0.2,
    phi = 0.1,
    sigma_O = 0,
    spatiotemporal = "rw",
    seed = 1,
    B = 0
  )
  s$grp <- d$grp

  fit <- sdmTMB(
    observed ~ 1,
    data = s,
    time = "year",
    mesh = mesh,
    family = gaussian(),
    spatiotemporal = "rw",
    extra_time = 5L,
    experimental = list(groups = "grp")
  )
  expect_s3_class(fit, "sdmTMB")
  expect_true("sigma_E" %in% tidy(fit, "ran_pars")$term)
  expect_equal(attr(logLik(fit), "df"), length(fit$model$par))

  p_null <- predict(fit)
  p_data <- predict(fit, newdata = s)
  expect_equal(p_null$est, p_data$est, tolerance = 1e-6)
  expect_equal(p_null$est_rf, p_data$est_rf, tolerance = 1e-6)
  expect_equal(p_null$epsilon_st, p_data$epsilon_st, tolerance = 1e-6)

  nd_missing_group <- s
  nd_missing_group$grp <- NULL
  expect_error(predict(fit, newdata = nd_missing_group), regexp = "Missing column `grp`")

  nd_extra_level <- s
  nd_extra_level$grp <- factor(nd_extra_level$grp, levels = c(levels(s$grp), "c"))
  expect_error(predict(fit, newdata = nd_extra_level), regexp = "Extra factor levels found")

  nd_reordered_levels <- s
  nd_reordered_levels$grp <- factor(s$grp, levels = rev(levels(s$grp)))
  p_reordered_levels <- predict(fit, newdata = nd_reordered_levels)
  expect_equal(p_reordered_levels$est, p_data$est, tolerance = 1e-6)

  nd_subset <- droplevels(subset(s, grp == "a"))
  p_subset <- predict(fit, newdata = nd_subset)
  expect_equal(p_subset$est, p_data$est[s$grp == "a"], tolerance = 1e-6)

  # Same locations, different groups, differ by their group fields:
  nd_grp_a <- head(nd_subset, 5L)
  nd_grp_b <- nd_grp_a
  nd_grp_b$grp <- factor("b", levels = levels(s$grp))
  p_grp_a <- predict(fit, newdata = nd_grp_a)
  p_grp_b <- predict(fit, newdata = nd_grp_b)
  expect_equal(
    p_grp_a$est - p_grp_b$est,
    p_grp_a$epsilon_st - p_grp_b$epsilon_st,
    tolerance = 1e-6
  )
  expect_false(isTRUE(all.equal(p_grp_a$epsilon_st, p_grp_b$epsilon_st)))

  nd_extra_time <- replicate_df(s, "year", 1:5)
  p_extra_time <- predict(fit, newdata = nd_extra_time)
  expect_equal(nrow(p_extra_time), nrow(nd_extra_time))
  expect_true(all(p_extra_time$year %in% 1:5))

  sims <- simulate(fit, nsim = 2L, seed = 1)
  expect_equal(dim(sims), c(nrow(s), 2L))
  sims_re <- simulate(fit, nsim = 2L, seed = 1, re_form = NA)
  expect_equal(dim(sims_re), c(nrow(s), 2L))

  expect_error(project(fit, s), regexp = "doesn't support `experimental\\$groups`")
})
