#' Check the Laplace approximation with simulation
#'
#' Tests whether the Laplace approximation is accurate for a fitted model with
#' the simulation check of [RTMB::checkConsistency()]. Each simulation draws new
#' random effects and observations from the fitted model and takes the gradient
#' of the marginal negative log likelihood at the fitted fixed effects. If the
#' Laplace approximation is accurate, these gradients average zero.
#'
#' @param object An object from [sdmTMB()].
#' @param n Number of simulations. Must be greater than the number of
#'   estimated (non-random) parameters, `length(object$model$par)`, so that
#'   [summary()] can invert the covariance of the simulated gradients. A few
#'   hundred gives a more reliable test.
#' @param ... Passed to [RTMB::checkConsistency()]. For example,
#'   `estimate = TRUE` also refits the model to each simulated data set.
#'
#' @return An object of class `sdmTMB_laplace_check` (which also inherits from
#' `checkConsistency`). Printing it shows (1) the marginal p-value, a test of
#' whether the Laplace approximation is accurate, (2) the joint p-value, a test
#' of whether the model's simulation and likelihood agree, which should not be
#' small, and (3) the implied bias in each estimated parameter (on its internal
#' scale, e.g., `ln_tau_O`) next to its standard error. Parameters with more
#' than one element are numbered in order (e.g., `ln_tau_E[1]` and
#' `ln_tau_E[2]` for the two components of a delta model). [summary()] returns
#' these as a list (`marginal$p.value`, `marginal$bias`, `joint$p.value`).
#'
#' @details
#' If the marginal p-value is small but the joint p-value is not, the Laplace
#' approximation is likely inaccurate for this model. Small p-values can
#' arise from a small but real bias, so look at the size of each bias compared
#' to its standard error (`bias/se` in the printed output, which is sorted by
#' its absolute value). A bias that is small relative to the standard error is
#' unlikely to matter. Whether a larger one matters depends on how the
#' parameter affects the quantities you're interested in. The bias estimates
#' are themselves noisy, so use more simulations before acting on a borderline
#' result.
#'
#' Priors on fixed effects (see [sdmTMBpriors()]) add their gradient to both
#' tests, so check a model fit without them.
#'
#' The check first tries RTMB's faster method, which tapes the model once with
#' the observations as parameters. Some families can't be taped this way; for
#' those, the model is rebuilt for each simulation instead, which is slower.
#'
#' Models fit with REML (`reml = TRUE`) can't be checked, since their fixed
#' effects are integrated as random effects and aren't simulated.
#'
#' @references
#' Kristensen, K., Nielsen, A., Berg, C. W., Skaug, H., & Bell, B. M. (2016).
#' TMB: Automatic differentiation and Laplace approximation. Journal of
#' Statistical Software, 70(5), 1–21. \doi{10.18637/jss.v070.i05}
#'
#' Kristensen, K., Nielsen, A., Albertsen, C. M., Berg, C. W., & Trijoulet, V.
#' (2026). RTMB: An R package for fitting latent variable models with Template
#' Model Builder. Ecology and Evolution, 16(11), e74572.
#' \doi{10.1002/ece3.74572}
#'
#' @export
#' @examplesIf require("RTMB", quietly = TRUE)
#' mesh <- make_mesh(pcod_2011, c("X", "Y"), cutoff = 10)
#' fit <- sdmTMB(present ~ 1, data = pcod_2011, mesh = mesh, family = binomial())
#' set.seed(1)
#' chk <- check_laplace(fit, n = 100)
#' chk
#' s <- summary(chk)
#' s$marginal$p.value

check_laplace <- function(object, n = 100, ...) {
  out <- check_laplace_impl(object, n = n, fast = TRUE, ...)
  attr(out, "se") <- sqrt(diag(object$sd_report$cov.fixed))
  class(out) <- c("sdmTMB_laplace_check", class(out))
  out
}

check_laplace_impl <- function(object, n = 100, fast = TRUE, ...) {
  assert_that(inherits(object, "sdmTMB"))
  reinitialize(object)
  if (is.null(object$tmb_random)) {
    cli_abort("The model has no random effects, so there is no Laplace approximation to check.")
  }
  if (isTRUE(object$reml)) {
    cli_abort("Models fit with `reml = TRUE` can't be checked.")
  }
  env <- object$tmb_obj$env
  tmb_data <- object$tmb_data
  tmb_data$sim_re <- rep(1L, length(tmb_data$sim_re)) # simulate all random effects
  tmb_data$sim_obs <- 1L
  obj <- make_sdmTMB_adfun(data = tmb_data,
    parameters = env$parList(par = env$last.par.best), map = object$tmb_map,
    random = object$tmb_random)
  par <- env$last.par.best[-env$random]
  check <- function(fast) RTMB::checkConsistency(obj, par = par, n = n,
    fast = fast, ...)
  if (!fast) return(check(FALSE))
  tryCatch(check(TRUE), error = function(e) {
    if (!grepl("AD types", conditionMessage(e))) stop(e)
    check(FALSE)
  })
}

#' @param x An object from [check_laplace()].
#' @param digits Number of significant digits to print.
#' @rdname check_laplace
#' @export
print.sdmTMB_laplace_check <- function(x, digits = 2, ...) {
  s <- summary(x)
  cat("Laplace approximation check (", length(x), " simulations)\n\n", sep = "")
  p <- function(v) format.pval(v, digits = digits)
  cat("Marginal p-value (Laplace approximation): ", p(s$marginal$p.value), "\n",
    "Joint p-value (simulation vs. likelihood): ", p(s$joint$p.value), "\n\n",
    sep = "")
  se <- attr(x, "se")
  nm <- names(s$marginal$bias)
  i <- stats::ave(seq_along(nm), nm, FUN = seq_along)
  repeated <- stats::ave(seq_along(nm), nm, FUN = length) > 1
  nm[repeated] <- paste0(nm[repeated], "[", i[repeated], "]")
  bias <- data.frame(
    parameter = nm,
    bias = s$marginal$bias,
    se = se,
    `bias/se` = s$marginal$bias / se,
    check.names = FALSE
  )
  bias <- bias[order(-abs(bias[["bias/se"]])), , drop = FALSE]
  cat("Estimated bias in each parameter (internal scale), largest first:\n")
  print(bias, digits = digits, row.names = FALSE)
  if (isTRUE(s$joint$p.value < 0.05)) {
    cat("\nThe joint p-value is small. This points to a mismatch between the",
      "model's simulation and likelihood, not to the Laplace approximation.\n")
  }
  invisible(x)
}
