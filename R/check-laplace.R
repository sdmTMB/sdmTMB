#' Check the Laplace approximation with simulation
#'
#' Tests whether the Laplace approximation is accurate for a fitted model with
#' the simulation check of [TMB::checkConsistency()]. Each simulation draws new
#' random effects and observations from the fitted model and takes the gradient
#' of the marginal negative log likelihood at the fitted fixed effects. If the
#' Laplace approximation is accurate, these gradients average zero.
#'
#' @param object An object from [sdmTMB()].
#' @param n Number of simulations. Need at least as many as there are fixed
#'   effect parameters (`length(object$model$par)`); a few hundred gives a more
#'   reliable test.
#' @param par Fixed effect parameter vector to simulate from and test at.
#'   Defaults to the maximum likelihood estimates.
#' @param seed Random seed, or `NULL` to leave it unset.
#' @param fast Use RTMB's faster check, which tapes the model once with the
#'   observations as parameters. Some families can't be taped this way; those
#'   fall back to rebuilding the model for each simulation.
#' @param ... Passed to [RTMB::checkConsistency()]. For example,
#'   `estimate = TRUE` also refits the model to each simulated data set.
#'
#' @return An object of class `checkConsistency`. Use [summary()] on it to get
#' (1) `marginal$p.value`: a test of whether the Laplace approximation is
#' consistent, (2) `marginal$bias`: the implied bias in each fixed effect
#' parameter (on its internal scale, e.g., `ln_tau_O`), and (3) the same for
#' the `joint` likelihood, which tests whether simulation and likelihood agree
#' and should not be significant.
#'
#' @details
#' A small marginal p-value with a non-significant joint p-value means the
#' error is in the Laplace approximation, not the model. Small p-values can
#' arise from a small but real bias, so look at the size of `marginal$bias`
#' compared to the standard errors in `object$sd_report`. Models with few
#' observations per random effect value (e.g., binary data with spatiotemporal
#' fields) are the most likely to fail.
#'
#' Priors on fixed effects (see [sdmTMBpriors()]) add their gradient to both
#' tests, so check a model fit without them.
#'
#' Models fit with REML (`reml = TRUE`) can't be checked, since their fixed
#' effects are integrated as random effects and aren't simulated.
#'
#' @references
#' Kristensen, K., Nielsen, A., Berg, C. W., Skaug, H., & Bell, B. M. (2016).
#' TMB: Automatic differentiation and Laplace approximation. Journal of
#' Statistical Software, 70(5), 1–21. \doi{10.18637/jss.v070.i05}
#'
#' @export
#' @examplesIf require("RTMB", quietly = TRUE)
#' mesh <- make_mesh(pcod_2011, c("X", "Y"), cutoff = 20)
#' fit <- sdmTMB(present ~ 1, data = pcod_2011, mesh = mesh,
#'   family = binomial())
#' chk <- check_laplace(fit, n = 20, seed = 1) # use more simulations
#' s <- summary(chk)
#' s$marginal
#' s$joint$p.value
check_laplace <- function(object, n = 100, par = NULL, seed = NULL,
                          fast = TRUE, ...) {
  assert_that(inherits(object, "sdmTMB"))
  reinitialize(object)
  if (is.null(object$tmb_random)) {
    cli_abort("The model has no random effects, so there is no Laplace approximation to check.")
  }
  if (isTRUE(object$reml)) {
    cli_abort("Models fit with `reml = TRUE` can't be checked.")
  }
  if (!is.null(seed)) set.seed(seed)
  env <- object$tmb_obj$env
  tmb_data <- object$tmb_data
  tmb_data$sim_re <- rep(1L, length(tmb_data$sim_re)) # simulate all random effects
  tmb_data$sim_obs <- 1L
  obj <- make_sdmTMB_adfun(data = tmb_data,
    parameters = env$parList(par = env$last.par.best), map = object$tmb_map,
    random = object$tmb_random)
  if (is.null(par)) par <- env$last.par.best[-env$random]
  if (length(par) != length(obj$par)) {
    cli_abort("`par` should have {length(obj$par)} element{?s}.")
  }
  check <- function(fast) RTMB::checkConsistency(obj, par = par, n = n,
    fast = fast, ...)
  if (!fast) return(check(FALSE))
  tryCatch(check(TRUE), error = function(e) {
    if (!grepl("AD types", conditionMessage(e))) stop(e)
    if (!is.null(seed)) set.seed(seed)
    check(FALSE)
  })
}
