ll_gaussian <- function(object, withheld_y, withheld_mu) {
  .sd <- exp(object$model$par[["ln_phi"]])
  stats::dnorm(x = withheld_y, mean = withheld_mu, sd = .sd, log = TRUE)
}

ll_tweedie <- function(object, withheld_y, withheld_mu) {
  p <- stats::plogis(object$model$par[["thetaf"]]) + 1
  phi <- exp(object$model$par[["ln_phi"]])
  fishMod::dTweedie(y = withheld_y, mu = withheld_mu, p = p, phi = phi, LOG = TRUE)
}

ll_binomial <- function(object, withheld_y, withheld_mu) {
  stats::dbinom(x = withheld_y, size = 1, prob = withheld_mu, log = TRUE)
}

ll_gamma <- function(object, withheld_y, withheld_mu) {
  .shape <- exp(object$model$par[["ln_phi"]])
  stats::dgamma(x = withheld_y, shape = .shape, scale = withheld_mu / .shape, log = TRUE)
}

ll_lognormal <- function(object, withheld_y, withheld_mu) {
  .sd <- exp(object$model$par[["ln_phi"]])
  stats::dlnorm(x = withheld_y, meanlog = withheld_mu - 0.5 * (.sd)^2, sdlog = .sd, log = TRUE)
}

dstudent <- function(x, df, mean, sd, ncp, log = FALSE) {
  # from metRology::dt.scaled()
  if (!log) {
    return(stats::dt((x - mean) / sd, df, ncp = ncp, log = FALSE) / sd)
  } else {
    return(stats::dt((x - mean) / sd, df, ncp = ncp, log = TRUE) - log(sd))
  }
}

ll_student <- function(object, withheld_y, withheld_mu) {
  .sd <- exp(object$model$par[["ln_phi"]])
  dstudent(x = withheld_y, df = object$tmb_data$df, mean = withheld_mu, sd = .sd, log = TRUE)
}

ll_nbinom1 <- function(object, withheld_y, withheld_mu) {
  phi <- exp(object$model$par[["ln_phi"]])
  stats::dnbinom(x = withheld_y, size = withheld_mu / phi, mu = withheld_mu, log = TRUE)
}

ll_nbinom2 <- function(object, withheld_y, withheld_mu) {
  phi <- exp(object$model$par[["ln_phi"]])
  stats::dnbinom(x = withheld_y, size = phi, mu = withheld_mu, log = TRUE)
}

# no longer used within sdmTMB_cv(); uses TMB report() instead
ll_sdmTMB <- function(object, withheld_y, withheld_mu) {
  family_spec <- .object_family_spec(object, caller = "`ll_sdmTMB()`")
  if (.family_spec_is_multi_family(family_spec)) {
    cli_abort("`ll_sdmTMB()` is not yet supported for multi-family models.")
  }
  if (.family_spec_has_two_components(family_spec)) {
    cli_abort("`ll_sdmTMB()` is not yet supported for models with two linear predictors.")
  }
  family_name <- family(object)$family
  family_func <- switch(family_name,
    gaussian = ll_gaussian,
    tweedie = ll_tweedie,
    binomial = ll_binomial,
    lognormal = ll_lognormal,
    student = ll_student,
    Gamma = ll_gamma,
    nbinom1 = ll_nbinom1,
    nbinom2 = ll_nbinom2,
    cli_abort(paste0(
      family_name, " not yet implemented. ",
      "Please file an issue on GitHub."
    ))
  )
  family_func(object, withheld_y, withheld_mu)
}

#' Cross validation with sdmTMB models
#'
#' Performs k-fold or leave-future-out cross validation with sdmTMB models.
#' Returns the sum of log likelihoods of held-out data (log predictive density),
#' which can be used to compare models—higher values indicate better
#' out-of-sample prediction. To judge whether differences between models are
#' meaningful, pass the output to [loo::elpd()] and compare with
#' [loo::loo_compare()], which reports the difference and its standard error
#' (see [elpd.sdmTMB_cv()]). Models must use the same folds (`fold_ids`) and the
#' same `predictive` argument. By default, creates folds randomly and stratified
#' by time (set a seed for reproducibility), but folds can be manually assigned
#' via `fold_ids`. See Ward and Anderson (2025) in the References and the
#' [cross-validation vignette](https://sdmTMB.github.io/sdmTMB/articles/cross-validation.html).
#'
#' @seealso [elpd.sdmTMB_cv()], [loo::loo_compare()], [loo::elpd()]
#'
#' @param formula Model formula.
#' @param data A data frame. Rows [sdmTMB()] omits for missing values are
#'   left out of the validation results.
#' @param mesh Output from [make_mesh()]. If supplied, the same mesh will be
#'   used for all folds. This is faster and usually what you want.
#' @param mesh_args Arguments for [make_mesh()]. If supplied, the mesh will be
#'   reconstructed for each fold.
#' @param time The name of the time column. Leave as `NULL` if this is only
#'   spatial data.
#' @param k_folds Number of folds. Ignored if `fold_ids` is supplied or
#'   `lfo = TRUE`.
#' @param fold_ids Optional vector of user-supplied fold IDs with any labels
#'   (e.g., numbers, years, or character). Can also be a single string, e.g.
#'   `"fold_id"`, naming a variable in `data`. Results by fold are in the sorted
#'   order of the IDs. Ignored if `lfo = TRUE`.
#' @param lfo Logical. Use leave-future-out (LFO) cross validation? If `TRUE`,
#'   data from earlier time steps are used to predict future time steps. The
#'   `time` argument must be specified. See Details section below.
#' @param lfo_forecast If `lfo = TRUE`, number of time steps ahead to forecast.
#'   For example, `lfo_forecast = 1` means fitting to time steps 1 to T and
#'   validating on T + 1. See Details section below.
#' @param lfo_validations If `lfo = TRUE`, number of times to step through the
#'   LFO process (i.e., number of validation folds). Defaults to 5. See Details
#'   section below.
#' @param parallel If `TRUE` and a [future::plan()] is supplied, will be run in
#'   parallel.
#' @param use_initial_fit Fit the first fold and use those parameter values
#'   as starting values for subsequent folds? Can be faster with many folds.
#' @param save_models Logical. If `TRUE` (default), the fitted model object for
#'   each fold is stored in the output. If `FALSE`, models are not saved, which
#'   can substantially reduce memory usage for large datasets or many folds.
#'   When `FALSE`, functions that require access to the fitted models (e.g.,
#'   [tidy()], [cv_to_waywiser()]) will not work. To save space, the fold
#'   models are fit without the joint precision matrix unless `control` is
#'   supplied (see `get_joint_precision` in [sdmTMBcontrol()]);
#'   `predict(..., nsim = ...)` recomputes it when needed.
#' @param future_globals A character vector of global variables used within
#'   arguments if an error is returned that \pkg{future.apply} can't find an
#'   object. This vector is appended to `TRUE` and passed to the
#'   `future.globals` in [future.apply::future_lapply()]. Useful if global
#'   objects are used to specify arguments such as priors or families.
#' @param predictive Which predictive density to score held-out data with.
#'   `"mle-mvn"` (default) integrates over the random effects' approximate
#'   (Laplace) posterior with fixed effects at their maximum likelihood
#'   estimates (MLEs). `"mle-eb"` (the previous default)
#'   evaluates the likelihood with fixed effects at their MLEs and random
#'   effects at their empirical Bayes (EB) estimates. These
#'   match `type` in [simulate.sdmTMB()] and [residuals.sdmTMB()]. `"joint"`
#'   integrates over the joint approximate posterior of all parameters, as with
#'   `nsim` in [predict.sdmTMB()]. `"mle-eb"` ignores uncertainty in the random
#'   effects and can be overconfident when random fields are flexible (e.g.,
#'   fine meshes) or forecast (LFOCV). For models without random effects,
#'   `"mle-mvn"` is identical to `"mle-eb"`. See Details.
#' @param nsim Number of posterior draws per fold if `predictive` is
#'   `"mle-mvn"` or `"joint"`. The Monte Carlo log-mean-exp estimate is biased
#'   low by \eqn{O(1/\code{nsim})}; check that results are stable to
#'   increasing `nsim`.
#' @param ... All other arguments required to run the [sdmTMB()] model. The
#'   `weights` argument is supported and will be combined with the internal
#'   fold-assignment mechanism (held-out data are assigned weight 0).
#'
#' @export
#' @return
#' A list:
#' * `data`: Original data plus columns for fold ID (`cv_fold`), CV predicted
#'   value (`cv_predicted`), CV log likelihood (`cv_loglik`), `"mle-eb"` CV log
#'   likelihood (`cv_loglik_mle_eb`; identical to `cv_loglik` if
#'   `predictive = "mle-eb"`), and CV deviance residuals (`cv_deviance_resid`).
#' * `models`: A list of fitted models, one per fold. `NULL` if `save_models = FALSE`.
#' * `fold_loglik`: Sum of `cv_loglik` per fold (sum of pointwise log
#'   predictive densities of the held-out data). More positive values indicate
#'   better out-of-sample prediction.
#' * `sum_loglik`: Sum of `fold_loglik` across all folds (total pointwise log
#'   predictive density). Use this to compare models; larger values are better.
#' * `sum_loglik_mle_eb`: Sum of `cv_loglik_mle_eb`.
#' * `predictive`: The `predictive` argument used for `cv_loglik`.
#' * `pdHess`: Logical vector: was the Hessian positive definite for each fold?
#' * `converged`: Logical: did all folds converge (all `pdHess` `TRUE`)?
#' * `max_gradients`: Maximum absolute gradient for each fold.
#'
#' @details
#' **Plug-in vs. integrated predictive densities**
#'
#' With `predictive = "mle-eb"`, held-out observations are scored at the
#' conditional mode of the random effects, \eqn{\log p(y \mid \hat{u},
#' \hat{\theta})}, which treats the random fields as known (a plug-in
#' predictive density). With `"mle-mvn"`, the score is \eqn{\log E[p(y \mid u, \hat{\theta})]} over
#' \eqn{u \sim N(\hat{u}, H^{-1})}, where \eqn{H} is the inner (Laplace)
#' Hessian of the training fit. With `"joint"`, fixed effects and variance
#' parameters (on their unconstrained scale) are also drawn from the joint
#' precision matrix. Each is averaged over `nsim` draws per fold separately
#' for each held-out observation, so `fold_loglik` is
#' \eqn{\sum_i \log E[p(y_i \mid u)]}. If
#' `reml = TRUE`, fixed effects are treated as random effects and are
#' therefore also drawn under `"mle-mvn"`. For Gaussian observations,
#' `"mle-mvn"` is exact given \eqn{\hat{\theta}}; for other families it
#' relies on the Laplace approximation's Gaussian approximation to the
#' random effects' posterior.
#'
#' **Parallel processing**
#'
#' Parallel processing can be used by setting a `future::plan()`.
#'
#' For example:
#'
#' ```
#' library(future)
#' plan(multisession)
#' # now use sdmTMB_cv() ...
#' ```
#'
#' **Leave-future-out cross validation (LFOCV)**
#'
#' An example of LFOCV with 9 time steps, `lfo_forecast = 1`, and
#' `lfo_validations = 2`:
#'
#' - Fit data to time steps 1 to 7, predict and validate step 8.
#' - Fit data to time steps 1 to 8, predict and validate step 9.
#'
#' An example of LFOCV with 9 time steps, `lfo_forecast = 2`, and
#' `lfo_validations = 3`:
#'
#' - Fit data to time steps 1 to 5, predict and validate step 7.
#' - Fit data to time steps 1 to 6, predict and validate step 8.
#' - Fit data to time steps 1 to 7, predict and validate step 9.
#'
#' Note that these are time steps in the order they appear in the data.
#' For example, in the `pcod` data example below, steps between observations
#' are not always one year, so `lfo_forecast = 2` forecasts two observed time
#' steps ahead, not necessarily two calendar years.
#'
#' See example below.
#'
#' @examples
#' mesh <- make_mesh(pcod, c("X", "Y"), cutoff = 25)
#'
#' # Set parallel processing first if desired with the future package.
#' # See the Details section above.
#'
#' m_cv <- sdmTMB_cv(
#'   density ~ 0 + depth_scaled + depth_scaled2,
#'   data = pcod, mesh = mesh, spatial = "off",
#'   family = tweedie(link = "log"), k_folds = 2
#' )
#'
#' m_cv$fold_loglik
#' m_cv$sum_loglik
#'
#' head(m_cv$data)
#' m_cv$models[[1]]
#' m_cv$max_gradients
#'
#'
#' \donttest{
#' # Create mesh each fold:
#' m_cv2 <- sdmTMB_cv(
#'   density ~ 0 + depth_scaled + depth_scaled2,
#'   data = pcod, mesh_args = list(xy_cols = c("X", "Y"), cutoff = 20),
#'   family = tweedie(link = "log"), k_folds = 2
#' )
#'
#' # Use fold_ids:
#' m_cv3 <- sdmTMB_cv(
#'   density ~ 0 + depth_scaled + depth_scaled2,
#'   data = pcod, mesh = mesh,
#'   family = tweedie(link = "log"),
#'   fold_ids = rep(seq(1, 3), nrow(pcod))[seq(1, nrow(pcod))]
#' )
#'
#' # LFOCV:
#' m_lfocv <- sdmTMB_cv(
#'   present ~ s(year, k = 4),
#'   data = pcod,
#'   lfo = TRUE,
#'   lfo_forecast = 2,
#'   lfo_validations = 3,
#'   family = binomial(),
#'   mesh = mesh,
#'   spatial = "off", # fast example
#'   spatiotemporal = "off", # fast example
#'   time = "year" # must be specified
#' )
#'
#' # See how the LFOCV folds were assigned:
#' fold_table <- table(m_lfocv$data$cv_fold, m_lfocv$data$year)
#' fold_table
#'
#' # Compare models fit to the same folds with the loo package:
#' m_cv3_null <- sdmTMB_cv(
#'   density ~ 1,
#'   data = pcod, mesh = mesh,
#'   family = tweedie(link = "log"),
#'   fold_ids = m_cv3$data$cv_fold
#' )
#' if (requireNamespace("loo", quietly = TRUE)) {
#'   loo::loo_compare(list(
#'     depth = loo::elpd(m_cv3),
#'     null = loo::elpd(m_cv3_null)
#'   ))
#' }
#' }
sdmTMB_cv <- function(
    formula, data, mesh_args, mesh = NULL, time = NULL,
    k_folds = 8, fold_ids = NULL,
    lfo = FALSE,
    lfo_forecast = 1,
    lfo_validations = 5,
    parallel = TRUE,
    use_initial_fit = FALSE,
    save_models = TRUE,
    future_globals = NULL,
    predictive = c("mle-mvn", "mle-eb", "joint"),
    nsim = 100L,
    ...) {
  if (!lfo && is.null(fold_ids)) {
    if (!is_whole_number(k_folds, min = 2)) {
      cli_abort("`k_folds` must be one whole number >= 2.")
    }
    if (k_folds > nrow(data)) {
      cli_abort("`k_folds` can't be larger than the number of rows in `data`.")
    }
  }
  if (lfo) {
    if (!is_whole_number(lfo_forecast)) {
      cli_abort("`lfo_forecast` must be one whole number >= 1.")
    }
    if (!is_whole_number(lfo_validations)) {
      cli_abort("`lfo_validations` must be one whole number >= 1.")
    }
  }
  if (missing(predictive)) {
    cli_inform(c(
      "i" = "`sdmTMB_cv()` now scores held-out data with `predictive = \"mle-mvn\"` by default (previously `\"mle-eb\"`).",
      "i" = "Previous values are returned in `sum_loglik_mle_eb` and `cv_loglik_mle_eb`.",
      "i" = "Set `predictive` explicitly to silence this message."
    ), .frequency = "once", .frequency_id = "sdmTMB_cv_predictive")
  }
  predictive <- match.arg(predictive)
  if (predictive != "mle-eb") {
    if (!is_whole_number(nsim)) {
      cli_abort("`nsim` must be one finite, positive whole number.")
    }
    nsim <- as.integer(nsim)
  }

  spde <- mesh
  data[["_sdm_order_"]] <- seq_len(nrow(data))
  constant_mesh <- missing(mesh_args)
  if (missing(mesh_args)) mesh_args <- NULL
  if (missing(spde)) spde <- NULL
  if (lfo) fold_ids <- NULL
  # add column of fold_ids stratified across time steps
  if (is.null(time)) {
    time <- "_sdmTMB_time"
    data[[time]] <- 0L
  }
  if (is.null(fold_ids)) {
    if (lfo) {
      if (length(unique(data[[time]])) < (lfo_validations + lfo_forecast)) {
        cli_abort("Not enough time steps for the desired validation period. Either decrease `lfo_validations` or add more data.")
      }
      # Create lfo_validations + 1 folds, ordered sequentially
      data$cv_fold <- 1
      t_validate <- sort(unique(data[[time]]), decreasing = TRUE)
      for (t in seq(1, lfo_validations+lfo_forecast)) {
        # fold id increasing order + forecast
        data$cv_fold[data[[time]] == t_validate[t]] <- lfo_validations - t + 1 + lfo_forecast
      }
    } else {
      data$cv_fold <- cv_random_folds(data[[time]], k_folds)
    }
  } else {
    # fold_ids passed in; can be a vector, or a named column in `data`
    if (length(fold_ids) == 1L && is.character(fold_ids)) {
      if (!fold_ids %in% names(data)) {
        cli_abort("Name of fold identifier not found in data.")
      }
      fold_ids <- data[[fold_ids]]
    }
    if (length(fold_ids) != nrow(data)) {
      cli_abort("Dimension of `fold_ids` doesn't match data and is not a named variable.")
    }
    if (anyNA(fold_ids)) {
      cli_abort("NAs found in `fold_ids`; please check `fold_ids` are specified correctly.")
    }
    data$cv_fold <- fold_ids
  }
  # `cv_fold` can have any labels; `fold` numbers them 1, 2, ... to index models
  fold_labels <- sort(unique(data$cv_fold))
  fold <- match(data$cv_fold, fold_labels)
  k_folds <- length(fold_labels)
  if (k_folds < 2L) cli_abort("`fold_ids` must have at least two folds.")
  if (time == "_sdmTMB_time") { # undo changes above, make time NULL
    data[["_sdmTMB_time"]] <- NULL
    time <- NULL
  }

  # use values, not expressions: these may come from a wrapper function's `...`
  dot_args <- list(...)

  family_arg <- dot_args[["family"]]
  if (.is_named_family_list(family_arg) && length(family_arg) > 1L) {
    cli_abort("`sdmTMB_cv()` is not yet supported for multi-family models.")
  }

  # Extract user-supplied weights if provided
  user_weights <- dot_args[["weights"]]
  if (!is.null(user_weights)) {
    if (length(user_weights) != nrow(data)) {
      cli_abort("`weights` must have the same length as the number of rows in `data`.")
    }
    if (any(user_weights <= 0)) {
      cli_abort("`weights` must be positive (> 0).")
    }
  } else {
    user_weights <- rep(1, nrow(data))
  }

  .censored_upper <- dot_args[["censored_upper"]]
  if (!is.null(.censored_upper) && !is.character(.censored_upper) &&
      length(.censored_upper) != nrow(data)) {
    cli_abort("`censored_upper` must have one value per row of `data`.")
  }

  .offset <- dot_args[["offset"]]
  if (!is.null(.offset) && !is.character(.offset)) {
    cli_abort("Please use a character value for 'offset' (indicating the column name) for cross validation.")
  }

  # held-out data get weight of 0 (first fold):
  fold_weights <- if (lfo) ifelse(fold == 1L, 1, 0) else ifelse(fold == 1L, 0, 1)

  if (use_initial_fit) {
    # run model on first fold to get starting values:

    if (!constant_mesh) {
      mesh <- cv_fold_mesh(mesh_args, data, training = fold_weights == 1)
    } else {
      mesh <- spde
    }
    dot_args <- list(...)
    dot_args$offset <- NULL
    dot_args$weights <- NULL
    dot_args$control <- cv_control(dot_args$control)
    dot_args$censored_upper <- .censored_upper
    experimental <- dot_args$experimental
    if (is.null(experimental)) experimental <- list()
    experimental[[".cv_fold_weights"]] <- fold_weights
    dot_args$experimental <- experimental
    .args <- c(list(
      data = data, formula = formula, time = time, mesh = mesh,
      weights = user_weights, offset = .offset
    ), dot_args)
    fit1 <- do.call(sdmTMB, .args)
  }

  fit_func <- function(k) {
    if (lfo) {
      fold_weights <- ifelse(fold <= k, 1, 0)
    } else {
      # data in kth fold get weight of 0:
      fold_weights <- ifelse(fold == k, 0, 1)
    }
    if (k == 1L && use_initial_fit) {
      object <- fit1
    } else {
      if (!constant_mesh) {
        mesh <- cv_fold_mesh(mesh_args, data, training = fold_weights == 1)
      } else {
        mesh <- spde
      }
      dot_args <- list(...)
      dot_args$offset <- NULL
      dot_args$weights <- NULL
      dot_args$control <- cv_control(dot_args$control)
      dot_args$censored_upper <- .censored_upper
      experimental <- dot_args$experimental
      if (is.null(experimental)) experimental <- list()
      experimental[[".cv_fold_weights"]] <- fold_weights
      dot_args$experimental <- experimental
      args <- c(list(
        data = data, formula = formula, time = time, mesh = mesh, offset = .offset,
        weights = user_weights, previous_fit = if (use_initial_fit) fit1 else NULL
      ), dot_args)
      # point to profile_breakpt() once (from the first fold), not for every fold
      object <- withCallingHandlers(do.call(sdmTMB, args),
        sdmTMB_breakpt_message = function(cnd) if (k > 1L) invokeRestart("muffleMessage"))
    }

    # rows `sdmTMB()` omitted for missing values are not validated
    obj_order <- object$data[["_sdm_order_"]]
    validation_fold <- if (lfo) k + lfo_forecast else k
    validation <- fold == validation_fold & data[["_sdm_order_"]] %in% obj_order
    if (!any(validation)) {
      cli_abort("Fold {fold_labels[validation_fold]} has no rows to validate after omitting missing values.")
    }
    cv_data <- data[validation, , drop = FALSE]

    validation_order <- cv_data[["_sdm_order_"]]
    validation_index <- match(validation_order, obj_order)
    if (length(validation_index) != nrow(cv_data) ||
        length(obj_order) != length(object$tmb_data$weights_i) ||
        anyNA(validation_index) || anyDuplicated(obj_order) ||
        anyDuplicated(validation_index)) {
      cli_abort("Internal error mapping cross-validation rows to the fitted model.")
    }

    time_indexed_nonlocal <- .nonlocal_time_indexed_from_object(object)

    # predict for withheld data:
    # cli_inform("Testing on data fold {k}.")
    if (time_indexed_nonlocal) {
      predicted_full <- predict(object, newdata = object$data, type = "response",
        offset = if (!is.null(.offset)) object$data[[.offset]] else rep(0, nrow(object$data)))
      match_idx <- match(cv_data[["_sdm_order_"]], predicted_full[["_sdm_order_"]])
      predicted <- predicted_full[match_idx, , drop = FALSE]
    } else {
      predicted <- predict(object, newdata = cv_data, type = "response",
        offset = if (!is.null(.offset)) cv_data[[.offset]] else rep(0, nrow(cv_data)))
    }

    cv_data$cv_predicted <- predicted$est
    # Calculate deviance residuals for held-out data
    # using the user weights only; held-out data have a weight of 0 in the fit
    dev_resids <- tryCatch({
      dev_object <- object
      dev_object$tmb_data$weights_i <- object$likelihood_weights
      residuals(dev_object, type = "deviance")
    }, error = function(e) NULL)

    # Match deviance residuals to held-out data
    if (!is.null(dev_resids) && !all(dev_resids == 0)) {
      # Get the row indices from cv_data (held-out data)
      cv_order <- cv_data[["_sdm_order_"]]
      # Match held-out indices to fitted data indices
      match_idx <- match(cv_order, obj_order)
      # Extract corresponding deviance residuals
      cv_data$cv_deviance_resid <- dev_resids[match_idx]
    } else {
      # Deviance residuals not available for this family
      cv_data$cv_deviance_resid <- NA_real_
    }

    # Report only the selected validation observations. Validation rows get
    # unit weight here and user likelihood weights are applied afterwards so
    # integrated scores weight the log of the predictive density.
    tmb_data <- object$tmb_data
    score_weights <- numeric(nrow(object$data))
    score_weights[validation_index] <- 1
    tmb_data$weights_i <- score_weights
    lik_weights <- object$likelihood_weights[validation_index]

    scoring_obj <- make_sdmTMB_adfun(
      data = tmb_data,
      parameters = get_pars(object),
      map = object$tmb_map,
      random = object$tmb_random,
      silent = TRUE
    )
    r <- scoring_obj$report(object$tmb_obj$env$last.par.best)
    cv_data$cv_loglik_mle_eb <- -lik_weights * r$jnll_obs[validation_index]
    no_re <- !length(object$tmb_obj$env$random)
    if (predictive == "mle-eb" || (predictive == "mle-mvn" && no_re)) {
      cv_data$cv_loglik <- cv_data$cv_loglik_mle_eb
    } else {
      cv_data$cv_loglik <- lik_weights *
        cv_integrated_loglik(object, scoring_obj, validation_index, predictive, nsim)
    }

    # not needed for MVN draws, which refactor the inner Hessian
    if (save_models) object$tmb_obj$env$L.created.by.newton <- NULL

    list(
      data = cv_data,
      model = if (save_models) object else NULL,
      pdHess = object$sd_report$pdHess,
      max_gradient = max(abs(object$gradients)),
      bad_eig = object$bad_eig
    )
  }

  if (requireNamespace("future.apply", quietly = TRUE) && parallel) {
    message(
      "Running fits with `future.apply()`.\n",
      "Set a parallel `future::plan()` to use parallel processing."
    )
    if (!is.null(future_globals)) {
      fg <- structure(TRUE, add = future_globals)
    } else {
      fg <- TRUE
    }
    if (lfo) {
      out <- future.apply::future_lapply(seq_len(lfo_validations), fit_func, future.seed = TRUE, future.globals = fg)
    } else {
      out <- future.apply::future_lapply(seq_len(k_folds), fit_func, future.seed = TRUE, future.globals = fg)
    }
  } else {
    message(
      "Running fits sequentially.\n",
      "Install the future and future.apply packages,\n",
      "set a parallel `future::plan()`, and set `parallel = TRUE` to use parallel processing."
    )
    if (lfo) {
      out <- lapply(seq_len(lfo_validations), fit_func)
    } else {
      out <- lapply(seq_len(k_folds), fit_func)
    }
  }

  models <- if (save_models) lapply(out, `[[`, "model") else NULL
  data <- lapply(out, `[[`, "data")
  fold_cv_ll <- vapply(data, function(.x) sum(.x$cv_loglik), FUN.VALUE = numeric(1L))
  data <- do.call(rbind, data)
  data <- data[order(data[["_sdm_order_"]]), , drop = FALSE]
  data[["_sdm_order_"]] <- NULL
  data[["_sdmTMB_time"]] <- NULL
  row.names(data) <- NULL
  pdHess <- vapply(out, `[[`, "pdHess", FUN.VALUE = logical(1L))
  max_grad <- vapply(out, `[[`, "max_gradient", FUN.VALUE = numeric(1L))
  converged <- all(pdHess)
  out <- list(
    data = data,
    models = models,
    fold_loglik = fold_cv_ll,
    sum_loglik = sum(data$cv_loglik),
    sum_loglik_mle_eb = sum(data$cv_loglik_mle_eb),
    predictive = predictive,
    converged = converged,
    pdHess = pdHess,
    max_gradients = max_grad
  )
  `class<-`(out, "sdmTMB_cv")
}

is_whole_number <- function(x, min = 1) {
  is.numeric(x) && length(x) == 1L && is.finite(x) && x >= min && x == floor(x)
}

# Random folds stratified by time. Shuffles the time steps and the rows within
# them, then deals folds out in a repeating sequence, so fold sizes differ by at
# most 1 within each time step and overall.
cv_random_folds <- function(time, k_folds) {
  u <- stats::runif(length(time))
  fold <- integer(length(time))
  # `ave()` gives each time step one random value (its mean) to sort by
  fold[order(stats::ave(u, time), u)] <- rep_len(sample.int(k_folds), length(time))
  fold
}

# CV scoring doesn't need the joint precision; skip it unless the user
# supplied their own `control`
cv_control <- function(control) {
  if (is.null(control)) sdmTMBcontrol(get_joint_precision = FALSE) else control
}

log_sum_exp <- function(x) {
  max_x <- max(x)
  if (!is.finite(max_x)) return(max_x)
  max_x + log(sum(exp(x - max_x)))
}

# Returns a function that draws `n` full parameter vectors (as columns) from
# the training fit's approximate posterior. "mle-mvn": random effects from
# N(u_hat, H_uu^-1) via .posterior_re_sampler(), other parameters fixed at
# their estimates.
# "joint": all parameters from the joint precision (or `cov.fixed` without
# random effects).
cv_param_sampler <- function(object, predictive) {
  if (predictive == "mle-mvn") return(.posterior_re_sampler(object))
  obj <- object$tmb_obj
  par_best <- obj$env$last.par.best
  has_re <- length(obj$env$random) > 0L
  sdr <- object$sd_report
  if (has_re) {
    if (is.null(sdr[["jointPrecision"]])) {
      sdr <- RTMB::sdreport(obj, getJointPrecision = TRUE)
    }
    return(function(n) rmvnorm_prec(par_best, sdr, n))
  }
  L <- t(chol(sdr$cov.fixed))
  function(n) {
    z <- matrix(stats::rnorm(length(par_best) * n), ncol = n)
    par_best + as.matrix(L %*% z)
  }
}

# Per-observation log(mean_s p(y_i | draw_s)) for the validation rows.
# Draws are generated and scored in chunks to bound memory.
cv_integrated_loglik <- function(object, scoring_obj, validation_index,
                                 predictive, nsim, chunk_size = 100L) {
  n_val <- length(validation_index)
  sizes <- rep(chunk_size, nsim %/% chunk_size)
  if (nsim %% chunk_size > 0L) sizes <- c(sizes, nsim %% chunk_size)
  # drawing can also fail, e.g., if the joint precision isn't positive definite
  ll <- tryCatch({
    sampler <- cv_param_sampler(object, predictive)
    lapply(sizes, function(n) {
      draws <- sampler(n)
      vapply(seq_len(n), function(s) {
        -scoring_obj$report(draws[, s])$jnll_obs[validation_index]
      }, FUN.VALUE = numeric(n_val))
    })
  }, error = function(e) e)
  if (inherits(ll, "error")) {
    cli_warn(c(
      "Could not sample from the fold's approximate posterior; returning NA.",
      "x" = conditionMessage(ll)
    ))
    return(rep(NA_real_, n_val))
  }
  ll <- matrix(unlist(ll), nrow = n_val)
  apply(ll, 1L, log_sum_exp) - log(nsim)
}

#' Expected log predictive density from cross validation for \pkg{loo}
#'
#' Converts the pointwise out-of-sample log predictive densities
#' (`cv_loglik`) from [sdmTMB_cv()] into a \pkg{loo} `elpd_generic` object.
#' This lets [loo::loo_compare()] compare models, including a standard error
#' of the difference in expected log predictive density.
#'
#' Models compared with [loo::loo_compare()] must be fit to the same data
#' with the same folds (e.g., via `fold_ids`) and should use the same
#' `predictive` argument. \pkg{loo} only checks that the number of
#' observations matches. The standard errors reflect variation across
#' observations, not the Monte Carlo error from `nsim`.
#'
#' The printed object refers to a "1 by N log-likelihood matrix" because the
#' pointwise values are already integrated over draws within
#' [sdmTMB_cv()].
#'
#' @param x Output from [sdmTMB_cv()].
#' @param ... Not used.
#'
#' @return An object of class `elpd_generic` and `loo`. See [loo::elpd()].
#' @seealso [sdmTMB_cv()], [compare_deviance()] for in-sample deviance
#'   explained.
#' @examples
#' \donttest{
#' if (requireNamespace("loo", quietly = TRUE)) {
#'   mesh <- make_mesh(pcod_2011, c("X", "Y"), cutoff = 20)
#'   folds <- rep(1:4, length.out = nrow(pcod_2011))
#'   m1 <- sdmTMB_cv(density ~ 1, data = pcod_2011, mesh = mesh,
#'     family = tweedie(), fold_ids = folds)
#'   m2 <- sdmTMB_cv(density ~ depth_scaled + depth_scaled2,
#'     data = pcod_2011, mesh = mesh, family = tweedie(), fold_ids = folds)
#'   loo::loo_compare(list(null = loo::elpd(m1), depth = loo::elpd(m2)))
#' }
#' }
#' @exportS3Method loo::elpd
elpd.sdmTMB_cv <- function(x, ...) {
  ll <- x$data$cv_loglik
  if (anyNA(ll)) {
    cli_abort(c(
      "`cv_loglik` contains NA values.",
      "i" = "Check for folds where sampling from the approximate posterior failed."
    ))
  }
  loo::elpd(matrix(ll, nrow = 1L))
}

#' @export
#' @import methods
print.sdmTMB_cv <- function(x, ...) {
  nconverged <- sum(x$pdHess)
  nfolds <- length(x$pdHess)
  cat(paste0("Cross validation of sdmTMB models with ", nfolds, " folds.\n"))
  cat("\n")
  if (is.null(x$models)) {
    cat("Models were not saved (save_models = FALSE).\n")
    cat("Only prediction and log likelihood results are available.\n")
    cat("\n")
  } else {
    cat("Summary of the first fold model fit:\n")
    cat("\n")
    print(x$models[[1]])
    cat("\n")
    cat("Access the rest of the models in a list element named `models`.\n")
    cat("E.g. `object$models[[2]]` for the 2nd fold model fit.\n")
    cat("\n")
  }
  cat(paste0(nconverged, " out of ", nfolds, " models are consistent with convergence.\n"))
  cat("Figure out which folds these are in the `pdHess` list element.\n")
  cat("\n")
  cat(paste0("Out-of-sample log likelihood for each fold: ", paste(round(x$fold_loglik, 2), collapse = ", "), ".\n"))
  cat("Access these values in the `fold_loglik` list element.\n")
  cat("\n")
  cat("Sum of out-of-sample log likelihoods:", round(x$sum_loglik, 2), "\n")
  if (!is.null(x$predictive) && x$predictive != "mle-eb") {
    cat("(Integrated over the '", x$predictive, "' predictive; 'mle-eb' sum: ",
      round(x$sum_loglik_mle_eb, 2), ")\n", sep = "")
  }
  cat("More positive values imply better out-of-sample prediction.\n")
  cat("Access this value in the `sum_loglik` list element.\n")
}

#' Convert [sdmTMB_cv()] objects to \pkg{sf} format for spatial assessment with \pkg{waywiser}
#'
#' @description
#' `r lifecycle::badge("experimental")`
#' Converts cross-validation results to an [sf::sf()] object for use with
#' spatial model assessment tools such as those in the \pkg{waywiser} package.
#' This enables multi-scale spatial assessment of model predictions.
#'
#' @param object An object of class `sdmTMB_cv` from [sdmTMB_cv()].
#' @param ll_names Column names for longitude and latitude in the original data.
#'   **Note the order: longitude first, then latitude.**
#' @param ll_crs The coordinate reference system (CRS) for the `ll_names` columns.
#'   Defaults to `4326` (WGS84 lon/lat).
#' @param utm_crs The projected coordinate reference system (CRS) for the output
#'   sf object. By default (if you're feeling lucky!) automatically detected
#'   using [get_crs()] based on `ll_names`. Can be manually specified as an
#'   EPSG code (e.g., `32609`) or any format accepted by [sf::st_crs()].
#'
#' @return An [sf::sf()] object with POINT geometry containing:
#' \describe{
#'   \item{truth}{The observed response values}
#'   \item{estimate}{The cross-validated predictions}
#'   \item{geometry}{Spatial point locations}
#' }
#'
#' @details
#' This function is particularly useful for assessing spatial models at multiple
#' scales using the \pkg{waywiser} package. After converting to sf format, you
#' can use functions like [waywiser::ww_multi_scale()] to evaluate how model
#' performance changes when predictions are aggregated to different spatial
#' scales.
#'
#' For delta/hurdle models, the combined predictions are returned (e.g., the
#' product of the encounter probability and positive catch rate).
#'
#' @seealso [sdmTMB_cv()], [get_crs()], \url{https://sdmTMB.github.io/sdmTMB/articles/cross-validation.html}
#'
#' @export
#' @examplesIf require("sf", quietly = TRUE) && require("waywiser", quietly = TRUE)
#' mesh <- make_mesh(pcod_2011, c("X", "Y"), cutoff = 12)
#'
#' # Run cross-validation
#' set.seed(123)
#' m_cv <- sdmTMB_cv(
#'   density ~ depth_scaled,
#'   data = pcod_2011,
#'   mesh = mesh,
#'   family = tweedie(),
#'   k_folds = 2
#' )
#'
#' # Convert with default auto-detected CRS based on lon/lat columns:
#' cv_sf <- cv_to_waywiser(m_cv, ll_names = c("lon", "lat"))
#'
#' # Or manually specify the desired UTM CRS:
#' cv_sf <- cv_to_waywiser(m_cv, ll_names = c("lon", "lat"), utm_crs = 32609)
#'
#' # Use with waywiser for multi-scale assessment
#' waywiser::ww_multi_scale(
#'   cv_sf,
#'   truth,    # column name (unquoted)
#'   estimate, # column name (unquoted)
#'   n = list(c(5, 5), c(2, 2)) # 5x5 and 2x2 grid blocks
#' )
cv_to_waywiser <- function(object,
                           ll_names = c("longitude", "latitude"),
                           ll_crs = 4326,
                           utm_crs = get_crs(object$data, ll_names)) {
  if (!requireNamespace("sf", quietly = TRUE)) {
    cli_abort("The sf package must be installed to use this function.")
  }

  if (is.null(object$models)) {
    cli_abort(c(
      "Models were not saved during cross-validation.",
      "i" = "Set `save_models = TRUE` in `sdmTMB_cv()` to use `cv_to_waywiser()`."
    ))
  }

  # Get response variable name from the first model's formula
  formulas <- object$models[[1]]$formula
  if (is.list(formulas)) {
    # Delta model - use first formula
    formula <- formulas[[1]]
  } else {
    # Non-delta model
    formula <- formulas
  }
  response <- get_response(formula)

  # Extract data
  cv_data <- object$data

  # Check that required columns exist
  if (!response %in% names(cv_data)) {
    cli_abort(c(
      "Response variable '{response}' not found in CV data.",
      "i" = "This may indicate an issue with the sdmTMB_cv object."
    ))
  }
  if (!"cv_predicted" %in% names(cv_data)) {
    cli_abort(c(
      "'cv_predicted' column not found in CV data.",
      "i" = "This may indicate an issue with the sdmTMB_cv object."
    ))
  }
  if (!all(ll_names %in% names(cv_data))) {
    cli_abort(c(
      "Longitude/latitude columns '{paste(ll_names, collapse = ', ')}' not found in CV data.",
      "i" = "Check that `ll_names` matches your data column names."
    ))
  }

  # Create data frame with required columns including lon/lat coordinates
  point_df <- data.frame(
    truth = cv_data[[response]],
    estimate = cv_data$cv_predicted
  )
  # Add the lon/lat coordinate columns
  point_df[[ll_names[1]]] <- cv_data[[ll_names[1]]]
  point_df[[ll_names[2]]] <- cv_data[[ll_names[2]]]

  # Convert to sf object with lon/lat CRS, then transform to UTM
  points <- sf::st_as_sf(point_df,
    coords = ll_names,
    crs = ll_crs
  )
  points <- sf::st_transform(points, utm_crs)

  points
}

# Create mesh on training data, then update with full data
cv_fold_mesh <- function(mesh_args, data, training) {
  mesh_args[["data"]] <- data[training, , drop = FALSE]
  mesh_train <- do.call(make_mesh, mesh_args)
  mesh_args[["data"]] <- data
  mesh_args[["mesh"]] <- mesh_train$mesh
  make_mesh_quietly(mesh_args)
}

# held-out points can fall outside a mesh built on the training data; that's
# expected in cross-validation, so don't warn every fold
make_mesh_quietly <- function(mesh_args) {
  withCallingHandlers(
    do.call(make_mesh, mesh_args),
    sdmTMB_mesh_outside_warning = function(w) invokeRestart("muffleWarning")
  )
}
