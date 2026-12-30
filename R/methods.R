#' @import methods
#' @export
summary.sdmTMB <- function(object, ..., digits) {
  print(object, ...)
}

mround <- function(x, digits) {
  sprintf(paste0("%.", digits, "f"), round(x, digits))
}

#' Extract the number of observations of an sdmTMB model
#'
#' @param object The fitted sdmTMB model object
#' @importFrom stats nobs
#' @export
#' @noRd
nobs.sdmTMB <- function(object, ...) {
  sum(!is.na(object$data[all.vars(object$formula[[1]])[1]]))
}

#' Get fitted values from an sdmTMB model
#'
#' @param object The fitted sdmTMB model object
#' @importFrom stats predict
#' @export
#' @noRd
fitted.sdmTMB <- function(object, ...) {

  predict(object, newdata = object$data, type = "response", offset = object$offset)$est
}

#' Get fixed-effect coefficients
#'
#' @param object The fitted sdmTMB model object
#' @param complete Currently ignored
#' @param model Linear predictor for delta models. Defaults to the first
#'   linear predictor.
#' @param ... Currently ignored
#' @importFrom stats coef
#' @export
coef.sdmTMB <- function(object, complete = FALSE, model = 1, ...) {
  if (is_delta(object)) {
    model <- .get_delta_model(object, model, use_attribute = missing(model))
    msg <- paste0("Returning coefficients from linear predictor ", model, " based on the `model` argument.")
    cli_inform(msg)
  }
  x <- tidy(object, model = model)
  out <- x$estimate
  names(out) <- x$term
  out
}

#' Get variance-covariance matrix
#'
#' @param object The fitted sdmTMB model object
#' @param complete Currently ignored
#' @param model Linear predictor for delta models. Defaults to the first
#'   linear predictor.
#' @param ... Currently ignored
#' @importFrom stats vcov
#' @export
#' @noRd
vcov.sdmTMB <- function(object, complete = FALSE, model = 1, ...) {
  if (is_delta(object)) {
    model <- .get_delta_model(object, model, use_attribute = missing(model))
  }

  v <- cov_fixed(object)
  fe <- tidy(object, model = model, silent = TRUE)$term
  nm <- colnames(v)

  # For delta models, identify which b_j to use
  if (.object_has_two_components(object, caller = "`vcov()`")) {
    if (model == 1L) {
      i <- grepl("^b_j$", nm)
    } else {
      i <- grepl("^b_j2$", nm)
    }
  } else {
    i <- grepl("^b_j$", nm)
  }

  if (sum(i)) {
    if (sum(i) == length(fe)) { # should always be true
      nm[i] <- fe
    }
  }
  colnames(v) <- nm
  rownames(v) <- nm
  if (isTRUE(complete)) {
    return(v)
  } else {
    return(v[i,i,drop=FALSE])
  }
}

# Covariance of the estimated fixed parameters. `cov.fixed` lacks fixed effects
# that REML or `control$profile` integrate out, so then use the joint precision.
cov_fixed <- function(object) {
  env <- object$tmb_obj$env
  nm <- names(env$last.par.best)
  integrated <- seq_along(nm) %in% env$random & nm %in% c("b_j", "b_j2", "bs")
  if (!any(integrated)) return(object$sd_report$cov.fixed)
  keep <- which(integrated | !seq_along(nm) %in% env$random)
  Q <- sd_report_joint(object)$jointPrecision
  E <- Matrix::sparseMatrix(i = keep, j = seq_along(keep), x = 1,
    dims = c(nrow(Q), length(keep)))
  v <- as.matrix(Matrix::solve(Q, E))[keep, , drop = FALSE]
  dimnames(v) <- list(nm[keep], nm[keep])
  v
}

#' Get CIs
#'
#' @param object The fitted sdmTMB model object
#' @param parm Names or positions of the parameters to return CIs for;
#'   defaults to all
#' @param level CI level
#' @param model Linear predictor for delta models. Defaults to the first
#'   linear predictor.
#' @param ... Ignored
#' @importFrom stats confint
#' @export
#' @noRd
confint.sdmTMB <- function(object, parm, level = 0.95, model = 1, ...) {
  if (is_delta(object)) {
    model <- .get_delta_model(object, model, use_attribute = missing(model))
  }
  td <- tidy(object, model = model, conf.int = TRUE, conf.level = level)
  x <- matrix(nrow = nrow(td), ncol = 3L)
  x[,3L] <- td$estimate
  x[,2L] <- td$conf.high
  x[,1L] <- td$conf.low
  p <- ((1 - level) / 2) * 100
  pn <- paste(c(p, 100 - p), "%")
  colnames(x) <- c(pn, "Estimate")
  rownames(x) <- td$term
  if (missing(parm)) x else x[parm, , drop = FALSE]
}

# Fixed effects counted by logLik(): every estimated parameter that isn't a
# random effect. `control$profile` doesn't touch `tmb_random`, but REML adds
# fixed effects to it, which are still counted.
n_fixed_pars <- function(object) {
  reml_random <- object$reml_random
  if (is.null(reml_random) && isTRUE(object$reml)) {
    reml_random <- c("b_j", "b_j2", "bs") # fits from before `reml_random` was stored
  }
  ran <- setdiff(object$tmb_random, reml_random)
  sum(!names(object$tmb_obj$env$last.par.best) %in% ran)
}

#' Extract the log likelihood of a sdmTMB model
#'
#' @param object The fitted sdmTMB model object
#' @importFrom stats logLik
#' @export
#' @noRd
logLik.sdmTMB <- function(object, ...) {
  val <- -object$model$objective
  nobs <- nobs.sdmTMB(object)
  df <- n_fixed_pars(object)
  structure(val,
    nobs = nobs, nall = nobs, df = df,
    class = "logLik"
  )
}

#' Extract the AIC of a sdmTMB model
#'
#' @param fit The fitted sdmTMB model
#' @param scale The scale (not used).
#' @param k Penalization parameter, defaults to 2
#' @param ... Anything else
#' @noRd
#'
#' @export
extractAIC.sdmTMB <- function(fit, scale, k = 2, ...) {
  L <- logLik(fit)
  edf <- attr(L, "df")
  return(c(edf, c(-2 * L + k * edf)))
}

#' @importFrom stats family
#' @export
family.sdmTMB <- function (object, ...) {
  family_spec <- .object_family_spec(object, caller = "`family()`")
  if (.family_spec_is_multi_family(family_spec)) {
    return(family_spec$family_input)
  }
  if (.has_delta_attr(object)) {
    which_model <- attr(object, "delta_model_predict")
    if (is.na(which_model)) which_model <- 2L # combined; for link
    return(object$family[[which_model]])
  }
  if ("visreg_model" %in% names(object)) {
    return(object$family[[object$visreg_model]])
  } else {
    return(object$family)
  }
}

#' @importFrom nlme fixef
#' @method fixef sdmTMB
#' @export
fixef.sdmTMB <- function(object, model = 1, ...) {
  if (is_delta(object)) {
    model <- .get_delta_model(object, model, use_attribute = missing(model))
  }
  .t <- tidy(object, model = model, silent = TRUE)
  bhat <- .t$estimate
  names(bhat) <- .t$term
  bhat
}

##' @importFrom nlme ranef
#' @method ranef sdmTMB
#' @export
ranef.sdmTMB <- function(object, ...) {
  .t <- tidy(object, "ran_vals", conf.int = FALSE, silent = TRUE)
  model_list <- list()

  # For non-delta models, there is no model column
  if (!"model" %in% names(.t)) {
    .t$model <- 1
  }

  for (i in seq_len(max(.t$model))) { # loop through models
    .t_sub <- .t[which(.t$model == i), ]
    groups <- unique(.t_sub$group_name) # names of groups for this model
    group_list <- vector("list", length = length(groups)) # create empty named list
    names(group_list) <- groups
    for (j in 1:length(groups)) {
      sub <- .t_sub[which(.t_sub$group_name == groups[j]), ]
      level_ids <- unique(sub$level_ids)
      sub <- sub[, c("group_name", "term", "estimate")]
      if (nrow(sub) > 0) {
        # convert long to wide, storing just estimates
        split_data <- split(sub$estimate, factor(sub$term, levels = unique(sub$term)))
        wide_df <- as.data.frame(split_data) # Convert to wide format
        names(wide_df) <- unique(sub$term) # rename, fix .X issue
        rownames(wide_df) <- level_ids # add rownames, like lmer does
        # Create a list with the dataframe as an element named 'Dog'
        group_list[[j]] <- wide_df
        # names(group_list[[j]]) <- sub$group_name[1]
      } # end if
    } # end for j
    model_list[[i]] <- group_list
  }
  model_list
}

#' @importFrom stats deviance
#' @method deviance sdmTMB
#' @importFrom stats residuals
#' @export
deviance.sdmTMB <- function(object, ...) {
  .check_family_capability(object, "deviance")
  implemented <- c("poisson", "Gamma", "binomial",
    "gaussian", "lognormal", "tweedie", "nbinom1", "nbinom2", "gengamma", "censored_poisson",
    "compois")
  if (!.object_has_two_components(object, caller = "`deviance()`")) {
    if (!object$family$family %in% implemented) {
      cli_abort("Deviance not implemented for the fitted family")
    }
  } else {
    if (!object$family$family[[2]] %in% implemented) {
      cli_abort("Deviance not implemented for the fitted family")
    }
  }
  if (.object_has_two_components(object, caller = "`deviance()`")) {
    r1 <- residuals(object, type = "deviance", model = 1)
    r2 <- residuals(object, type = "deviance", model = 2)
    r <- sum(r1^2 + r2^2)
  } else {
    r <- residuals(object, type = "deviance")
    r <- sum(r^2)
  }
  r
}

#' @importFrom stats df.residual
#' @method df.residual sdmTMB
#' @export
df.residual.sdmTMB <- function(object, ...) {
  nobs(object) - length(object$model$par)
}

.has_delta_attr <- function(x) {
  "delta_model_predict" %in% names(attributes(x))
}

.get_delta_model <- function(x, model, use_attribute = FALSE) {
  if (use_attribute && .has_delta_attr(x)) {
    selected_model <- attr(x, "delta_model_predict")
    if (!is.na(selected_model)) model <- selected_model
  }
  assert_that(length(model) == 1L)
  model <- as.integer(model)
  assert_that(model %in% c(1L, 2L))
  model
}

#' @export
formula.sdmTMB <- function (x, ...) {
  if (.has_delta_attr(x)) {
    which_model <- attr(x, "delta_model_predict")
    if (!identical(x$formula[[1]], x$formula[[2]]) && is.na(which_model)) {
      cli_abort("Delta component formulas are not the same but ggeffects::ggpredict() is trying to predict on the combined model. For now, predict on one or the other component, or keep the formulas the same, or write your own prediction and plot code.")
    }
    if (is.na(which_model)) which_model <- 1L # combined take 1!?
    return(x$formula[[which_model]])
  }
  if (length(x$formula) > 1L) {
    if ("visreg_model" %in% names(x)) {
      return(x$formula[[x$visreg_model]])
    } else {
      return(x$formula)
    }
  } else {
    return(x$formula[[1]])
  }
}

#' @importFrom stats terms
#' @export
terms.sdmTMB <- function(x, model = 1, ...) {
  if (is_delta(x)) {
    model <- .get_delta_model(x, model, use_attribute = missing(model))
  }
  # Get the base terms object (without smoothers)
  out <- x$terms[[model]]

  # If model has smoothers, add the underlying variables to term.labels
  # This ensures ggeffects can properly create prediction grids
  if (!is.null(x$smoothers) && isTRUE(x$smoothers$has_smooths)) {
    # Extract variable names from smoother labels
    # e.g., "s(depth)" -> "depth", "t2(x,y)" -> c("x", "y")
    smooth_vars <- character(0)
    for (label in x$smoothers$labels) {
      # Remove s( or t2( prefix and ) suffix
      # Handle both single variable smooths like s(x) and multi-variable like t2(x,y)
      inner <- gsub("^[st]2?\\((.*)\\)$", "\\1", label)
      # Split by comma for multi-variable smooths
      vars <- strsplit(inner, ",")[[1]]
      # Trim whitespace
      vars <- trimws(vars)
      smooth_vars <- c(smooth_vars, vars)
    }

    # Add unique smooth variables to term.labels
    smooth_vars <- unique(smooth_vars)
    existing_labels <- attr(out, "term.labels")
    # Only add variables that aren't already in term.labels
    new_labels <- setdiff(smooth_vars, existing_labels)
    attr(out, "term.labels") <- c(existing_labels, new_labels)
  }

  out
}

#' @importFrom stats model.matrix
#' @export
model.matrix.sdmTMB <- function(object, model = 1, data = NULL, ...) {
  if (is_delta(object)) {
    model <- .get_delta_model(object, model, use_attribute = missing(model))
  }
  if (is.null(data)) data <- object$data
  stats::model.matrix(
    object$terms[[model]], data = data,
    contrasts.arg = object$contrasts[[model]], ...
  )
}

#' Calculate effects
#'
#' Used by effects package
#'
#' @inheritParams effects::Effect
#'
#' @importFrom stats formula poisson
#'
#' @return
#' Output from [effects::effect()]. It can then be plotted with the associated
#' `plot()` method.
#'
#' @rawNamespace if(getRversion() >= "3.6.0") {
#'   S3method(effects::Effect, sdmTMB)
#' } else {
#'   export(Effect.sdmTMB)
#' }
#' @exportS3Method NULL
#' @examplesIf require("effects", quietly = TRUE)
#' fit <- sdmTMB(present ~ depth_scaled, data = pcod_2011, family = binomial(),
#'   spatial = "off")
#' effects::effect("depth_scaled", fit)
#' plot(effects::effect("depth_scaled", fit))
Effect.sdmTMB <- function(focal.predictors, mod, ...) {
  if (!requireNamespace("effects", quietly = TRUE)) {
    cli_abort("Please install the effects package")
  }
  .check_family_capability(mod, "Effect", caller = "`effects::Effect()`")

  if (is_delta(mod)) {
    msg <- paste0("Effect() and ggeffects::ggeffect() do not yet work with ",
      "sdmTMB delta/hurdle models. Please use ggeffects::ggpredict() instead.")
    cli_abort(msg)
  }

  vc <- vcov(mod)
  b <- tidy(mod, silent = TRUE)

  dummyfuns <- list(
    variance = function(mu) mu,
    initialize = expression(mustart = y + 0.1),
    dev.resids = function(...) stats::poisson()$dev.res(...)
  )

  fam <- family(mod)

  # from glmmTMB:
  dummyfuns <- list(
    variance = function(mu) mu,
    initialize = expression(mustart <- y + 0.1),
    dev.resids = function(...) poisson()$dev.res(...)
  )
  for (i in names(dummyfuns)) {
    if (is.null(fam[[i]])) fam[[i]] <- dummyfuns[[i]]
  }

  coefs <- b$estimate
  names(coefs) <- b$term
  args <- list(
    call = mod$call,
    coefficients = coefs,
    vcov = vc,
    family = fam,
    # formula = formula(mod) # includes random intercepts...
    formula = remove_s_and_t2(mod$split_formula[[1]]$form_no_bars)
  )

  e <- utils::getS3method("Effect", "default", envir = asNamespace("effects"))
  e(focal.predictors, mod, ..., sources = args)
}

# get_term_names <- function(model) {
#   .names <- gsub(" ", "", labels(terms(model)))
#   .names
# }

#' @export
model.frame.sdmTMB <- function(formula, ...) {
  as.data.frame(formula$data) # no tibbles!
}

#' Update an sdmTMB model
#'
#' This method updates an sdmTMB model with new arguments while automatically
#' handling the mesh object to avoid environment issues when loading models
#' from saved files.
#'
#' Unless `control` is supplied, the updated model reuses the fitted model's
#' [sdmTMBcontrol()] settings. A supplied `control` replaces these settings.
#'
#' @param object An sdmTMB model object.
#' @param formula. Optional updated formula.
#' @param ... Other arguments to update in the model call.
#' @param evaluate If `TRUE` (default), the updated call is evaluated;
#'   if `FALSE`, the call is returned unevaluated.
#'
#' @return An updated sdmTMB model object (if `evaluate = TRUE`) or
#'   an unevaluated call (if `evaluate = FALSE`).
#'
#' @examples
#' mesh <- make_mesh(pcod_2011, c("X", "Y"), cutoff = 20)
#' fit <- sdmTMB(density ~ 1, data = pcod_2011, mesh = mesh,
#'   family = tweedie(link = "log"))
#' fit2 <- update(fit, family = delta_gamma())
#' @export
#' @importFrom stats update
update.sdmTMB <- function(object, formula., ..., evaluate = TRUE) {
  check_fit_version(object)
  call <- object$call
  new_args <- list(...)

  # handle formula update if provided
  if (!missing(formula.)) {
    if (is.null(call$formula) || !inherits(formula., "formula") || !"." %in% all.vars(formula.)) {
      call$formula <- formula.
    } else {
      call$formula <- stats::update.formula(call$formula, formula.)
      call$formula <- normalize_bar_only_formula(call$formula)
    }
  }

  # update other arguments
  if (length(new_args) > 0) {
    for (arg_name in names(new_args)) {
      call[[arg_name]] <- new_args[[arg_name]]
    }
  }

  # if mesh is not provided in new arguments,
  # use the mesh from the fitted object to avoid environment issues
  if (!"mesh" %in% names(new_args)) {
    call$mesh <- object$spde
  }

  # if data is not provided, use the original data
  if (!"data" %in% names(new_args)) {
    call$data <- object$data
    # The stored data lack any rows omitted for missing values, so use the
    # matching stored inputs rather than re-evaluating the original arguments
    row_inputs <- Filter(Negate(is.null), object$row_inputs)
    for (nm in setdiff(names(row_inputs), names(new_args))) {
      call[[nm]] <- row_inputs[[nm]]
    }
  }

  # keep the fitted controls unless `control` is replaced
  if (!"control" %in% names(new_args)) {
    call$control <- object$control
  }

  # evaluate the updated call if requested
  if (evaluate) {
    # create an environment with the necessary objects
    eval_env <- new.env(parent = parent.frame())

    # add the objects from the fitted model to the evaluation environment
    eval_env$mesh <- object$spde
    eval_env$data <- object$data

    # evaluate the call in this environment
    eval(call, envir = eval_env)
  } else {
    call
  }
}

#' Extract residual standard deviation or dispersion parameter
#'
#' @param object The fitted sdmTMB model object
#' @param ... Currently ignored
#' @importFrom stats sigma
#' @method sigma sdmTMB
#' @export
sigma.sdmTMB <- function(object, ...) {
  .check_family_capability(object, "sigma")
  if (isTRUE(object$has_dispformula)) {
    cli_abort(c(
      "`sigma()` is not available when `dispformula` is used because dispersion varies by observation.",
      "i" = "Use `tidy(object, effects = 'dispersion')` to inspect dispersion coefficients, or `dharma_residuals()` for residual diagnostics."
    ))
  }

  # Get family
  fam <- if (.object_has_two_components(object, caller = "`sigma()`")) {
    # For delta models, use the positive model
    object$family[[2]]
  } else {
    object$family
  }

  family_name <- fam$family

  # Gaussian/lognormal have dispersion/scale parameter
  if (family_name %in% c("gaussian", "lognormal")) {
    # phi = dispersion parameter from TMB report
    tmb_obj <- object$tmb_obj
    sdr <- object$sd_report

    phi_idx <- which(names(tmb_obj$env$last.par.best) == "ln_phi")
    if (length(phi_idx) > 0) {
      ln_phi <- as.numeric(tmb_obj$env$last.par.best[phi_idx])
      return(exp(ln_phi))
    }
  }

  if (family_name == "Gamma") {
    # For Gamma, phi is shape, sigma = 1/sqrt(shape)
    tmb_obj <- object$tmb_obj
    phi_idx <- which(names(tmb_obj$env$last.par.best) == "ln_phi")
    if (length(phi_idx) > 0) {
      ln_phi <- as.numeric(tmb_obj$env$last.par.best[phi_idx])
      shape <- exp(ln_phi)
      return(1 / sqrt(shape))
    }
  }

  if (family_name %in% c("nbinom1", "nbinom2", "censored_nbinom1",
    "censored_nbinom2", "tweedie", "compois")) {
    # For negative binomial, return phi (dispersion parameter)
    tmb_obj <- object$tmb_obj
    phi_idx <- which(names(tmb_obj$env$last.par.best) == "ln_phi")
    if (length(phi_idx) > 0) {
      ln_phi <- as.numeric(tmb_obj$env$last.par.best[phi_idx])
      return(exp(ln_phi))
    }
  }

  # Poisson, binomial don't have dispersion, return 1 (as in glmmTMB)
  if (family_name %in% c("poisson", "binomial", "censored_binomial")) {
    return(1)
  }

  cli_warn("sigma() not implemented for family: {family_name}")
  return(NA_real_)
}
