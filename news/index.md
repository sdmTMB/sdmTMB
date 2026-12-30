# Changelog

## sdmTMB (development version)

- Fix
  [`sdmTMB_cv()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB_cv.md)
  silently pairing observations with the wrong mesh locations if `mesh`
  and `time` were supplied, folds were random (no `fold_ids`), and the
  data weren’t sorted by time. **Rerun affected cross-validations.**
  This affects all versions since at least 0.3.0.
  [\#564](https://github.com/sdmTMB/sdmTMB/issues/564)

- [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md) now
  errors if the coordinates in `mesh` don’t match `data` (e.g., rows
  reordered after
  [`make_mesh()`](https://sdmTMB.github.io/sdmTMB/reference/make_mesh.md))
  or if `weights` doesn’t have one value per row. Previously,
  observations were silently mismatched. **Refit any models that now
  give these errors.**

- Fix [`predict()`](https://rdrr.io/r/stats/predict.html) for random
  slopes on data-dependent terms such as `(1 + scale(x) | g)` or
  `(1 + poly(x, 2) | g)`. Predictions, residuals, and indexes could be
  wrong; fitting was not affected.

- [`predict()`](https://rdrr.io/r/stats/predict.html) now errors for
  missing values in random effect grouping columns and for new levels of
  factor random slopes. Previously, these silently used the first level.
  Use `re_form_iid = NA` to exclude random effects.

- Fix [`update()`](https://rdrr.io/r/stats/update.html) and
  [`compare_deviance()`](https://sdmTMB.github.io/sdmTMB/reference/compare_deviance.md)
  pairing `weights` and `censored_upper` with the wrong rows if rows
  with missing values had been omitted.

- Fix [`ranef()`](https://rdrr.io/pkg/nlme/man/random.effects.html)
  swapping the names of multiple random slopes in a term if they weren’t
  in alphabetical order. `tidy(fit, "ran_vals")` was not affected.

- Fix
  [`spread_sims()`](https://sdmTMB.github.io/sdmTMB/reference/gather_sims.md)
  and
  [`gather_sims()`](https://sdmTMB.github.io/sdmTMB/reference/gather_sims.md):
  `sigma_E` was wrong with `share_range = FALSE`, only the first
  spatially varying coefficient SD was correct, and fixed effects were
  missing with `sdmTMBcontrol(profile = )`. Output now includes
  `range_spatiotemporal` and SDs named like `sigma_Z_depth` (or
  `sigma_Z` if all coefficients share one SD).

- [`simulate()`](https://rdrr.io/r/stats/simulate.html) with `newdata`
  now labels its output as response scale. Previously,
  [`get_range_edge()`](https://sdmTMB.github.io/sdmTMB/reference/get_range_edge.md)
  and
  [`get_index_sims()`](https://sdmTMB.github.io/sdmTMB/reference/get_index_sims.md)
  exponentiated these values.
  [`get_index_sims()`](https://sdmTMB.github.io/sdmTMB/reference/get_index_sims.md)
  now errors for response-scale values unless given a natural-space
  `agg_function` (and `area_function` if areas aren’t all 1). **For
  logged simulations, `get_index_sims(log(x))` now needs
  `attr(x, "link") <- "log"` set on the logged values.**

- [`confint()`](https://rdrr.io/r/stats/confint.html) gains a `model`
  argument for delta models and now respects `parm`. Previously, both
  were silently ignored.

- Fix [`vcov()`](https://rdrr.io/r/stats/vcov.html) returning an empty
  matrix with `reml = TRUE` or `sdmTMBcontrol(profile = )`.
  [`effects::Effect()`](https://rdrr.io/pkg/effects/man/effect.html) now
  works with these models.

- Other
  [`sdmTMB_cv()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB_cv.md)
  changes:

  - Random folds are now balanced across time steps. **The same seed now
    gives different folds**; supply `fold_ids` to reproduce earlier
    ones.

  - Fix `cv_deviance_resid` always being 0 since version 1.2.0.

  - The `use_initial_fit` argument is defunct. It was rarely much
    faster, had to be run before subsequent parallel fits, and added
    code complexity.

  - Fix `weights` and `censored_upper` being mismatched or not found
    when passed through the `...` of a wrapper function.

  - `fold_ids` can have any labels, including in
    [`sdmTMB_stacking()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB_stacking.md),
    and `data` can have a column named `cv_fold`.

  - Invalid fold setups, such as `k_folds = 1`, folds with no rows to
    validate, or missing time values, are now errors.

  - `predictive = "joint"` returns `NA` with a warning, instead of
    stopping, if a fold’s joint precision matrix isn’t positive
    definite.

- The `previous_fit` argument of
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md) is
  defunct. It could also replace fixed values, such as `df` in
  [`student()`](https://sdmTMB.github.io/sdmTMB/reference/families.md),
  and which parameters were estimated. To start from the estimates of a
  previous model `fit`, use
  `control = sdmTMBcontrol(start = fit$parlist[unique(names(fit$model$par))])`.

- [`sanity()`](https://sdmTMB.github.io/sdmTMB/reference/sanity.md) now
  returns `all_ok = TRUE` if
  [`nlminb()`](https://rdrr.io/r/stats/nlminb.html) reached its
  iteration or evaluation limit but all other checks pass, since the
  Newton updates that follow can finish the optimization without
  changing the convergence code. `nlminb_ok` is still `FALSE` in this
  case, so use `all_ok` rather than `all(unlist(sanity(fit)))` to allow
  for it.

- Add
  [`check_laplace()`](https://sdmTMB.github.io/sdmTMB/reference/check_laplace.md)
  to test whether the Laplace approximation is accurate for a fitted
  model. It runs the simulation check of
  [`RTMB::checkConsistency()`](https://rdrr.io/pkg/RTMB/man/TMB-interface.html),
  simulating new random effects and observations from the fit.
  [`RTMB::checkConsistency()`](https://rdrr.io/pkg/RTMB/man/TMB-interface.html)
  previously didn’t work on sdmTMB models: the observations it swaps in
  for simulated ones never reached the likelihood.

- Fix [`predict()`](https://rdrr.io/r/stats/predict.html) and
  `emmeans()` with [`s()`](https://rdrr.io/pkg/mgcv/man/s.html)
  smoothers on a saved model loaded on a different computer or setup
  from the one it was fit on (e.g., fit on Linux and predicted on macOS,
  or after updating R, BLAS, or mgcv). In that case, predictions could
  silently differ from the fitted model. Fitting and predicting in the
  same setup was not affected. Prediction now reuses the smoother
  reparameterization stored at fit time instead of recomputing it.
  Models fit with earlier versions warn only if their smoother matrices
  can’t be reproduced on the current setup; refit those models.
  [\#561](https://github.com/sdmTMB/sdmTMB/issues/561)

- Fix [`predict()`](https://rdrr.io/r/stats/predict.html) erroring with
  data-dependent terms such as
  [`poly()`](https://rdrr.io/r/stats/poly.html) or
  [`scale()`](https://rdrr.io/r/base/scale.html) when `newdata` had too
  few distinct values (e.g., one row). The missing-covariate check
  re-evaluated these terms on `newdata`; it now checks the raw
  variables, as in fitting.

- Fix `emmeans()` with smoothers in the formula. The smoothers were
  previously dropped, so estimated marginal means and their standard
  errors ignored them, and smoothed covariates couldn’t be included in
  the reference grid. Results now match
  [`predict()`](https://rdrr.io/r/stats/predict.html). `emmeans()` also
  now works with an `offset` (EMMs are for an offset of 0 unless
  emmeans’ `offset` is given) and errors for `breakpt()`, `logistic()`,
  `time_varying`, and covariate diffusion terms, which it previously
  silently ignored.

- Smoothers with `by` variables now have linear terms named like
  `sdepth:fyear2011` in
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
  [`print()`](https://rdrr.io/r/base/print.html) instead of
  `sdepth):fyear2011`.

- Fix the names of smoothers’ linear terms in
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
  [`print()`](https://rdrr.io/r/base/print.html) when a model has a `by`
  smoother and a cyclic (`bs = "cc"`) or shrinkage (`bs = "cs"`)
  smoother. They fell back to generic `scovariate-*` names or could be
  attached to the wrong rows.

- The components of delta models can now have different smoothers (and
  different parametric terms with smoothers). Previously, both formulas
  had to be identical if either included a smoother.

- `visreg_delta(model = 1)` now works when the second component uses
  variables the first doesn’t (e.g.,
  `list(y ~ depth, y ~ depth + year)`).

- [`get_index_sims()`](https://sdmTMB.github.io/sdmTMB/reference/get_index_sims.md)
  now returns `log_est` as `log(est)`. It was the mean of the log draws
  while `est` was their median (by default), so `exp(log_est)` did not
  equal `est`.

- [`sdmTMB_simulate()`](https://sdmTMB.github.io/sdmTMB/reference/simulate_new.md)
  no longer draws random smoother wiggles that the user could not
  control. Previously, [`s()`](https://rdrr.io/pkg/mgcv/man/s.html)
  terms got penalized coefficients drawn with SD 1 on every call. They
  are now 0 unless the new `sigma_smooth` argument is supplied, and `B`
  now also takes the coefficients of the smoothers’ linear parts (e.g.,
  `sx`), in the order
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) lists them.

- `sdmTMB_simulate(df = )` now sets the Student-t degrees of freedom. It
  was silently ignored, so simulations used the `df` from
  [`student()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  (or 3). Supplying `df` with a non-Student family is now an error.

- Add
  [`strip_sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/strip_sdmTMB.md)
  to shrink a fitted model before saving it. It removes the cached
  Cholesky factor and the handle to the in-memory RTMB tape, which
  sdmTMB rebuilds as needed, and optionally the joint precision matrix.
  For the `pcod` spatiotemporal example this cuts the saved file roughly
  in half.

- [`spread_sims()`](https://sdmTMB.github.io/sdmTMB/reference/gather_sims.md)
  and
  [`gather_sims()`](https://sdmTMB.github.io/sdmTMB/reference/gather_sims.md)
  now recompute the joint precision matrix if the fit doesn’t have it
  (as `predict(..., nsim = )` already did), and now work for models
  without random effects by sampling from the fixed-effect covariance
  matrix.

- Fitted models no longer carry the environment they were fit in.
  Formulas and terms kept a reference to the calling frame, so a model
  fit inside a function, loop, or
  [`lapply()`](https://rdrr.io/r/base/lapply.html) call saved everything
  in that frame (data, other fits) along with it. The stored formulas
  now keep only the non-data objects they refer to (e.g., `k` in
  `poly(x, k)`). `emmeans()` now uses the data stored in the fit instead
  of looking up the `data` argument again.

- Add `breakpt(x, positive = TRUE)` to constrain a break-point slope to
  be positive. The slope is estimated in log space, but
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html),
  [`profile_breakpt()`](https://sdmTMB.github.io/sdmTMB/reference/profile_breakpt.md),
  priors, and `sdmTMB_simulate(threshold_coefs = )` use the slope
  itself. Existing `breakpt(x)` models are unchanged. With
  `positive = TRUE`,
  [`profile_breakpt()`](https://sdmTMB.github.io/sdmTMB/reference/profile_breakpt.md)
  refits any profile fit whose slope ends up near 0 or very large,
  starting from a moderate slope, and keeps the better fit. Otherwise a
  fit with a slope near 0 could be carried from one cutpoint to the next
  and hide a better fit with a positive slope.

- **The C++ TMB backend has been removed; all models use RTMB**, which
  has been the default since 1.2.0. sdmTMB no longer contains compiled
  code, so installing it from source no longer needs a C++ compiler, and
  it installs much faster. Results on the default path don’t change.
  `sdmTMBcontrol(backend = )` and `sdmTMBcontrol(normalize = )` are
  deprecated and ignored (with a warning), and
  `options(sdmTMB.backend = "tmb")` is ignored with a warning. Models
  saved after being fit with the TMB backend can no longer be used and
  give an error asking you to refit them; models fit with RTMB still
  load. To compare against the TMB backend, use sdmTMB 1.2.0.

- Models with penalized smoothers now store the effective degrees of
  freedom (EDF) of each smoother, calculated as in mgcv, in
  `fit$smooth_edf`. They’re shown in
  [`print()`](https://rdrr.io/r/base/print.html) and in a new `edf`
  column of `tidy(fit, "ran_pars")`. The calculation reuses the
  inner-problem Cholesky factor, so it costs roughly one inner Newton
  step plus two gradient evaluations per linear coefficient.
  [`print()`](https://rdrr.io/r/base/print.html) now always shows them
  and no longer has an `edf` argument, which previously showed
  `cAIC(fit, what = "EDF")`. Unlike those values, these include the
  smoother’s unpenalized null space and integrate over the fixed
  effects, and so match
  [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html).

- Fix
  [`make_mesh()`](https://sdmTMB.github.io/sdmTMB/reference/make_mesh.md)
  with `cutoff` and `convex` or `concave`, which built the mesh from the
  boundary only and dropped the data locations. Meshes built with these
  arguments will change. Also fix the documented default `fmesher_func`
  and a stale error message about `n_knots`.

- [`make_mesh()`](https://sdmTMB.github.io/sdmTMB/reference/make_mesh.md)
  now warns if any data locations fall outside the mesh. Those
  observations get no spatial or spatiotemporal random effect. This can
  happen with a supplied `mesh` that doesn’t cover the data, but also
  with coarse meshes from
  [`make_mesh()`](https://sdmTMB.github.io/sdmTMB/reference/make_mesh.md)
  itself (e.g., few k-means knots or a large `cutoff`), since the mesh
  only spans the convex hull of its vertices.

- [`make_mesh()`](https://sdmTMB.github.io/sdmTMB/reference/make_mesh.md)
  with `type = "kmeans"` now caps `n_knots` at the number of unique
  locations, avoiding a
  [`kmeans()`](https://rdrr.io/r/stats/kmeans.html) error with repeated
  locations, and no longer changes the global random seed.

- [`make_mesh()`](https://sdmTMB.github.io/sdmTMB/reference/make_mesh.md)
  now checks `xy_cols` up front and warns about large negative
  coordinates as well as large positive ones.

- [`sanity()`](https://sdmTMB.github.io/sdmTMB/reference/sanity.md) now
  prints a message if a range is less than half the median triangle edge
  length near the data, since the mesh can’t resolve such a field. This
  doesn’t affect `range_ok` or `all_ok`, since such a fit can still have
  converged. The existing check for overly large ranges now also applies
  to `range_min` and `range_max` with `anisotropy = TRUE`, where it was
  previously skipped. This can change `all_ok` for existing models.

- [`cAIC()`](https://sdmTMB.github.io/sdmTMB/reference/cAIC.md) can now
  compare several models, like
  [`AIC()`](https://rdrr.io/r/stats/AIC.html): `cAIC(fit1, fit2)`
  returns a data frame with the effective degrees of freedom and cAIC
  for each model. `what` now comes after `...` and must be named, e.g.
  `cAIC(fit, what = "EDF")`.
  [`cAIC()`](https://sdmTMB.github.io/sdmTMB/reference/cAIC.md) also
  works on
  [`profile_breakpt()`](https://sdmTMB.github.io/sdmTMB/reference/profile_breakpt.md)
  output, counting the profiled cutpoint as a parameter.

- Fix [`cAIC()`](https://sdmTMB.github.io/sdmTMB/reference/cAIC.md) with
  `sdmTMBcontrol(profile = TRUE)`, which left the profiled fixed effects
  out of the degrees of freedom, and evaluate
  [`cAIC()`](https://sdmTMB.github.io/sdmTMB/reference/cAIC.md) at the
  mode rather than wherever the objective was last evaluated, which
  could change the result after other calls on the fit.

- Model fits saved with sdmTMB versions before 1.2.0 are no longer
  supported. [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html),
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html),
  [`print()`](https://rdrr.io/r/base/print.html),
  [`get_index()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md),
  and other methods now give an error asking you to refit.

- `sdmTMB(do_index = TRUE)`, and its `predict_args` and `index_args`,
  are now defunct and give an error. Fit the model and then pass it with
  `newdata` to
  [`get_index()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md),
  [`get_cog()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md),
  [`get_eao()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md),
  or
  [`get_weighted_average()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md).
  `newdata` is now required when these functions are given a fitted
  model, including models fit earlier with `do_index = TRUE`.

- Fix `b` priors in delta models with a list of formulas. The priors
  were sized from the first component but also applied to the second,
  which crashed R (TMB backend) or gave an obscure error (RTMB backend)
  when the second component had fewer coefficients, and silently applied
  priors to the wrong coefficients when the components had different
  covariates. Since `b` priors apply to both components,
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md) now
  gives an error unless both components have the same fixed-effect
  columns. For priors on one component’s coefficients, use
  `sdmTMBpriors(custom = )` with `par$b_j` or `par$b_j2`.

- Fix threshold terms being matched by substring. A covariate whose name
  contained `breakpt` or `logistic` (e.g., `logistic_x`) was treated as
  a threshold term, and combining `breakpt()` with `logistic()` silently
  dropped one of them. Only `breakpt()` and `logistic()` calls are now
  threshold terms, and more than one threshold term is an error.

- Fix threshold terms in delta models with a list of formulas. Only the
  first formula’s threshold term was read, so a threshold term in only
  the second formula was dropped, a threshold term in only the first was
  also applied to the second, and a different threshold covariate in the
  second formula was ignored. Every component must now have the same
  threshold term; otherwise
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md)
  gives an error.

- Fix the refit after `collapse_spatial_variance` or
  `collapse_spatiotemporal_ar1` collapses a field when rows with missing
  values were omitted. `weights`, `offset`, and a vector
  `censored_upper` were not subset to the remaining rows, so they were
  misaligned with the data (or, for `censored_upper`, the refit failed).

- `multiphase = TRUE` (the default) now respects `control$map` and
  `control$start`. Previously, the first phase ignored them, so a
  parameter fixed with `map` but not given a `start` value was fixed at
  its first-phase estimate rather than 0, and the first phase didn’t
  start from the `start` values. User `start` values still take
  precedence over first-phase estimates. The first phase also now
  handles `profile = TRUE` correctly.

- Fix starting values for models with an inverse link
  ([`gaussian()`](https://rdrr.io/r/stats/family.html),
  [`Gamma()`](https://rdrr.io/r/stats/family.html), or
  [`student()`](https://sdmTMB.github.io/sdmTMB/reference/families.md))
  that include smoothers or random intercepts, which previously failed
  with an error.

- [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md) now
  gives a clear error when `formula`, `spatial`, `spatiotemporal`, or
  `share_range` is a list whose length doesn’t match the number of model
  components. Previously, extra elements were silently ignored or the
  error was cryptic.

- Add
  [`profile_breakpt()`](https://sdmTMB.github.io/sdmTMB/reference/profile_breakpt.md)
  to estimate the cutpoint of a `breakpt()` term by profile likelihood,
  with a confidence interval, and refit the model at the best cutpoint.
  Estimating the cutpoint directly with
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md) can
  stop at the wrong cutpoint while reporting convergence, and its
  standard error for the cutpoint is not reliable, because the
  likelihood is not smooth in the cutpoint.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) on the output
  shows the profile likelihood and interval, and
  [`AIC()`](https://rdrr.io/r/stats/AIC.html) on the output counts the
  cutpoint as a parameter.
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md) now
  points to
  [`profile_breakpt()`](https://sdmTMB.github.io/sdmTMB/reference/profile_breakpt.md)
  with a message whenever it estimates a `breakpt()` cutpoint directly,
  and [`sanity()`](https://sdmTMB.github.io/sdmTMB/reference/sanity.md)
  flags such fits.
  [`profile_breakpt()`](https://sdmTMB.github.io/sdmTMB/reference/profile_breakpt.md)
  doesn’t support delta models, so for them the message and
  [`sanity()`](https://sdmTMB.github.io/sdmTMB/reference/sanity.md) give
  other advice.

- Warn about a mismatch between the sdmTMB version a model was fit with
  and the installed version whenever a saved model is reloaded (e.g., by
  [`print()`](https://rdrr.io/r/base/print.html),
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html), or
  [`simulate()`](https://rdrr.io/r/stats/simulate.html)), not only in
  [`predict()`](https://rdrr.io/r/stats/predict.html).
  [\#534](https://github.com/sdmTMB/sdmTMB/issues/534)

- `mesh` can now be omitted from
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md) (or
  set to `NULL`), in which case `spatial` and `spatiotemporal` default
  to `"off"`. Models with only fixed effects, smoothers, random
  intercepts, or time-varying coefficients no longer need
  `spatial = "off"` and `spatiotemporal = "off"` or a placeholder mesh.
  Explicitly requesting spatial, spatiotemporal, or spatially varying
  fields without a mesh is an error. This also lets
  [`sdmTMB_cv()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB_cv.md)
  run without a mesh.

- Fix a segfault when using
  [`sdmTMB_cv()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB_cv.md)
  fold models (e.g., via `print(cv)`) after running in parallel with a
  [`future::plan()`](https://future.futureverse.org/reference/plan.html)
  or after saving and reloading the cross-validation object. Reloaded
  models are now retaped before being evaluated.

- [`compare_deviance()`](https://sdmTMB.github.io/sdmTMB/reference/compare_deviance.md)
  now accepts a sequence of models, ordered from most to least complex,
  and reports the deviance explained by each relative to the last model
  plus the gain over the next simpler model (e.g., the gain from adding
  a spatial random field). The output now has one row per model (columns
  `model`, `deviance`, `deviance_explained`, `gain`), and the refitted
  reduced model is no longer returned as an attribute. Models after the
  first can be set up with `do_fit = FALSE` to avoid fitting them twice,
  and refits are warm started from each model’s estimates.

- Add the
  [`compois()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  Conway-Maxwell-Poisson family, parameterized by its mean, for
  underdispersed (or overdispersed) counts.

- [`dharma_residuals()`](https://sdmTMB.github.io/sdmTMB/reference/dharma_residuals.md)
  now passes the mean of the simulations as the predicted response to
  DHARMa by default rather than
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html). With
  `type = "mle-mvn"` simulations,
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) conditions on
  the random effect modes rather than the sampled draw, which made
  [`DHARMa::testDispersion()`](https://florianhartig.github.io/DHARMa/reference/testDispersion.html)
  indicate underdispersion for correct models.
  [\#554](https://github.com/sdmTMB/sdmTMB/issues/554)

- [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md) now
  warns about non-integer responses for count families including the
  positive component of delta models.

- [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md) now
  warns when `time_varying_type = "rw"` (the default) is combined with
  `time_varying` terms that overlap with the fixed effects in `formula`,
  which makes the model unidentifiable. This includes implicit overlaps
  such as `formula = y ~ 0 + factor(x)` with `time_varying = ~ 1`. The
  warning suggests `time_varying_type = "rw0"`.

- `predict(..., nsim = n, allow_new_levels = "sample")` draws the random
  effects of IID grouping levels not seen in fitting from their
  estimated (multivariate) normal distribution in each draw, so
  predictions can include variation among levels (e.g., a new site).
  Fitted levels keep their usual draws.
  [\#553](https://github.com/sdmTMB/sdmTMB/issues/553)

- Predicting with a new level of one IID random effect grouping factor
  no longer drops the other grouping factors’ random effects for those
  rows (e.g., a new `site` with a fitted `year` in
  `(1 | site) + (1 | year)`).
  [\#558](https://github.com/sdmTMB/sdmTMB/issues/558)

- [`predict()`](https://rdrr.io/r/stats/predict.html) with `newdata` now
  uses the fitted random effects when a grouping column was not a factor
  in fitting (e.g., `(1 | year)` with an integer `year`). These rows
  previously all got a random effect value of 0 with a warning. Grouping
  columns in `newdata` must still be factors.

- Fix the anisotropic ranges reported by
  [`print()`](https://rdrr.io/r/base/print.html),
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html)
  (`range_min`, `range_max`), and
  [`plot_anisotropy()`](https://sdmTMB.github.io/sdmTMB/reference/plot_anisotropy.md),
  and the arrows in
  [`plot_anisotropy2()`](https://sdmTMB.github.io/sdmTMB/reference/plot_anisotropy.md).
  These scaled the range by the eigenvalues of `H` rather than their
  square roots, so the reported major to minor axis ratio was the square
  of the true ratio. Fitted models are unchanged.

- `tidy(effects = "ran_pars")` now reports standard errors and
  confidence intervals for the anisotropic `range_min` and `range_max`
  with the RTMB backend, by the delta method on the log scale. They are
  unreliable when the anisotropy is weakly identified and `NA` at exact
  isotropy.

- `offset` in
  [`predict.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/predict.sdmTMB.md)
  and
  [`get_index()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  can now be a single value that is recycled across all rows of
  `newdata`.

- The message when predicting on `newdata` from a model fit with an
  offset but without supplying `offset` has been clarified and is now
  shown once per session. It is no longer triggered by
  [`get_index()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md),
  which uses an offset of 0 by default. Set `offset = 0` to silence it.

## sdmTMB 1.2.0

CRAN release: 2026-10-16

### Breaking changes

- Removed the previously deprecated `delta_poisson_link_gamma()` and
  `delta_poisson_link_lognormal()`. Use
  `delta_gamma(type = "poisson-link")` or
  `delta_lognormal(type = "poisson-link")`.

- Removed the previously deprecated `extract_mcmc()` and
  `add_barrier_mesh()` functions; use the versions in sdmTMBextra. Also
  removed the previously deprecated `previous_fit` argument of
  [`simulate_new()`](https://sdmTMB.github.io/sdmTMB/reference/simulate_new.md)
  (use
  [`simulate.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/simulate.sdmTMB.md)).

- [`sdmTMB_cv()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB_cv.md)
  now scores held-out data with a predictive density integrated over the
  approximate posterior of the random effects (`predictive = "mle-mvn"`)
  instead of at their estimated values (`"mle-eb"`).
  `predictive = "joint"` also integrates over the fixed effects and
  variance parameters. `nsim` sets the number of draws per fold, so
  `sum_loglik` now depends on the random seed. The `"mle-eb"` values are
  always returned in `cv_loglik_mle_eb` and `sum_loglik_mle_eb`. Random
  field uncertainty on out-of-sample predictions generally increases
  with more spatial knots, so it becomes increasingly important to
  account for random field uncertainty at finer mesh resolutions and
  it’s particularly important for comparing across mesh resolutions.

- [`get_index_split()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  now defaults to `bias_correct = TRUE`, matching
  [`get_index()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md).

- `predict(allow_new_levels = FALSE)` now gives an error for new levels
  of a random effect grouping factor, as in lme4 and glmmTMB. Previously
  it gave the same warning as the default (`NULL`).

- The arguments of
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md)
  after `family` are reordered into groups: core model,
  observation-level adjustments, field configuration, additional model
  structure, specialized response options, estimation, and deprecated
  arguments. Code that passes arguments after `family` by position must
  name them.

- Censoring bounds for
  [`censored_poisson()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  and
  [`censored_betabinomial()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  are now supplied with the `censored_upper` argument of
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md),
  which also accepts a column name in `data`. The `censored_upper`
  argument of
  [`sdmTMBcontrol()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMBcontrol.md)
  has been removed. Use `Inf` instead of `NA` for no upper bound; `NA`
  is deprecated and is treated as `Inf` with a warning.
  [`get_censored_upper()`](https://sdmTMB.github.io/sdmTMB/reference/get_censored_upper.md)
  now caps the bounds at the number of hooks. This also fixes
  [`sdmTMB_cv()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB_cv.md)
  misaligning the bounds with the data when folds were assigned randomly
  with a `time` column.

- [`predict.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/predict.sdmTMB.md)
  now errors for `type = "response"` with `se_fit = TRUE` (previously a
  warning, with link-scale output) and with a `sims_var` other than
  `"est"`. Use `type = "link"` for standard errors or `nsim` for
  response-scale uncertainty. `sims_var` accepts only `"est"`,
  `"omega_s"`, `"zeta_s"`, `"epsilon_st"`, `"est_rf"`, and
  `"est_non_rf"`; use `return_tmb_report = TRUE` with `nsim` for other
  reported variables.

- `diffusion(x) + time_lag(x)` in `nonlocal_formula` now fits one
  stationary joint space–time distributed-lag operator with one
  coefficient. Temporal persistence is constrained to be non-negative.
  The temporal parameter is estimated as `log_kappaT_nl` (equal to
  `logit(rhoT)`) rather than `kappaT_nl_raw`,
  [`sdmTMB_simulate()`](https://sdmTMB.github.io/sdmTMB/reference/simulate_new.md)
  requires `0 < lags_rhoT < 1`, and the derived summaries are named
  `MSDK` and `RMSDK` rather than `MSD` and `RMSD`.

- [`time_lag()`](https://sdmTMB.github.io/sdmTMB/reference/nonlocal_terms.md)
  now starts from a stationary state by default (the covariate is
  assumed to have held at its first time slice); use `start = "zero"`
  for the previous behaviour, which matches Thorson et al. (2026).

- `spatial_varying` now respects its own model matrix, and the
  `(Intercept)` column is dropped only when `spatial = "on"`. For
  `spatial = "off", spatial_varying = ~ 1 + factor`, the model now fits
  a genuine intercept field plus `K - 1` deviation fields instead of
  omitting the reference field, with a one-time warning. The
  `svc-factor-models` article clarifies how `spatial`,
  `spatial_varying`, and the intercept of the `spatial_varying` design
  matrix interact.

- For
  [`truncated_nbinom1()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  and
  [`truncated_nbinom2()`](https://sdmTMB.github.io/sdmTMB/reference/families.md),
  `phi` now comes from each fit’s own parameters rather than the family
  object, so calling `family$linkinv()` directly for these families
  requires `phi`.

- The experimental `epsilon_model` and `epsilon_predictor` options are
  removed and now error. File an issue if you’re interested in using
  this functionality and we can consider adding it back.

### New features

- **RTMB is now the default backend.** The model code is written in R
  (via RTMB) with about 50% fewer lines, and gives the same results as
  the TMB backend in all our tests, although simulated values differ
  between backends for the same seed. The TMB backend is retained for
  now but will eventually be dropped. To keep using it, set
  `control = sdmTMBcontrol(backend = "tmb")` per fit or
  `options(sdmTMB.backend = "tmb")` per session. The move uncovered
  several bugs, which are fixed as listed below, and allowed for
  optimization of the model. Speedups relative to sdmTMB 1.1.0 on an
  example model with the built-in `pcod` dataset:

  - fitting: 1.2x
  - [`predict()`](https://rdrr.io/r/stats/predict.html): 13.5x
  - `get_index(bias_correct = FALSE)`: 10.4x
  - `get_index(bias_correct = TRUE)`: 1.5x
  - `simulate(nsim = 400)`: 1.9x
  - `project(nsim = 400)` (30-year AR1 projection): 9.3x

- [`simulate_new()`](https://sdmTMB.github.io/sdmTMB/reference/simulate_new.md)
  now works with areal SAR/CAR models: pass an areal domain from
  [`make_areal_domain()`](https://sdmTMB.github.io/sdmTMB/reference/make_areal_domain.md)
  as `mesh`, set `spatial_model = "sar"` or `"car"`, and supply
  `rho_sar` or `alpha_car` instead of `range`.
  [\#552](https://github.com/sdmTMB/sdmTMB/issues/552)

- Added
  [`lognormal_prior()`](https://sdmTMB.github.io/sdmTMB/reference/priors.md)
  as an option for `sdmTMBpriors(sigma_V = ...)` priors on time-varying
  coefficient SDs.

- [`simulate.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/simulate.sdmTMB.md)
  gains a `simulate_re` argument to choose which random effects are
  simulated as new (any of `"spatial"`, `"spatiotemporal"`,
  `"spatial_varying"`, `"group_re"`, `"time_varying"`). Random effects
  not named are held at their empirical Bayes estimates
  (`type = "mle-eb"`) or at an approximate posterior draw
  (`type = "mle-mvn"`). For example, `simulate_re = "spatiotemporal"`
  with `type = "mle-mvn"` holds the spatial fields at one posterior draw
  while simulating new spatiotemporal fields.

- Add custom priors for the RTMB backend:
  `sdmTMBpriors(custom = function(par, theta) ...)` adds arbitrary log
  densities on raw (`par`) or natural-scale (`theta`) parameters,
  including random effects, to the joint objective. With
  `bayesian = TRUE`, `custom_log_jacobian` supplies the matching
  Jacobian adjustment. New
  [`get_prior_parameters()`](https://sdmTMB.github.io/sdmTMB/reference/get_prior_parameters.md)
  lists the available parameters and
  [`get_prior_densities()`](https://sdmTMB.github.io/sdmTMB/reference/get_prior_parameters.md)
  evaluates the terms at the estimates. See the new vignette “Custom
  priors and penalties”.

- Add experimental multi-family models, where each row of the data can
  use a different observation family (e.g., binomial, count, and
  delta-lognormal data in one model with shared fields). Supply a named
  list to `family` and name the column mapping rows to families with
  `distribution_column`. See the new multi-family vignette/article.

- Add
  [`ordbeta()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  for ordered beta regression (Kubinec 2023), an alternative to
  zero-one-inflated beta for continuous data on `[0, 1]` with point
  masses at 0 and 1
  ([\#515](https://github.com/sdmTMB/sdmTMB/issues/515)). Response-scale
  predictions and indices include the point masses.

- Add
  [`censored_betabinomial()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  for censored beta-binomial counts, e.g., to account for hook
  competition in hook-and-line surveys with the number of hooks as the
  number of trials. It uses `sdmTMB(censored_upper = ...)` like
  [`censored_poisson()`](https://sdmTMB.github.io/sdmTMB/reference/families.md),
  with `Inf` meaning censoring between the observed count and the number
  of trials. It needs the RTMB backend. The likelihood sums the shorter
  of each interval and its complement, with a precision check and
  fallback to the direct sum after fitting
  (`sdmTMBcontrol(censored_method = "direct")` forces the direct sum).
  See the new article “Accounting for hook competition with censored
  count models”.

- Add
  [`censored_binomial()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  for censored binomial counts. It works like
  [`censored_betabinomial()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  (RTMB backend, number of trials via `weights`). With
  `link = "cloglog"` and an observation-level random intercept, it is a
  Poisson-lognormal model of the per-hook catch rate with at most one
  fish per hook, so `get_index(derived_link = "log")` is proportional to
  the mean catch rate.

- Add
  [`censored_nbinom1()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  and
  [`censored_nbinom2()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  for censored negative binomial counts (RTMB backend). They use
  `sdmTMB(censored_upper = ...)` like
  [`censored_poisson()`](https://sdmTMB.github.io/sdmTMB/reference/families.md),
  with no upper limit on the count, e.g., for catch without hook
  competition with an offset of log hooks.

- Add the `dispformula` argument to
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md) for
  modelling the observation dispersion parameter with fixed-effect
  predictors. It is not supported for multi-family models or truncated
  negative binomial families.

- Add
  [`compare_deviance()`](https://sdmTMB.github.io/sdmTMB/reference/compare_deviance.md)
  for deviance explained (a pseudo-R^2) relative to a simpler model.

- Add a [`loo::elpd()`](https://mc-stan.org/loo/reference/elpd.html)
  method for
  [`sdmTMB_cv()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB_cv.md)
  output so models can be compared with
  [`loo::loo_compare()`](https://mc-stan.org/loo/reference/loo_compare.html),
  including a standard error of the difference. See
  [`?sdmTMB_cv`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB_cv.md)
  for an example.

- Add deviance residuals and
  [`deviance()`](https://rdrr.io/r/stats/deviance.html) for
  [`gengamma()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  and
  [`censored_poisson()`](https://sdmTMB.github.io/sdmTMB/reference/families.md).

- Add
  [`make_zero_one_map()`](https://sdmTMB.github.io/sdmTMB/reference/make_zero_one_map.md)
  for categories (e.g., year factors) where the response is all zeros or
  ones. [\#386](https://github.com/sdmTMB/sdmTMB/issues/386)

- Add `sample_fe` argument to
  [`predict.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/predict.sdmTMB.md).
  With `nsim > 0` and `sample_fe = FALSE`, fixed effects are held at
  their estimates and only random effects are drawn.

- [`get_index()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md),
  [`get_cog()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md),
  [`get_eao()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md),
  and
  [`get_weighted_average()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  can now take a fitted model and prediction grid directly, e.g.,
  `get_index(fit, newdata = grid)`. These functions and
  [`get_index_split()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  also gain an `offset` argument.

- [`project()`](https://sdmTMB.github.io/sdmTMB/reference/project.md)
  gains `sample_fe`, `sample_historical_re`, and `sample_future_re`
  arguments to separate parameter uncertainty, historical latent state
  uncertainty, and future process variation, and a `future_re` argument
  for including (the default), zeroing, or fixing future spatiotemporal
  and time-varying effects. Projections are faster when `newdata`
  repeats spatial locations across time, and
  [`project()`](https://sdmTMB.github.io/sdmTMB/reference/project.md)
  now keeps only the simulated values it returns, which more than halves
  peak memory use with many simulations.

- `sdmTMB_cv(lfo = TRUE)` now supports delta/hurdle families.

- Add opt-in `collapse_spatiotemporal_ar1` and `collapse_ar1_threshold`
  controls to simplify spatiotemporal AR1 fields to IID or random-walk
  fields when the estimated correlation is near zero or one.

- Covariate diffusion handles non-local covariates better: time-indexed
  formulas are distinguished, external grids are supported for
  prediction and cross-validation, and insufficient grid coverage gives
  clear errors.

- Covariate diffusion’s `kappaS_nl` now starts at a value scaled to the
  data’s spatial extent and `log_kappaS_nl` is bounded by default, which
  avoids degenerate over-smoothed fits. Override the bounds with `lower`
  or `upper` in
  [`sdmTMBcontrol()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMBcontrol.md).

### Bug fixes: statistical and likelihood

- Fixed wrong gradients for
  [`censored_poisson()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  (and other censored count families) when `censored_upper` had
  non-integer values. Bounds are now rounded down, as documented, when
  the model is set up.

- Simulating new correlated random intercepts and slopes, e.g.,
  `(1 + x | g)`, with `simulate(re_form = ~0)` on the TMB backend no
  longer gives an error.

- Rows with missing values in the response or any variable the model
  uses (including `weights` and `offset`) are now omitted before
  fitting, as with `na.omit` in
  [`glm()`](https://rdrr.io/r/stats/glm.html), with a message unless
  `silent = TRUE`. Previously, such rows were not removed from the
  spatial, temporal, random-effect, and spatially varying inputs, so
  later rows were matched to the wrong locations and times and fits were
  silently incorrect.
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html), and
  [`sdmTMB_cv()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB_cv.md)
  now work for these fits, and the fitted object’s `data` holds the rows
  used.

- [`sdmTMB_simulate()`](https://sdmTMB.github.io/sdmTMB/reference/simulate_new.md)
  now errors if `sigma_E` has more than one value, which previously
  silently simulated a constant SD.

- [`truncated_nbinom1()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  and
  [`truncated_nbinom2()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  now error on a response of zero in non-delta models instead of
  reporting convergence with an infinite objective.

- Fix three bugs in priors.
  [`normal()`](https://sdmTMB.github.io/sdmTMB/reference/priors.md)
  priors on `b` used the standard deviations as variances; a single `b`
  prior with multiple coefficients was silently dropped and is now
  applied to every coefficient; and with `bayesian = TRUE` the Jacobian
  for
  [`pc_matern()`](https://sdmTMB.github.io/sdmTMB/reference/priors.md)
  priors was incorrect.

- Fix several other statistical bugs in both backends:

  - [`ordbeta()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
    cutpoints are now constrained to be ordered.
  - [`gengamma()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
    returns a `NaN` likelihood where its mean does not exist.
  - A `matern_st`
    [`pc_matern()`](https://sdmTMB.github.io/sdmTMB/reference/priors.md)
    prior with a shared range no longer drops its range term when there
    is no `matern_s` prior.
  - With `bayesian = TRUE`, the `threshold_logistic_s95` prior includes
    its Jacobian adjustment.
  - Response means without observation error (e.g.,
    `simulate(observation_error = FALSE)`) are now expectations for the
    beta-binomial, truncated negative binomial, mixture, and ordered
    beta families.
  - [`get_eao()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
    weights density by area.
  - `sigma_V` priors are no longer applied twice in delta models.

- Fix
  [`censored_poisson()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  likelihoods and gradients, which since sdmTMB 0.4.0 evaluated the
  censored CDF terms at the starting values. Log likelihoods are also
  now computed on the log scale, avoiding `-Inf` for observations far in
  the tails.

- Fix `time_varying` models with more than one column (e.g., `~ 1 + x`),
  where estimated `b_rw_t` and `sigma_V` for all but the last term were
  shrunk. Fitted values and predictions are unchanged, but the log
  likelihood (and therefore AIC) shifts relative to earlier versions, so
  don’t compare these across versions.

- Fix covariate diffusion with
  [`diffusion()`](https://sdmTMB.github.io/sdmTMB/reference/nonlocal_terms.md)
  but no
  [`time_lag()`](https://sdmTMB.github.io/sdmTMB/reference/nonlocal_terms.md)
  in `nonlocal_formula`. The time column of the nonlocal grid was
  ignored, so the diffused covariate was zero in every time slice after
  the first and the fit was silently wrong.

- Fix `student(link = "inverse")`, which errored (“illegal `family`
  argument”) while computing starting values.

- Fix `breakpt()` likelihoods and gradients after the cutpoint moves
  from its starting value in the TMB backend.

- Fix
  [`ordbeta()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  simulation, which understated ones and the mean. The likelihood was
  unaffected.

- Fix TMB-backend simulation of AR1 and RW spatiotemporal fields with a
  barrier mesh, which had the wrong variance.

- Fix deviance and deviance residuals: they now include observation
  weights, binomial residuals work for responses with more than one
  trial,
  [`nbinom1()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  uses the saturated model with `phi` fixed, and Poisson-link delta
  encounter residuals are negative for zeros.

- Fix `sdmTMB_cv(lfo = TRUE)` log likelihoods for lognormal models,
  which omitted a logarithm.

- Mixture-family predictions now respect non-log links and
  population-level predictions (`re_form = NA`).

- Fix delta models with `spatial_varying` where a component has
  `spatial = "off"` (e.g., `spatial = list("on", "off")`). That
  component’s spatially varying coefficient fields entered the model
  without a random field penalty and with an unidentified SD parameter.
  They now have a random field density and their own estimated range.

### Bug fixes: prediction, indices, and other

- [`simulate()`](https://rdrr.io/r/stats/simulate.html) with `newdata`
  now uses the covariate-diffusion field built from `newdata` (or
  `nonlocal_newdata`) rather than the fitted one.

- Response-scale [`predict()`](https://rdrr.io/r/stats/predict.html)
  draws (`nsim` or `mcmc_samples`) now use each draw’s ordered-beta
  cutpoints and truncated-NB dispersion instead of the fitted estimates.

- [`compare_deviance()`](https://sdmTMB.github.io/sdmTMB/reference/compare_deviance.md)
  now errors if the models use different likelihood `weights` or
  `censored_upper` bounds.

- `tidy(effects = "ran_vals")` for delta models with `time_varying`
  coefficients now labels each row with the correct `model` component.
  It was returning both components labelled with the requested `model`.
  As with IID random effects, both components are returned regardless of
  `model`.

- `tidy(effects = "ran_pars")` again reports `sigma_V`, the SD of
  time-varying coefficients, for all `time_varying_type` values. It was
  being silently dropped, and AR1 time-varying models were skipped
  entirely. With more than one time-varying coefficient, the `sigma_V`
  and `rho_time` terms are now labelled with their coefficient,
  e.g. `sigma_V[depth_scaled]` and `rho_time[depth_scaled]`.

- [`sanity()`](https://sdmTMB.github.io/sdmTMB/reference/sanity.md) no
  longer warns (“no non-missing arguments to min”) for non-spatial
  models fit without a mesh.

- [`get_cog()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  now errors informatively for areal (SAR/CAR) models instead of
  returning a centre of gravity of zero.

- The `type` column returned by
  [`get_eao()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  is now `"eao"` instead of the misspelled `"eoa"`.

- The `silent` argument of
  [`get_index()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md),
  [`get_cog()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md),
  [`get_eao()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md),
  and
  [`get_weighted_average()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  was ignored and now controls TMB’s output.

- [`get_index()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md),
  [`get_cog()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md),
  and
  [`get_eao()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  now honour `predict_args = list(re_form = NA)` for single-component
  models. Previously the random fields were always included unless the
  model was a delta model.

- [`predict.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/predict.sdmTMB.md)
  without `newdata` now returns the same values as
  `predict(fit, newdata = fit$data, offset = fit$offset)`. Previously,
  `est_non_rf` left out smoothers and the offset, `est_rf` left out
  spatially varying coefficient terms, and `est` for mixture families
  lacked the mixture-mean adjustment. The fitted offset is now used for
  all prediction types when `offset = NULL` (previously it was 0 for
  delta models and internally rebuilt predictions)
  ([\#274](https://github.com/sdmTMB/sdmTMB/issues/274)). Set
  `offset = 0` for predictions at an offset of 0.

- Fix
  [`predict.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/predict.sdmTMB.md)
  with `newdata` for `spatial_varying`, `time_varying`, and
  `dispformula` terms with data-dependent transformations such as
  [`poly()`](https://rdrr.io/r/stats/poly.html). The fitted encoding is
  now saved with the model and reused, and new factor levels or missing
  values give an informative error. Refit models from earlier versions
  for exact reproduction.

- Fix
  [`predict.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/predict.sdmTMB.md)
  with `newdata = NULL` ignoring `return_tmb_report`, `return_tmb_data`,
  and `nonlocal_newdata`.

- Draws from
  [`predict.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/predict.sdmTMB.md)
  (`nsim` or `mcmc_samples`) now honour `re_form = NA`. Population-level
  predictions also order columns as full predictions do, and `newdata`
  coordinate columns are no longer dropped for non-spatial models.

- Fix response-scale `est1` and `est2` from
  [`predict.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/predict.sdmTMB.md)
  for Poisson-link delta models with a nonzero offset.

- Fix `type = "response"` predictions for
  [`truncated_nbinom1()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  and
  [`truncated_nbinom2()`](https://sdmTMB.github.io/sdmTMB/reference/families.md),
  which used the starting value of `phi`.

- Fix `residuals(type = "response")` for
  [`truncated_nbinom1()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  and
  [`truncated_nbinom2()`](https://sdmTMB.github.io/sdmTMB/reference/families.md),
  which subtracted the untruncated mean.

- Fix randomized quantile residuals for zero observations with
  [`betabinomial()`](https://sdmTMB.github.io/sdmTMB/reference/families.md),
  which were all set to the same value.

- Fix calling the index functions directly on a `do_index = TRUE` fit:
  [`get_index()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  now honours `area`, and
  [`get_eao()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md),
  [`get_weighted_average()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md),
  and
  [`get_cog()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  no longer error
  ([\#549](https://github.com/sdmTMB/sdmTMB/issues/549)).

- Fix `sdmTMBcontrol(suppress_nlminb_warnings = TRUE)`, which previously
  had no effect.

- The “Maximum final gradient” convergence warning now considers the
  absolute value of the gradients; large negative gradients were
  previously ignored.

- Make extra optimization more robust.
  [`run_extra_optimization()`](https://sdmTMB.github.io/sdmTMB/reference/run_extra_optimization.md)
  now updates the parameters used by
  [`predict()`](https://rdrr.io/r/stats/predict.html), leaves the
  original fit unchanged, updates `pos_def_hessian`, and counts
  iterations correctly. Newton updates (`newton_loops`) in
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md) and
  [`run_extra_optimization()`](https://sdmTMB.github.io/sdmTMB/reference/run_extra_optimization.md)
  halve steps that cross limits or worsen the objective, and are skipped
  rather than erroring when the gradient, objective, or Hessian is
  unusable. A failed first `multiphase` phase falls back to the default
  starting values. The needless Newton/parameter-limit message is
  removed.

- Fix [`print()`](https://rdrr.io/r/base/print.html) showing
  `Time column: character` instead of the time column name (a regression
  in sdmTMB 0.8.1).

- Fix `reload_model()` for models fit with `normalize = TRUE`.

- Fix
  [`update.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/update.sdmTMB.md)
  for binomial [`cbind()`](https://rdrr.io/r/base/cbind.html) responses
  with random effects
  ([\#544](https://github.com/sdmTMB/sdmTMB/issues/544)).

- Fix `collapse_spatial_variance` with delta models so fields already
  disabled in one linear predictor are not treated as newly collapsed,
  and evaluate its internal
  [`update()`](https://rdrr.io/r/stats/update.html) call in the parent
  environment so
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md)
  arguments can be objects within another function.

- Simulate correlated IID random effects with the RTMB backend when
  `re_form = NA`.

- [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md)
  checks more robustly for differing formula random effects in delta
  model list formulas.

- A `mesh` that does not match `nrow(data)` now errors when
  `nonlocal_formula` is used, even with spatial and spatiotemporal
  fields off.

### Other improvements and changes

- Beyond the RTMB speedups above, speed up
  [`simulate.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/simulate.sdmTMB.md)
  with `type = "mle-mvn"`,
  [`cAIC()`](https://sdmTMB.github.io/sdmTMB/reference/cAIC.md), and
  [`sdmTMB_cv()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB_cv.md).
  For example,
  [`cAIC()`](https://sdmTMB.github.io/sdmTMB/reference/cAIC.md) takes
  0.68 s instead of 41 s on a model with about 5,800 random effects.
  [`sdmTMB_cv()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB_cv.md)
  with `save_models = TRUE` also returns smaller objects.

- `collapse_threshold` in
  [`sdmTMBcontrol()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMBcontrol.md)
  is deprecated in favour of `collapse_spatial_variance_threshold`.

- `predict(..., return_tmb_object = TRUE)` is soft-deprecated for index
  calculations; pass `newdata` to the index functions instead.

- `sdmTMB(do_index = TRUE)` (and its `predict_args` and `index_args`) is
  soft-deprecated; fit the model and pass `newdata` to the index
  functions instead.

- Make sdmTMB compatible with visreg 3.0.0.

- Revise the model description vignette and many articles.

## sdmTMB 1.1.0

CRAN release: 2026-07-03

### New features

- [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md)
  gains experimental support for CAR/SAR areal models as an alternative
  to the SPDE. See the relevant vignette at
  <https://sdmtmb.github.io/sdmTMB/articles/index.html>

- [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md)
  gains non-local covariate support, including spatial diffusion and
  time lags, with new `nonlocal_formula` and `nonlocal_data` arguments.
  [`plot_nonlocal_kernel()`](https://sdmTMB.github.io/sdmTMB/reference/nonlocal_formula_plots.md)
  and
  [`plot_nonlocal_covariate()`](https://sdmTMB.github.io/sdmTMB/reference/nonlocal_formula_plots.md)
  support visualizing the resulting kernels and covariates
  ([\#507](https://github.com/sdmTMB/sdmTMB/issues/507)). See the
  relevant vignette at
  <https://sdmtmb.github.io/sdmTMB/articles/index.html>

- [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md) now
  supports uncorrelated random slopes and intercepts with the form
  `(1 + slope_var || group)`, and reports the results correctly.
  ([@Joseph-Barss](https://github.com/Joseph-Barss),
  [\#536](https://github.com/sdmTMB/sdmTMB/issues/536)).

- [`predict.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/predict.sdmTMB.md)
  gains `allow_new_levels` for prediction with new random intercept or
  slope levels; new levels use the population value
  ([\#196](https://github.com/sdmTMB/sdmTMB/issues/196),
  [\#480](https://github.com/sdmTMB/sdmTMB/issues/480)).

- [`get_index()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  now reports index totals on a log-total scale after integrating
  response-scale predictions. This preserves existing behaviour for
  log-link abundance models and allows binomial and beta-binomial
  proportion models, including `logit` and `cloglog` links, to use
  `area` as an explicit standardization multiplier for expected-count
  indices.

- [`get_index()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  gains `derived_link` to override the inverse link, which is useful
  when fitting Bernoulli data with a cloglog link and predicting an
  expected count from a thinned count process
  ([\#339](https://github.com/sdmTMB/sdmTMB/issues/339)).

- [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md)
  gains experimental Restricted Spatial Regression (RSR) fixed effects
  adjusted for spatial confounding with the random fields (Hanks et al.
  2015; Diaz and Thorson 2025). Use
  `control = sdmTMBcontrol(get_rsr = TRUE)` and
  `tidy(fit, effects = "rsr")`.

### Minor improvements and fixes

- Fix compatibility with next RcppEigen
  ([\#538](https://github.com/sdmTMB/sdmTMB/issues/538)).

- [`print()`](https://rdrr.io/r/base/print.html) and
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) now display
  the correctly transformed correlation between a random slope and
  intercept.

- [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md) now
  uses [`tryCatch()`](https://rdrr.io/r/base/conditions.html) around
  Newton loops in optimization so those steps abort cleanly instead of
  producing an error.

- [`predict.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/predict.sdmTMB.md)
  now allows missing factor levels when predicting with time-varying
  factor predictors
  ([\#533](https://github.com/sdmTMB/sdmTMB/issues/533)).

- [`sanity()`](https://sdmTMB.github.io/sdmTMB/reference/sanity.md) now
  identifies the fixed effects, providing more useful diagnostics
  ([\#506](https://github.com/sdmTMB/sdmTMB/issues/506)).

- `delta_poisson_link_gamma()` and `delta_poisson_link_lognormal()` now
  raise deprecation errors instead of warnings. Use
  `delta_gamma(type = "poisson-link")` and
  `delta_lognormal(type = "poisson-link")` instead.

- `spatial_varying` now respects its own model matrix. The `(Intercept)`
  column is only dropped when `spatial = "on"`, in which case the
  ordinary spatial field `omega_s` is used as the SVC intercept or
  reference-level field.

  A single informational message is issued at fit time, suppressible via
  `silent = TRUE`.

  The only material change in fitted-model structure versus published
  releases is for `spatial = "off", spatial_varying = ~ 1 + factor`:
  this previously stripped the intercept and zeroed `omega_s`, leaving
  only `K - 1` deviation fields with no reference field. It now fits a
  genuine SVC intercept field plus `K - 1` deviation fields. A warning
  is emitted for this specification for now.

  The previous message suggesting `spatial = "off"` when using
  `spatial = "on", spatial_varying = ~ 0 + factor_var` has been removed;
  this is a valid model specification (global spatial field plus
  per-level SVC deviations) although it can be more challenging to
  estimate.

- [`get_index()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  now returns the correct `se_natural` column
  ([@CataRoman](https://github.com/CataRoman),
  [@gavinfay](https://github.com/gavinfay),
  [\#523](https://github.com/sdmTMB/sdmTMB/issues/523)).

- [`residuals()`](https://rdrr.io/r/stats/residuals.html) now uses the
  correct inverse link for encounter and positive-component mechanisms,
  including offsets, in Poisson-link delta models, avoiding spurious
  `NaN` and `Inf` values in the first linear predictor residuals. For
  most scenarios, simulation-based residuals from
  [`dharma_residuals()`](https://sdmTMB.github.io/sdmTMB/reference/dharma_residuals.md)
  remain the most straightforward choice for combined residuals in delta
  models ([\#512](https://github.com/sdmTMB/sdmTMB/issues/512)).

- [`predict.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/predict.sdmTMB.md)
  now works when `newdata` contains `NA` in the response column for
  models with random effects and the response column is present but
  unused for prediction
  ([\#508](https://github.com/sdmTMB/sdmTMB/issues/508)).

## sdmTMB 1.0.0

CRAN release: 2026-01-24

- Switch the recommended citation from the preprint to the Journal of
  Statistical Software version. See `citation("sdmTMB")`.

### Minor improvements and fixes

- Fix crash with betabinomial and binomial when a response value was
  `NA` but the corresponding `weights` argument (turned into ‘size’) was
  not `NA`.

- Add
  [`simulate_new()`](https://sdmTMB.github.io/sdmTMB/reference/simulate_new.md)
  as a synonym for
  [`sdmTMB_simulate()`](https://sdmTMB.github.io/sdmTMB/reference/simulate_new.md).
  [`simulate_new()`](https://sdmTMB.github.io/sdmTMB/reference/simulate_new.md)
  is recommended going forward because it is more expressive.

## sdmTMB 0.8.1

CRAN release: 2026-01-08

### Minor improvements and fixes

- Refactor
  [`get_cog()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md),
  [`get_weighted_average()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md),
  and
  [`get_eao()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md).
  [`get_cog()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  should be more memory efficient and bias correction is now enabled for
  [`get_eao()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  and
  [`get_weighted_average()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md).
  These all now work with subsets of the full set of fitted time
  elements as
  [`get_index()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  has for a while.

- Optimize memory usage and speed of
  [`get_range_edge()`](https://sdmTMB.github.io/sdmTMB/reference/get_range_edge.md).

- Remove extraDistr import to avoid CRAN warning.

- Switch from `lme4` to `reformulas` package for random effects parsing
  functions (`findbars()`, `nobars()`, `subbars()`, `mkReTrms()`). The
  `lme4` maintainers moved these formula utilities to the separate
  `reformulas` package.

- Fix [`predict()`](https://rdrr.io/r/stats/predict.html) with
  `se_fit = TRUE` for delta models to correctly return standard errors
  on combined predictions when `model = NA`. Previously, standard errors
  were only calculated for the first component (`est1`) instead of the
  combined estimate (`est`).
  [\#496](https://github.com/sdmTMB/sdmTMB/issues/496)

- Fix typo in [`predict()`](https://rdrr.io/r/stats/predict.html) for
  delta models that incorrectly calculated combined predictions as
  `p1 * p1` instead of `p1 * p2` in the specific case of `re_form = NA`
  and `type = "link"`.
  [\#496](https://github.com/sdmTMB/sdmTMB/issues/496)

- Dramatically improve [`print()`](https://rdrr.io/r/base/print.html)
  performance for models with large embedded objects in calls (e.g.,
  cross-validation scenarios with replicated data). The fix avoids
  expensive [`deparse()`](https://rdrr.io/r/base/deparse.html)
  operations on large data frames and mesh objects by extracting only
  the argument names needed for display.
  [\#492](https://github.com/sdmTMB/sdmTMB/issues/492)

- Fix error when parsing model when including `extra_time` in
  delta-family models with a list formula.
  [\#493](https://github.com/sdmTMB/sdmTMB/issues/493)

## sdmTMB 0.8.0

CRAN release: 2025-11-26

### New features

- [`sdmTMB_cv()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB_cv.md)
  now supports the `weights` argument. User-supplied weights are
  combined with the internal fold-assignment mechanism (held-out data
  are assigned weight 0). Weights must be positive (\> 0).
  [\#486](https://github.com/sdmTMB/sdmTMB/issues/486)

- Add experimental `collapse_spatial_variance` option to
  [`sdmTMBcontrol()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMBcontrol.md)
  to automatically detect and turn off spatial and/or spatiotemporal
  random fields when their SD parameters are estimated to be very small
  (below a threshold). When enabled, the model will automatically refit
  with the appropriate fields turned off if SD parameters fall below
  `collapse_threshold` (default 0.01). This can help avoid boundary
  issues and improve model stability when random fields are not needed.
  Set to `FALSE` by default.
  [\#263](https://github.com/sdmTMB/sdmTMB/issues/263)

- Add new experimental function
  [`get_range_edge()`](https://sdmTMB.github.io/sdmTMB/reference/get_range_edge.md)
  to calculate range edges as density-weighted quantiles along a spatial
  axis (e.g., latitude, coastal distance). Range edges are calculated as
  positions where cumulative density equals specified quantiles. Uses
  linear interpolation for accurate quantile estimation and simulation
  from the joint precision matrix for uncertainty quantification.
  Implements a similar approach to VAST range edge calculations
  following Fredston et al. (2021) <https://doi.org/10.1111/gcb.15614>.
  See the new range edge vignette at
  <https://sdmTMB.github.io/sdmTMB/articles/>

- The Student-t degrees of freedom parameter is now estimated by default
  in
  [`student()`](https://sdmTMB.github.io/sdmTMB/reference/families.md).
  Previously it was fixed at 3. To fix it at a specific value, set `df`
  to a numeric value (e.g., `student(df = 3)`). To estimate it (new
  default), set `df = NULL` or omit the argument. The parameter is
  constrained to be \> 1. The function now prints an informative message
  about the df parameter behavior.

- Add deviance residuals for left-out data in the cross validation
  output. This can be used to calculate deviance explained of left-out
  data. See `cv_deviance_resid` column in the `data` element of the
  output of
  [`sdmTMB_cv()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB_cv.md).

- Add `save_models` argument to
  [`sdmTMB_cv()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB_cv.md)
  (defaults to `TRUE`). Setting `save_models = FALSE` prevents storing
  fitted model objects for each fold, which can substantially reduce
  memory usage for large datasets or many folds. When `FALSE`, functions
  requiring model access
  ([`tidy()`](https://generics.r-lib.org/reference/tidy.html),
  [`cv_to_waywiser()`](https://sdmTMB.github.io/sdmTMB/reference/cv_to_waywiser.md))
  will error with informative messages. Essential CV metrics
  (predictions, log likelihoods, deviance residuals, convergence info)
  remain available.

- Extend
  [`sdmTMB_simulate()`](https://sdmTMB.github.io/sdmTMB/reference/simulate_new.md)
  to support time-varying effects with vector `sigma_V` inputs and AR1
  correlation (`rho_time`).
  [\#447](https://github.com/sdmTMB/sdmTMB/issues/447)

- Add new function
  [`cv_to_waywiser()`](https://sdmTMB.github.io/sdmTMB/reference/cv_to_waywiser.md)
  to convert cross-validation results to sf format for use with the
  waywiser package. This enables multi-scale spatial assessment of model
  predictions. [\#193](https://github.com/sdmTMB/sdmTMB/issues/193)

- Add vignette demonstrating how to fit zero-one-inflated beta (ZOIB)
  models by fitting three separate model components and combining
  predictions. [\#440](https://github.com/sdmTMB/sdmTMB/issues/440)
  [\#441](https://github.com/sdmTMB/sdmTMB/issues/441)

- Add argument to fix probability of extreme events for `*_mix()`
  families. Note that the internal parameter name has also changed from
  `p_mix` to `p_extreme` and from `logit_p_mix` to `logit_p_extreme`.
  [\#318](https://github.com/sdmTMB/sdmTMB/issues/318)
  [\#474](https://github.com/sdmTMB/sdmTMB/issues/474)

- Add beta-binomial family
  ([`betabinomial()`](https://sdmTMB.github.io/sdmTMB/reference/families.md))
  for modeling overdispersed binomial data. Supports logit and cloglog
  links, and includes proper residuals support.

- Add new function
  [`get_weighted_average()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  to calculate biomass-weighted averages of user-supplied vectors (e.g.,
  depth, temperature). This function follows the same pattern as
  [`get_cog()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  but allows users to specify any variable for weighted averaging.
  Supports bias correction and area weighting.

- Add vignette on age (or length) composition standardization. To help
  with this add a new experimental function
  [`make_category_svc()`](https://sdmTMB.github.io/sdmTMB/reference/make_category_svc.md).

- Add `emmeans` support for delta/hurdle models. Use `model = 1` for the
  binomial component or `model = 2` for the positive component when
  calling `emmeans()`. Example: `emmeans(fit, ~ predictor, model = 2)`.
  [\#247](https://github.com/sdmTMB/sdmTMB/issues/247)
  [\#249](https://github.com/sdmTMB/sdmTMB/issues/249)

### Minor improvements and fixes

- **Fix barrier model implementation**. The SPDE input matrices for the
  barrier model from INLA and INLAspacetime had changed. sdmTMB now
  appropriately uses these new matrices and unit tests in sdmTMBextra
  should catch such a change in the future.
  [\#457](https://github.com/sdmTMB/sdmTMB/issues/457)

- Fix Student-t deviance residuals, which were incorrectly returning
  `NaN`s.

- Fix [`sign()`](https://rdrr.io/r/base/sign.html) utility function to
  avoid `NaN` when `x = 0`. Now returns standard mathematical sign
  function behavior: `sign(0) = 0`.

- Fix bug in
  [`sdmTMB_cv()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB_cv.md)
  automatic fold generation that could result in unbalanced folds with
  duplicate and missing fold IDs. The bug was most severe with large
  `k_folds` values (e.g., leave-one-out cross-validation with
  `k_folds = nrow(data)`), which could cause errors when folds had no
  data. User-supplied `fold_ids` were not affected.

- Add check if newdata has been filtered after prediction and before
  passing to a `get_*()` function.

- Fix [`tidy()`](https://generics.r-lib.org/reference/tidy.html) to only
  include the `model` column for delta models. For non-delta models, the
  `model` column is no longer included in the output for
  `effects = "ran_pars"` and `effects = "ran_vals"`, making the output
  cleaner and more consistent.

- Update package logo.

- Add residuals for truncated negative binomial families.
  [\#481](https://github.com/sdmTMB/sdmTMB/issues/481) Thanks to
  [@Joseph-Barss](https://github.com/Joseph-Barss)

- Fix an issue with residuals for delta models by consistently using
  `get_par()`, and another issue specifically for delta truncated
  negative binomial models by replacing NaN with NA.
  [\#484](https://github.com/sdmTMB/sdmTMB/issues/484)

- Fix [`tidy()`](https://generics.r-lib.org/reference/tidy.html) with
  `effects = "ran_pars"` to report min/max anisotropic ranges (e.g.,
  `range_min`, `range_max`) for models fit with `anisotropy = TRUE`,
  matching the values shown in `print_anisotropy()`. Standard errors and
  confidence intervals are set to NA since uncertainty in both the range
  parameter and H matrix cannot be easily propagated.

- Fix issue with ggeffects with multiple smoothers + offsets.
  [\#450](https://github.com/sdmTMB/sdmTMB/issues/450)

- Improve [`t2()`](https://rdrr.io/pkg/mgcv/man/t2.html) printing and
  appearance in
  [`tidy.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/tidy.sdmTMB.md).
  [\#415](https://github.com/sdmTMB/sdmTMB/issues/415)
  [\#472](https://github.com/sdmTMB/sdmTMB/issues/472)

- Fix `emmeans` support for models with smoothers
  ([`s()`](https://rdrr.io/pkg/mgcv/man/s.html) terms). Previously,
  `emmeans` would fail with “Non-conformable elements in reference grid”
  when smoothers were included in the model formula.

## sdmTMB 0.7.4

CRAN release: 2025-07-29

### Minor improvements and fixes

- Let
  [`simulate.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/simulate.sdmTMB.md)
  work with binomial GLMs with size specified via `weights` and
  `newdata` supplied.
  [\#465](https://github.com/sdmTMB/sdmTMB/issues/465)

- Fix issue with fold logic in LFO (leave-future-out) cross validation
  for `lfo_forecast > 1`.
  [\#454](https://github.com/sdmTMB/sdmTMB/issues/454) Thanks to
  [@Joseph-Barss](https://github.com/Joseph-Barss).

- Add
  [`update.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/update.sdmTMB.md)
  so that the mesh argument doesn’t have to be specified if model is
  loaded in a fresh session.
  [\#461](https://github.com/sdmTMB/sdmTMB/issues/461)

- Change default in
  [`get_index()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  etc. to `bias_correct = TRUE`. This is the recommended setting for
  final inference and speed improvements within TMB have made it more
  viable to include the bias correction by default.
  [\#456](https://github.com/sdmTMB/sdmTMB/issues/456)

- Only retain Newton update parameters if they improve the objective
  function. [\#455](https://github.com/sdmTMB/sdmTMB/issues/455)

- Only run Newton updates if maximum absolute gradient is `>= 1e-9` to
  save time. [\#455](https://github.com/sdmTMB/sdmTMB/issues/455)

- Suppress [`nlminb()`](https://rdrr.io/r/stats/nlminb.html) warnings by
  default, which can usually be ignored by the user and may be
  confusing. This can be controlled via
  `sdmTMB(..., control = sdmTMBcontrol(suppress_nlminb_warnings = FALSE))`.
  This option now mirrors tinyVAST.

- Round time-varying AR(1) rho to 2 decimals in model printing/summary.

## sdmTMB 0.7.2

CRAN release: 2025-06-19

### New features

- Add deviance residuals (`residuals(fit, type = "deviance")`) and
  `deviance.sdmTMB()` method (`deviance(fit)`). Proportion deviance
  explained can be calculated as
  `1 - deviance(fit) / deviance(fit_null)` where `fit_null` is a null
  model, e.g., fit with `formula = ~ 1` and turning off any random
  fields as desired (e.g., `spatial = "off", spatiotemporal = "off"`).

- Add `observation_error` argument to
  [`simulate.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/simulate.sdmTMB.md)
  to allow turning off observation error simulation. The intended
  use-case is for simulating from random effects but not adding
  observation error.
  [\#431](https://github.com/sdmTMB/sdmTMB/issues/431)

### Minor improvements and fixes

- Change the default in
  [`dharma_residuals()`](https://sdmTMB.github.io/sdmTMB/reference/dharma_residuals.md)
  to `test_uniformity = FALSE`. Based on simulation testing, we
  generally do not recommend using these p-values to reject models.

- Fix a bug introduced in version 0.7.0 where printing of the 2nd linear
  predictor smoother fixed effects (`bs`) was accidentally a copy of the
  1st linear predictor smoother fixed effects.

- Fix bug in simulation with time-varying AR(1) when using the
  [`project()`](https://sdmTMB.github.io/sdmTMB/reference/project.md)
  function. Thanks to A. Allyn for pointing out the bug.

- Fix reporting of converged models with
  [`sdmTMB_cv()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB_cv.md).
  A recent change resulted in reporting only 1 model converged if all
  models converged.

- Remove warning about old default residuals type.

- Fix
  [`project()`](https://sdmTMB.github.io/sdmTMB/reference/project.md)
  and `simulate.sdmTMB(..., newdata = ...)` when random
  intercepts/slopes are present.
  [\#431](https://github.com/sdmTMB/sdmTMB/issues/431)

- Remove extra TMB data slots for
  [`project()`](https://sdmTMB.github.io/sdmTMB/reference/project.md)
  and `simulate.sdmTMB(..., newdata = ...)` to save memory.
  [\#431](https://github.com/sdmTMB/sdmTMB/issues/431)

## sdmTMB 0.7.0

CRAN release: 2025-04-01

### New features

- Add option for random slopes, or random intercepts to be passed in in
  `lme4` style formulas, `density ~ (1 | fyear)` or
  `density ~ (depth | fyear)`, Matches output of `lme4` and `glmmTMB`,
  and summarizes output with
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html).

- Add
  [`project()`](https://sdmTMB.github.io/sdmTMB/reference/project.md)
  experimental function.

- Add
  [`get_eao()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  to calculate effective area occupied.

- Allow predicting on new data with
  [`t2()`](https://rdrr.io/pkg/mgcv/man/t2.html) smoothers.
  [\#413](https://github.com/sdmTMB/sdmTMB/issues/413)

- Add priors for `breakpt()` and `logistic()` parameters.
  [\#403](https://github.com/sdmTMB/sdmTMB/issues/403)

- Add priors on time-varying SD parameters (`sigma_V`).

- Add [`cAIC()`](https://sdmTMB.github.io/sdmTMB/reference/cAIC.md) for
  calculating *conditional* AIC. Theory based on
  <https://arxiv.org/abs/2411.14185>; also see
  <https://doi.org/10.1002/ecy.4327>. J.T. Thorson wrote the function
  code. EDF (effective degrees of freedom) will ultimately be further
  split (e.g., split by smoothers) and added to `summary.sdmTMB()`.
  [\#383](https://github.com/sdmTMB/sdmTMB/issues/383)
  [\#387](https://github.com/sdmTMB/sdmTMB/issues/387)

- Add EDF (effective degrees of freedom) printing to smoothers with
  `print.sdmTMB()` and `summary.sdmTMB()`. Set argument `edf = TRUE`.
  E.g. `print(fit, edf = TRUE)`.
  [\#383](https://github.com/sdmTMB/sdmTMB/issues/383)
  [\#387](https://github.com/sdmTMB/sdmTMB/issues/387)

- At experimental function
  [`get_index_split()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md),
  which takes care of splitting a prediction grid by time, undoing the
  prediction and area-integration index calculations for each chunk to
  save memory.

- Add `newdata` argument to
  [`simulate.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/simulate.sdmTMB.md).
  This enables simulating on a new data frame similar to how one would
  predict on new data.

- Add `mle_mvn_samples` argument to
  [`simulate.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/simulate.sdmTMB.md).
  Defaults to “single”. If “multiple”, then a sample from the random
  effects is taken for each simulation iteration.

- Allow for specifying only lower or upper limits.
  [\#394](https://github.com/sdmTMB/sdmTMB/issues/394)

- [`sdmTMB_cv()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB_cv.md)
  gains a [`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
  [`print()`](https://rdrr.io/r/base/print.html) method for output.
  [\#319](https://github.com/sdmTMB/sdmTMB/issues/319)

- [`simulate.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/simulate.sdmTMB.md)
  method now has an `return_tmb_report` argument.

### New vignettes/articles

- Add forecasting and presence-only article vignettes. See
  <https://sdmTMB.github.io/sdmTMB/articles/>

- Add vignette on multispecies models with sdmTMB (or any case where one
  wants additional spatial and or spatiotemporal fields by some group).
  See <https://sdmTMB.github.io/sdmTMB/articles/>

### Minor improvements and fixes

- Add a useful error if memory error occurs on index calculation.

- Fix bug in a check in
  [`make_mesh()`](https://sdmTMB.github.io/sdmTMB/reference/make_mesh.md)
  around if coordinates look overly large.
  [\#427](https://github.com/sdmTMB/sdmTMB/issues/427)

- Re-enable bias correction for
  [`get_cog()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  (get center of gravity).

- Add check for `Inf`/`-Inf` values before fitting.
  [\#408](https://github.com/sdmTMB/sdmTMB/issues/408)

- Add linear component of smoothers to
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html).
  [\#90](https://github.com/sdmTMB/sdmTMB/issues/90)

- Add time varying AR(1) correlation to
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
  [`print()`](https://rdrr.io/r/base/print.html).
  [\#374](https://github.com/sdmTMB/sdmTMB/issues/374)

- Warn if parameter limits are set with `newton_loops > 0`.
  [\#394](https://github.com/sdmTMB/sdmTMB/issues/394)

- Fix bug in `est` column when predicting on new data with Poisson-link
  delta models with `type = "link"` and `re_form = NA`.
  [\#389](https://github.com/sdmTMB/sdmTMB/issues/389)

- Fix bug in `s95` parameter reporting from the
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) method.
  `s95` is present in the logistic threshold models. The model itself
  was fine but the `s95` parameter was supposed to be reported by
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) as a
  combination of two other parameters. This also affected the output in
  [`print()`](https://rdrr.io/r/base/print.html)/[`summary()`](https://rdrr.io/r/base/summary.html).

- Add progress bar to
  [`simulate.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/simulate.sdmTMB.md).
  [\#346](https://github.com/sdmTMB/sdmTMB/issues/346)

- Add AUC and TSS examples to cross validation vignette.
  [\#268](https://github.com/sdmTMB/sdmTMB/issues/268)

- Add `model` (linear predictor number) argument to
  [`coef()`](https://rdrr.io/r/stats/coef.html) method. Also, write
  documentation for
  [`?coef.sdmTMB`](https://sdmTMB.github.io/sdmTMB/reference/coef.sdmTMB.md).
  [\#351](https://github.com/sdmTMB/sdmTMB/issues/351)

- Add helpful error message if some coordinates in
  [`make_mesh()`](https://sdmTMB.github.io/sdmTMB/reference/make_mesh.md)
  are `NA`. [\#365](https://github.com/sdmTMB/sdmTMB/issues/365)

- Add informative message if fitting with an offset but predicting with
  offset argument left at `NULL` on `newdata`.
  [\#372](https://github.com/sdmTMB/sdmTMB/issues/372)

- Fix passing of `offset` argument through in
  [`sdmTMB_cv()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB_cv.md).
  Before it was being omitted in the prediction (i.e., set to 0).
  [\#372](https://github.com/sdmTMB/sdmTMB/issues/372)

- Fig bug in `exponentiate` argument for
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html). Set
  `conf.int = TRUE` as default.
  [\#353](https://github.com/sdmTMB/sdmTMB/issues/353)

- Fix bug in prediction from
  [`delta_truncated_nbinom1()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  and
  [`delta_truncated_nbinom2()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  families. The positive component needs to be transformed to represent
  the mean of the *un*truncated distribution first before multiplying by
  the probability of a non-zero. Thanks to
  [@tom-peatman](https://github.com/tom-peatman)
  [\#350](https://github.com/sdmTMB/sdmTMB/issues/350)

- Add option for `area` to be passed in as the name of a column in the
  data frame to be used for area weighting. Used in
  [`get_index()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md),
  [`get_cog()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md),
  [`get_eao()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md),
  etc.

## sdmTMB 0.6.0

CRAN release: 2024-05-29

- Pass several arguments to
  [`DHARMa::plotQQunif()`](https://florianhartig.github.io/DHARMa/reference/plotQQunif.html).

- Add `silent` option in
  [`simulate.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/simulate.sdmTMB.md).
  Setting it to `FALSE` allows monitoring simulations from larger
  models.

- Fix bug in `est_non_rf1` and `est_non_rf2` columns when all the
  following conditions were true:

  - predicting on new data
  - using a delta model
  - including IID random intercepts or time-varying coefficients See
    [\#342](https://github.com/sdmTMB/sdmTMB/issues/342). Thanks to
    [@tom-peatman](https://github.com/tom-peatman) for the issue report.

- Fix delta-gamma binomial link printing for `type = 'poisson-link'`
  [\#340](https://github.com/sdmTMB/sdmTMB/issues/340)

- Add suggestion to use an optimized BLAS library to README.

- Add warning if it’s detected that there were problems reloading (e.g.,
  with [`readRDS()`](https://rdrr.io/r/base/readRDS.html)) a fitted
  model. Simultaneously revert the approach to how reloaded models are
  reattached.

- Move `log_ratio_mix` parameter to 2nd phase with starting value of -1
  instead of 0 to improve convergence.

- Fix bugs for
  [`nbinom1()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  and
  [`nbinom2_mix()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  simulation.

- Allow `profile` argument in the control list to take a character
  vector of parameters. This move these parameters from the outer
  optimization problem to the inner problem (but omits from the from the
  Laplace approximation). See documentation in TMB. This can
  considerably speed up fitting models with many fixed effects.

- Add theoretical quantile residuals for the generalized gamma
  distribution. Thanks to J.C. Dunic.
  [\#333](https://github.com/sdmTMB/sdmTMB/issues/333)

- Add `"poisson-link"` option to delta-mixture lognormal.

- Fix bug in simulation from Poisson-link delta models.

- Simplify the internal treatment of extra time slices (`extra_time`).
  [\#329](https://github.com/sdmTMB/sdmTMB/issues/329) This is much less
  bug prone and also fixes a recently introduced bug.
  [\#335](https://github.com/sdmTMB/sdmTMB/issues/335) This can slightly
  affect model results compared to the previous approach if extra time
  was used along with smoothers since the ‘fake’ extra data previously
  used was included when mgcv determined knot locations for smoothers.

## sdmTMB 0.5.0

CRAN release: 2024-04-03

- Overhaul residuals vignette (‘article’)
  <https://sdmTMB.github.io/sdmTMB/articles/residual-checking.html>
  including brief intros to randomized quantile residuals,
  simulation-based residuals, ‘one-sample’ residuals, and uniform
  vs. Gaussian residuals.

- Add check if prediction coordinates appear outside of fitted
  coordinates. [\#285](https://github.com/sdmTMB/sdmTMB/issues/285)

- Fix memory issue with Tweedie family on large datasets.
  [\#302](https://github.com/sdmTMB/sdmTMB/issues/302)

- Add experimental option to return standard normal residuals from
  [`dharma_residuals()`](https://sdmTMB.github.io/sdmTMB/reference/dharma_residuals.md).

- Make
  [`simulate.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/simulate.sdmTMB.md)
  not include `extra_time` elements.

- Improved re-initialization of saved fitted model objects in new
  sessions.

- Fix important bug in
  [`simulate.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/simulate.sdmTMB.md)
  method for delta families where the positive linear predictor was only
  getting simulated for observations present in the fitted data.

- Add new `"mle-mvn"` type to
  [`residuals.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/residuals.sdmTMB.md)
  and make it the default. This is a fast option for evaluating goodness
  of fit that should be better than the previous default. See the
  details section in
  [`?residuals.sdmTMB`](https://sdmTMB.github.io/sdmTMB/reference/residuals.sdmTMB.md)
  for details. The previous default is now called `"mvn-eb"` but is not
  recommended.

- Bring
  [`dharma_residuals()`](https://sdmTMB.github.io/sdmTMB/reference/dharma_residuals.md)
  back over from sdmTMBextra to sdmTMB. Add a new option in the `type`
  argument (`"mle-mvn"`) that should make the simulation residuals
  consistent with the expected distribution. See the same new
  documentation in
  [`?residuals.sdmTMB`](https://sdmTMB.github.io/sdmTMB/reference/residuals.sdmTMB.md).
  The examples in
  [`?dharma_residuals`](https://sdmTMB.github.io/sdmTMB/reference/dharma_residuals.md)
  illustrate suggested use.

- Fix bug in
  [`sanity()`](https://sdmTMB.github.io/sdmTMB/reference/sanity.md)
  where gradient checks were missing
  [`abs()`](https://rdrr.io/r/base/MathFun.html) such that large
  negative gradients weren’t getting caught.
  [\#324](https://github.com/sdmTMB/sdmTMB/issues/324)

- Return `offset` vector in fitted object as an element. Ensure any
  extra time rows of data in the `data` element of the fitted object do
  not include the extra time slices.

- Add experimental residuals option “mle-mvn” where a single approximate
  posterior sample of the random effects is drawn and these are combined
  with the MLE fixed effects to produce residuals. This may become the
  default option.

- Add the generalized gamma distribution (thanks to J.T. Thorson with
  additional work by J.C. Dunic.) See
  [`gengamma()`](https://sdmTMB.github.io/sdmTMB/reference/families.md).
  This distribution is still in a testing phase and is not recommended
  for applied use yet.
  [\#286](https://github.com/sdmTMB/sdmTMB/issues/286)

- Detect possible issue with factor(time) in formula if same column name
  is used for `time` and `extra_time` is specified.
  [\#320](https://github.com/sdmTMB/sdmTMB/issues/320)

- Improve
  [`sanity()`](https://sdmTMB.github.io/sdmTMB/reference/sanity.md)
  check output when there are NA fixed effect standard errors.

- Set `intern = FALSE` within index bias correction, which seems to be
  considerably faster when testing with most models.

## sdmTMB 0.4.3

CRAN release: 2024-02-29

- Fix a bug likely introduced in July 2023 that caused issues when
  `extra_time` was specified. This is an important bug and models fit
  with `extra_time` between that date (if using the GitHub version) and
  v0.4.2.9004 (2024-02-24) should be checked against a current version
  of sdmTMB (v0.4.2.9005 or greater). On CRAN, this affected v0.4.0
  (2023-10-20) to v0.4.2. Details:

  - The essence of the bug was that `extra_time` works by padding the
    data with a fake row of data for every extra time element (using the
    first row of data as the template). This is supposed to then be
    omitted from the likelihood so it has no impact on model fitting
    beyond spacing time-series processes appropriately and setting up
    internal structures for forecasting. Unfortunately, a bug was
    introduced that caused these fake data (1 per extra time element) to
    be included in the likelihood.

- Issue error if `time` column has NAs.
  [\#298](https://github.com/sdmTMB/sdmTMB/issues/298)
  [\#299](https://github.com/sdmTMB/sdmTMB/issues/299)

- Fix bug in `get_cog(..., format = "wide")` where the time column was
  hardcoded to `"year"` by accident.

- Poisson-link delta models now use a `type` argument in
  [`delta_gamma()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  and
  [`delta_lognormal()`](https://sdmTMB.github.io/sdmTMB/reference/families.md).
  `delta_poisson_link_gamma()` and `delta_poisson_link_lognormal()` are
  deprecated. [\#290](https://github.com/sdmTMB/sdmTMB/issues/290)

- Delta families can now pass links that are different from the default
  `"logit"` and `"log"`.
  [\#290](https://github.com/sdmTMB/sdmTMB/issues/290)

## sdmTMB 0.4.2

CRAN release: 2024-01-18

- Force rebuild of CRAN binaries to fix issue with breaking Matrix ABI
  change causing `NaN gradient` errors.
  [\#288](https://github.com/sdmTMB/sdmTMB/issues/288)
  [\#287](https://github.com/sdmTMB/sdmTMB/issues/287)

- Fix crash in if `sdmTMB(..., do_index = TRUE)` and `extra_time`
  supplied along with `predict_args = list(newdata = ...)` that lacked
  `extra_time` elements.

- Allow
  [`get_index()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  to work with missing time elements.

- Add the ability to pass a custom randomized quantile function
  `qres_func` to
  [`residuals.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/residuals.sdmTMB.md).

- Add check for factor random intercept columns in `newdata` to avoid a
  crash. [\#278](https://github.com/sdmTMB/sdmTMB/issues/278)
  [\#280](https://github.com/sdmTMB/sdmTMB/issues/280)

- Improve warnings/errors around use of `do_index = TRUE` and
  [`get_index()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  if `newdata = NULL`.
  [\#276](https://github.com/sdmTMB/sdmTMB/issues/276)

- Fix prediction with `offset` when `newdata` is `NULL` but `offset` is
  specified. [\#274](https://github.com/sdmTMB/sdmTMB/issues/274)

- Fix prediction failure when both `offset` and `nsim` are provided and
  model includes `extra_time`.
  [\#273](https://github.com/sdmTMB/sdmTMB/issues/273)

## sdmTMB 0.4.1

CRAN release: 2023-11-03

- Fix memory issues detected by CRAN ‘Additional issues’ clang-UBSAN,
  valgrind.

- Fix a bug predicting on new data with a specified offset and
  `extra_time`. [\#270](https://github.com/sdmTMB/sdmTMB/issues/270)

- Add warning around non-factor handling of the `spatial_varying`
  formula. [\#269](https://github.com/sdmTMB/sdmTMB/issues/269)

- Add experimental
  [`set_delta_model()`](https://sdmTMB.github.io/sdmTMB/reference/set_delta_model.md)
  for plotting delta models with
  [`ggeffects::ggpredict()`](https://strengejacke.github.io/ggeffects/reference/ggpredict.html)
  (GitHub version only until next CRAN version).

## sdmTMB 0.4.0

CRAN release: 2023-10-20

- Move add_barrier_mesh() to sdmTMBextra to avoid final INLA dependency.
  <https://github.com/sdmTMB/sdmTMBextra>

- Switch to using the new fmesher package for all mesh/SPDE
  calculations. INLA is no longer a dependency.

- Switch to `diagonal.penalty = FALSE` in mgcv::smoothCon(). This
  changes the scale of the linear component of the smoother, but should
  result in the same model.
  <https://github.com/glmmTMB/glmmTMB/issues/928#issuecomment-1642862066>

- Implement cross validation for delta models
  [\#239](https://github.com/sdmTMB/sdmTMB/issues/239)

- Remove ELPD from cross validation output. Use sum_loglik instead.
  [\#235](https://github.com/sdmTMB/sdmTMB/issues/235)

- Turn on Newton optimization by default.
  [\#182](https://github.com/sdmTMB/sdmTMB/issues/182)

- print() now checks sanity() and issues a warning if there may be
  issues. [\#176](https://github.com/sdmTMB/sdmTMB/issues/176)

- Poisson-link delta models and censored likelihood distributions have
  been made considerably more robust.
  [\#186](https://github.com/sdmTMB/sdmTMB/issues/186)

- Standard errors are now available on SD parameters etc. in tidy()
  [\#240](https://github.com/sdmTMB/sdmTMB/issues/240)

- Fix bug in print()/tidy() for delta-model positive model component
  sigma_E. A recently introduce bug was causing sigma_E for the 2nd
  model to be reported as the 1st model component sigma_E.

- Add new anisotropy plotting function.

- Add anisotropic range printing.
  [\#149](https://github.com/sdmTMB/sdmTMB/issues/149) by
  [@jdunic](https://github.com/jdunic)

## sdmTMB 0.3.0

CRAN release: 2023-01-28

- Create the sdmTMBextra package to remove rstan/tmbstan helpers, which
  were causing memory sanitizer errors on CRAN.
  <https://github.com/sdmTMB/sdmTMBextra>

- The following functions are affected:

  - [`predict.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/predict.sdmTMB.md)
    now takes `mcmc_samples`, which is output from
    [`sdmTMBextra::extract_mcmc()`](https://rdrr.io/pkg/sdmTMBextra/man/extract_mcmc.html).
  - [`simulate.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/simulate.sdmTMB.md)
    now takes `mcmc_samples`, which is output from
    [`sdmTMBextra::extract_mcmc()`](https://rdrr.io/pkg/sdmTMBextra/man/extract_mcmc.html).
  - [`residuals.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/residuals.sdmTMB.md)
    now takes `mcmc_samples`, which is output
    [`sdmTMBextra::predict_mle_mcmc()`](https://rdrr.io/pkg/sdmTMBextra/man/predict_mle_mcmc.html).
    This only affects `residuals(..., type = "mle-mcmc")`.

- Move
  [`dharma_residuals()`](https://sdmTMB.github.io/sdmTMB/reference/dharma_residuals.md)
  to [sdmTMBextra](https://github.com/sdmTMB/sdmTMBextra) to reduce
  heavy dependencies.

- See examples in the Bayesian and residuals vignettes or in the help
  files for those functions within sdmTMBextra.

## sdmTMB 0.2.2

- Various fixes to pass CRAN checks.
  [\#158](https://github.com/sdmTMB/sdmTMB/issues/158)

- Fix memory issue highlighted by Additional issues CRAN checks.
  [\#158](https://github.com/sdmTMB/sdmTMB/issues/158)

- ‘offset’ argument can now be a character value indicating a column
  name. This is the preferred way of using an offset with parallel cross
  validation. [\#165](https://github.com/sdmTMB/sdmTMB/issues/165)

- Fix parallel cross validation when using an offset vector.
  [\#165](https://github.com/sdmTMB/sdmTMB/issues/165)

- Add leave-future-out cross validation functionality.
  [\#156](https://github.com/sdmTMB/sdmTMB/issues/156)

- Example data `qcs_grid` is no longer replicated by year to save
  package space. [\#158](https://github.com/sdmTMB/sdmTMB/issues/158)

- Add message with `tidy(fit, "ran_pars")` about why SEs are NA.

- Add anisotropy to [`print()`](https://rdrr.io/r/base/print.html)
  [\#157](https://github.com/sdmTMB/sdmTMB/issues/157)

- Fix `predict(..., type = "response", se_fit = TRUE)`, which involves
  issuing a warning and sticking to link space.
  [\#140](https://github.com/sdmTMB/sdmTMB/issues/140)

## sdmTMB 0.2.1

CRAN release: 2023-01-10

- Fixes for resubmission to CRAN.

## sdmTMB 0.2.0

- Initial submission to CRAN.

## sdmTMB 0.1.4

- Relax range parameter
  [`sanity()`](https://sdmTMB.github.io/sdmTMB/reference/sanity.md)
  check from 1x to 1.5x the greatest distance in the data.

- Add Pearson residuals for several families.
  `residuals(fit, type = "pearson")` Useful for checking for
  overdispersion with N \> 1 binomial or Poisson families, among other
  uses. See the `overdisp_fun()` function at:
  <https://bbolker.github.io/mixedmodels-misc/glmmFAQ.html#testing-for-overdispersioncomputing-overdispersion-factor>

- Fix bug when using
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) or
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) with binomial
  families specified via [`cbind()`](https://rdrr.io/r/base/cbind.html)
  or `weights = N`. The binomial sample size wasn’t being passed through
  typically resulting in Inf/-Inf.

- Add mixture families:
  [`gamma_mix()`](https://sdmTMB.github.io/sdmTMB/reference/families.md),
  [`lognormal_mix()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  and associated delta/hurdle families:
  [`delta_gamma_mix()`](https://sdmTMB.github.io/sdmTMB/reference/families.md),
  [`delta_lognormal_mix()`](https://sdmTMB.github.io/sdmTMB/reference/families.md).
  These families feature a mixture of two distributions with different
  means but shared variance parameters.

- Add
  [`delta_beta()`](https://sdmTMB.github.io/sdmTMB/reference/families.md)
  family.

## sdmTMB 0.1.3

- Tweak
  [`sanity()`](https://sdmTMB.github.io/sdmTMB/reference/sanity.md)
  checking of standard error size.

- Export previously experimental
  [`plot_anisotropy()`](https://sdmTMB.github.io/sdmTMB/reference/plot_anisotropy.md)
  function. The old function is now
  [`plot_anisotropy2()`](https://sdmTMB.github.io/sdmTMB/reference/plot_anisotropy.md).

- Allow passing offset data through
  [`predict.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/predict.sdmTMB.md)
  via `offset` argument.

## sdmTMB 0.1.2

- Switch `effects = 'ran_vals'` for random intercept values from
  [`tidy.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/tidy.sdmTMB.md)
  to match the broom.mixed package.

- Make
  [`tidy.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/tidy.sdmTMB.md)
  return a tibble if the tibble package is installed. Note this could
  affect old code since `drop = FALSE` is the default for tibbles but
  `drop = TRUE` is the default for data frames (i.e., tibbles always
  return a data frame when subsetted).

- Fix longstanding issue with predicting on newdata with mgcv’s
  [`t2()`](https://rdrr.io/pkg/mgcv/man/t2.html). Previously this was
  disabled because of issues. It now works as expected.

- Add `knots` argument in
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md),
  which is passed to mgcv. A common use would be to specify end points
  in a cyclical spline (e.g.,
  `s(x, bs = 'cc', k = 4), knots = list(x = c(1, 3, 5, 7))`) when the
  data don’t extend fully to the boundaries that should match up.

## sdmTMB 0.1.1

- Preparing for release on CRAN.

- Add time-varying AR1 option (originally was always a random walk). See
  `time_varying_type` argument in
  [`?sdmTMB`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md).

- Allow prediction on `newdata` with missing time elements.
  [\#130](https://github.com/sdmTMB/sdmTMB/issues/130)

- Add check for [`offset()`](https://rdrr.io/r/stats/offset.html) (which
  *does not* work in sdmTMB, use the `offset` argument instead).
  [\#131](https://github.com/sdmTMB/sdmTMB/issues/131)

- Add check for random slopes (sdmTMB currently only does random
  intercepts, although slopes can vary spatially).
  [\#131](https://github.com/sdmTMB/sdmTMB/issues/131)

## sdmTMB 0.1.0

- ADREPORT several parameters in natural space.
  <https://github.com/sdmTMB/sdmTMB/discussions/113>

- Improve robustness of model
  [`print()`](https://rdrr.io/r/base/print.html) to more esoteric mgcv
  smoothers.

- Let `sims_var` work with multiple spatially varying slopes (`zeta_s`);
  return output in named list by coefficients.
  [\#107](https://github.com/sdmTMB/sdmTMB/issues/107)

- Add `threshold_coefs` to
  [`sdmTMB_simulate()`](https://sdmTMB.github.io/sdmTMB/reference/simulate_new.md).

- Don’t make a fake mesh for non-spatial model (faster).

## sdmTMB 0.0.26.9001

- Add vignettes on visreg, ggeffects, and delta families (thanks J.
  Indivero!) [\#83](https://github.com/sdmTMB/sdmTMB/issues/83)
  [\#87](https://github.com/sdmTMB/sdmTMB/issues/87)
  [\#89](https://github.com/sdmTMB/sdmTMB/issues/89) Forecasting and
  presence-only vignettes to be merged in soon.

- Add support for emmeans package. See
  [`?emmeans.sdmTMB`](https://sdmTMB.github.io/sdmTMB/reference/emmeans.sdmTMB.md)
  for examples.

- Add support for effects package. The
  [`ggeffects::ggeffect()`](https://strengejacke.github.io/ggeffects/reference/ggpredict.html)
  function can be used to make fast marginal effects plots.
  [`ggeffects::ggpredict()`](https://strengejacke.github.io/ggeffects/reference/ggpredict.html)
  works with a custom fork of ggeffects. A pull request will be made
  shortly. [\#101](https://github.com/sdmTMB/sdmTMB/issues/101)

- Add [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`fixef()`](https://rdrr.io/pkg/nlme/man/fixed.effects.html),
  `df.residual`(), [`formula()`](https://rdrr.io/r/stats/formula.html),
  [`terms()`](https://rdrr.io/r/stats/terms.html), and
  [`model.frame()`](https://rdrr.io/r/stats/model.frame.html) methods.

- Add support for `"cloglog"` link. Code adapted from glmmTMB for robust
  likelihood implementation.

- For delta models, by default share the anisotropy parameters as in
  VAST. Separate anisotropy (old behavior) can be estimated with
  `control = sdmTMBcontrol(map = list(ln_H_input = factor(c(1, 2, 3, 4))))`

- Add experimental `do_index`, `predict_args`, and `index_args` in
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md).
  These can be used to perform prediction and index calculation at the
  same time as fitting. For very large datasets or meshes this can save
  time compared to fitting, predicting, and index calculation in 3
  separate steps since the TMB AD object doesn’t have to be rebuilt.
  This will somewhat slow down the initial fitting.

- Remove `max_gradient` and `bad_eig` from
  [`get_index()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  output.

- Use unique locations on prediction for huge speedups on large
  `newdata` gridded data.

- Fix bug where in rare cases
  [`get_index()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  would return gibberish small values.

- Add `bayesian` argument, which when `TRUE` adds Jacobian adjustments
  for non-linear transformed parameters. This should be `TRUE` if the
  model will be passed to tmbstan, but `FALSE` otherwise.
  [\#95](https://github.com/sdmTMB/sdmTMB/issues/95)

- Add experimental and not-yet-exported `sdmTMB:::plot_anisotropy2()`.

- Add many anisotropy, delta model, and index calculation unit tests.

## sdmTMB 0.0.24.9001

- Enable random walk random field TMB simulation in
  [`sdmTMB_simulate()`](https://sdmTMB.github.io/sdmTMB/reference/simulate_new.md).

- Add check for irregular time with AR1 or random walk processes.

- Fix bugs introduced by delta model code (offsets with `extra_time` and
  threshold model prediction).

- Fix bug in
  [`sanity()`](https://sdmTMB.github.io/sdmTMB/reference/sanity.md)
  message with small random field SDs.

## sdmTMB 0.0.24.9000

- Add support for ‘delta’ (or ‘hurdle’) models. See examples and
  documentation in
  [`?sdmTMB`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md). This
  has resulted in a substantial restructuring of the internal model
  code. By default both model components (e.g., binomial & Gamma) share
  the same formula, spatial, and spatiotemporal structure, but these can
  be separated by supplying argument values in lists where the first
  element corresponds to the first model and the second element
  corresponds to the second model (with some limitations as described in
  [`?sdmTMB`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md)
  documentation ‘Details’).

- Add support for multiple spatially varying coefficients (used to be
  limited to a single variable).

- Add compatibility with the ‘visreg’ package for visualizing
  conditional effects of parameters. See
  [`?visreg_delta`](https://sdmTMB.github.io/sdmTMB/reference/visreg_delta.md)
  for examples.

- Add MCMC residual type to
  [`residuals.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/residuals.sdmTMB.md).
  These are a ‘better’ residuals but slower to calculate. See
  documentation ‘Details’ in
  [`?residuals.sdmTMB`](https://sdmTMB.github.io/sdmTMB/reference/residuals.sdmTMB.md).

- Make `offset` an argument in
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md).
  Using the reserved word `offset` in the formula is now deprecated.

- Add [`sanity()`](https://sdmTMB.github.io/sdmTMB/reference/sanity.md)
  function to perform some basic sanity checks on model fits.

- Make an
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md)
  model object compatible with
  [`update()`](https://rdrr.io/r/stats/update.html) method.

- Remove several deprecated arguments.

- Overhaul examples in
  [`?sdmTMB`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md).

- Use faster “low-rank sparse hessian bias-correction” TMB bias
  correction.

- Add parallel processing support. See `parallel` argument in
  `sdmTMBcontrol`. By default, grabs value of `sdmTMB.cores` option.
  E.g. `options(sdmTMB.cores = 4)`. Only currently enabled on Mac/Linux.
  Using too many cores can be much slower than 1 core.

- Use ‘cli’ package `cli_abort()`/`cli_warn()`/`cli_inform()` over
  [`stop()`](https://rdrr.io/r/base/stop.html)/[`warning()`](https://rdrr.io/r/base/warning.html)/[`message()`](https://rdrr.io/r/base/message.html).

- Add many unit tests.

## sdmTMB 0.0.23.9000

- A package version number that was used for internal testing in the
  ‘delta’ branch by several people.

## sdmTMB 0.0.22.9001

- Switch to TMBad library for ~3-fold speedup(!)

## sdmTMB 0.0.22.9000

- Fix bug in predictions with `poly(..., raw = FALSE)` on newdata.
  [\#77](https://github.com/sdmTMB/sdmTMB/issues/77)

## sdmTMB 0.0.21.9009

- Add experimental
  [`sdmTMB_stacking()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB_stacking.md)
  for ensemble model stacking weights.

- Add fake mesh if random fields are all off.
  [\#59](https://github.com/sdmTMB/sdmTMB/issues/59)

- Make `predict(..., newdata = NULL)` also use `last.par.best` instead
  of `last.par` to match `newdata = df`.

- Fix bug in MVN fixed-effect prior indexing

- `sims` and `n_sims` arguments have been deprecated and standardized to
  `nsim` to match the
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) S3 method.

- Bias correction on
  [`get_index()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  and
  [`get_cog()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
  is now selective and is just applied to the necessary derived
  parameters.

- INLA projection matrix ‘A’ is now shared across spatial and
  spatiotemporal fields.

- Add
  [`add_utm_columns()`](https://sdmTMB.github.io/sdmTMB/reference/add_utm_columns.md)
  to ease adding UTM columns.

## sdmTMB 0.0.20.9001

- Add
  [`dharma_residuals()`](https://sdmTMB.github.io/sdmTMB/reference/dharma_residuals.md).

- Fix bug in
  [`simulate.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/simulate.sdmTMB.md)
  and
  [`residuals.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/residuals.sdmTMB.md)
  for binomial family.

## sdmTMB 0.0.20.9000

- Smoothers now appear in [`print()`](https://rdrr.io/r/base/print.html)
  output. The format should roughly match brms. The main-effect
  component (e.g., `sdepth` for `s(depth)`) represents the linear
  component and the random effect (e.g., `sds(depth)`) component in the
  output corresponds to the standard deviation of the penalized weights.

- Add `censored_poisson(link = 'log')` family; implemented by
  [@joenomiddlename](https://github.com/joenomiddlename)

- `fields` in
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md) is
  now deprecated and replaced by `spatiotemporal`.

- `include_spatial` in
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md) is
  now deprecated and replaced by `spatial`.

- `spatial_only` in
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md) is
  now deprecated and replaced by `spatiotemporal`. E.g.
  `spatial_only = TRUE` is now `spatiotemporal = 'off'` or leaving
  `time = NULL`.

- `spde` in
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md) is
  now deprecated and replaced by `mesh`.

- [`sdmTMB_simulate()`](https://sdmTMB.github.io/sdmTMB/reference/simulate_new.md)
  is new and will likely replace `sdmTMB_sim()` eventually.
  [`sdmTMB_simulate()`](https://sdmTMB.github.io/sdmTMB/reference/simulate_new.md)
  is set up to take a formula and a data frame and is easier to use if
  you want different spatial observations (and covariates) for each time
  slice. It can also take a fitted model and modify parts of it to
  simulate. Finally, this function uses TMB for simulation and so is
  much faster and more flexible in what it can simulate (e.g.,
  anisotropy) than the previous version.

- `spatial_trend` is now `spatial_varying` and accepts a one-sided
  formula *with a single predictor* of any coefficient that should
  varying in space as a random field. Note that you may want to include
  a fixed effect for the same variable to improve interpretability. If
  the (scaled) time column is used, it will represent a local-time-trend
  model as before.

- The Tweedie power (p) parameter is now in
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) output.

- `thetaf` is now `tweedie_p` in `sdmTMB_sim()`.

## sdmTMB 0.0.19.9003

- Fix bug affecting prediction with `se_fit = TRUE` for breakpoint
  models.

## sdmTMB 0.0.19.9002

- Simulation from the parameter covariance matrix works if random
  effects are turned off.
  [\#57](https://github.com/sdmTMB/sdmTMB/issues/57)

## sdmTMB 0.0.19.9000

- Smoothers [`s()`](https://rdrr.io/pkg/mgcv/man/s.html) are now
  *penalized* smoothers: they determine the degree of wiggliness (as in
  mgcv) and it is no longer necessary to choose an appropriate `k` value
  a priori. Models fit with previous versions of sdmTMB with
  `s(x, k = ...)` will not match models specified the same way in
  version \>= 0.0.19 since the basis functions are now penalized. All
  the various [`mgcv::s()`](https://rdrr.io/pkg/mgcv/man/s.html) options
  should be supported but [`t2()`](https://rdrr.io/pkg/mgcv/man/t2.html)
  (and [`ti()`](https://rdrr.io/pkg/mgcv/man/te.html) and
  [`te()`](https://rdrr.io/pkg/mgcv/man/te.html)) are not supported.

## sdmTMB 0.0.18.9001

- Add ELPD (expected log predictive density) to
  [`sdmTMB_cv()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB_cv.md)
  <https://arxiv.org/abs/1507.04544>

- Fix bug evaluating `...` when
  [`sdmTMB_cv()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB_cv.md)
  was called within a function.
  [\#54](https://github.com/sdmTMB/sdmTMB/issues/54)

## sdmTMB 0.0.18.9000

- Fix minor error in PC Matern prior

## sdmTMB 0.0.17.9000

- Add random walk option: `fields = "RW"`.

- Depreciate `ar1_fields` argument. See new `fields` argument in
  \`sdmTMB().

- Many packages moved from ‘Imports’ to ‘Suggests’

## sdmTMB 0.0.16.9000

- Lower default [`nlminb()`](https://rdrr.io/r/stats/nlminb.html)
  `eval.max` and `iter.max` to 1000 and 2000.

- Added `profile` option in
  [`sdmTMBcontrol()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMBcontrol.md).
  This can dramatically improve model fitting speed with many fixed
  effects. Note the result is likely to be slightly different with
  `TRUE` vs. `FALSE`.

- Added simulation from the MVN precision matrix to
  [`predict.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/predict.sdmTMB.md).
  See the `sims` argument.

- Added
  [`gather_sims()`](https://sdmTMB.github.io/sdmTMB/reference/gather_sims.md)
  and
  [`spread_sims()`](https://sdmTMB.github.io/sdmTMB/reference/gather_sims.md)
  to extract parameter simulations from the joint precision matrix in a
  format that matches the tidybayes package.

- Added
  [`get_index_sims()`](https://sdmTMB.github.io/sdmTMB/reference/get_index_sims.md)
  for a population index calculated from the MVN simulation draws.

- Added `extract_mcmc()` to extract MCMC samples if the model is passed
  to tmbstan.

- Added the ability to predict from a model fitted with tmbstan. See the
  `tmbstan_model` argument in
  [`predict.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/predict.sdmTMB.md).

- Allowed for separate random field Matern range parameters for spatial
  and spatiotemporal fields. E.g. `sdmTMB(shared_range = FALSE)`

- Bounded the AR1 rho parameter between -0.999 and 0.999 to improve
  convergence; was -1 to 1. Please post an issue if this creates
  problems for your model.

- Added `map`, `start`, `lower`, and `upper` options to control model
  fitting. See
  [`sdmTMBcontrol()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMBcontrol.md).

- Added priors for all parameters. See `?sdmTMB::priors` and the
  `priors` argument in
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md). PC
  priors are available for the random fields. See
  [`?pc_matern`](https://sdmTMB.github.io/sdmTMB/reference/priors.md)
  and the details there.

- Moved many less-common arguments from
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md) to
  [`sdmTMBcontrol()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMBcontrol.md).

- Fix bug in
  [`sdmTMB_cv()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB_cv.md)
  where fitting and testing data splits were reversed. I.e., the small
  chunk was fit; the big chunk was tested.

## sdmTMB 0.0.15.9000

- Added experimental penalized complexity (PC) prior as used in INLA.
  See arguments `matern_prior_O` and `matern_prior_E`.

- Added back `normalize` argument to
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md) and
  default to `FALSE`. Setting to `TRUE` can dramatically speed up some
  model fits (~4 times for some test models).

## sdmTMB 0.0.14.9003

- Added vignette on making pretty maps of the output

## sdmTMB 0.0.14.9001

- Added some protections for possible user errors:
  - AR1 with a spatial-only model
  - Missing factor levels in time
  - Coordinate systems that are too big

## sdmTMB 0.0.14.9000

- Add `re_form_iid` to
  [`predict.sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/predict.sdmTMB.md).

- Add `map_rf` option to
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md).
  This lets you map (fix at their starting values of zero) all random
  fields to produce a classic GLM/GLMM.

## sdmTMB 0.0.13.9000

- Add IID random intercepts interface. E.g. `... + (1 | g)`
  [\#34](https://github.com/sdmTMB/sdmTMB/issues/34)

## sdmTMB 0.0.12.9000

- Add `epsilon_predictor` argument in
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md) to
  allow a model of the spatiotemporal variance through time.

## sdmTMB 0.0.11.9000

- Add `penalties` argument to allow for regularization.

## sdmTMB 0.0.10.9001

- Fix Student-t degrees of freedom in the randomized quantile residuals

## sdmTMB 0.0.10.9000

- Fixed parameter initialization for inverse links
  [\#35](https://github.com/sdmTMB/sdmTMB/issues/35)

- Switched Gamma ‘phi’ parameter to representing shape instead of CV to
  match glm(), glmmTMB(), etc.

## sdmTMB 0.0.9.9000

- Switched the density/abundance index calculation to use the link
  function as opposed to a hardcoded log() so that the `get_generic()`
  function can be used to grab things like standardized average values
  of the response across a grid. What used to be `log_total` in the raw
  TMB output is now `link_total` but most users you shouldn’t notice any
  difference.

## sdmTMB 0.0.8.9000

- Overhauled the simulation function. The function is now called
  `sdmTMB_sim()` and uses INLA functions instead of RandomFields
  functions for simulating the random fields.

- The simulation function can now accommodate all families and links and
  takes an INLA mesh as input.

## sdmTMB 0.0.7.9001

- Allow specifying degrees of freedom in the Student-t family
  [\#29](https://github.com/sdmTMB/sdmTMB/issues/29)

## sdmTMB 0.0.7.9000

- Added a [`tidy()`](https://generics.r-lib.org/reference/tidy.html)
  method (from broom and broom.mixed) to return a data frame of
  parameter estimates. The function can extract the fixed effects or the
  random effect parameters (variances, AR1 correlation, spatial range).

- Added an argument `extra_time` to
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md).
  This introduces additional time slices that you can then predict on if
  you want to interpolate or forecast. Internally, it uses Eric Ward’s
  ‘weights hack’. This is also useful if you have data unevenly spaced
  in time and you want the gaps evenly spaced for a random walk or AR1
  process (add any missing years to `extra_time`).

- `make_spde()` is now replaced with
  [`make_mesh()`](https://sdmTMB.github.io/sdmTMB/reference/make_mesh.md)
  and `make_spde()` has been soft deprecated.
  [`make_mesh()`](https://sdmTMB.github.io/sdmTMB/reference/make_mesh.md)
  carries through the x and y column names to the predict function and
  is more in line with the tidyverse style of taking a data frame first.

- [`make_mesh()`](https://sdmTMB.github.io/sdmTMB/reference/make_mesh.md)
  can accept `cutoff` as an argument (as in INLA), which is likely a
  better default way to specify the mesh since it scales across regions
  better and is line with the literature on INLA.

- [`make_mesh()`](https://sdmTMB.github.io/sdmTMB/reference/make_mesh.md)
  can use a binary search algorithm to find a cutoff that best matches a
  desired number of knots (thanks to Kelli Johnson for the idea).

- Barrier meshes are now possible. See `add_barrier_mesh()` for an
  example.

- There is a pkgdown website now that gets auto generated with GitHub
  actions.

- There is the start of a model description vignette. It is very much a
  work in progress.

## sdmTMB 0.0.6.9009

- Fixed bug in dlnorm

## sdmTMB 0.0.6.9005

- Fixed bug in predictions with standard errors where one(?) parameter
  (a breakpoint parameter) would be passed in at its initial instead of
  MLE value.

## sdmTMB 0.0.6.9004

- Fixed bug with predictions on new data in models with break points

- Overhauled cross validation function. The function now:

  - uses Eric’s weights hack so it can also be used for forecasting
  - initializes subsequent folds at the MLE of the first fold for
    considerable speed increases
  - works in parallel if a future plan initialized; see examples

- Added threshold parameters to the print method

- Added forecasting example with the weights hack

- Fixed bug in linear break point models

## sdmTMB 0.0.6.9002

- Fixed GAM predictions with all 0s in new data.

- Add linear and logistic threshold models.
  [\#17](https://github.com/sdmTMB/sdmTMB/issues/17)

## sdmTMB 0.0.5.9000

- Added parsing of mgcv formulas for splines.
  [\#16](https://github.com/sdmTMB/sdmTMB/issues/16)

- Added ability to predict with standard errors at the population level.
  This helps with making marginal-effect plots.
  [\#15](https://github.com/sdmTMB/sdmTMB/issues/15)

- Added optimization options to aid convergence. Also added
  [`run_extra_optimization()`](https://sdmTMB.github.io/sdmTMB/reference/run_extra_optimization.md)
  to run these on already fit models. Default is for no extra
  optimization.

- Added binomial likelihood to cross validation. Git hash `ee3f3ba`.

- Started keeping track of news in `NEWS.md`.
