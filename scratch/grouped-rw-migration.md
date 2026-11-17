# Migrating from `dev-mvrw` to `grouped-rw`

Steps for code that fit models with `experimental = list(groups = ...)` on the
old `dev-mvrw` branch.

1. **Refit saved models.** Fits saved from `dev-mvrw` used the old C++
   backend and won't work with `predict()`, `simulate()`, or other methods on
   this branch. The call itself doesn't change:
   `experimental = list(groups = "grp")`.

2. **Rename `sigma_U` to `sigma_E`.** The grouped fields now share the
   ordinary spatiotemporal variance parameter.
   - `as.list(fit$sd_report, "Estimate", report = TRUE)$sigma_U` (and
     `log_sigma_U`) becomes `$sigma_E` (and `log_sigma_E`).
   - It now also appears in `tidy(fit, "ran_pars")` as `sigma_E` and in
     `print()` as "Spatiotemporal RW SD".

3. **Rename `ln_tau_U` to `ln_tau_E`** anywhere you set starting values or a
   map, such as `sdmTMBcontrol(start = ...)` or `map = ...`.

4. **Check priors.** `sdmTMBpriors(matern_st = pc_matern(...))` now applies
   to the grouped fields. On the old branch it had no effect on them.

5. **Rename report slots if you read them directly.**
   - `upsilon_st_A_vec` becomes `epsilon_st_A_vec`.
   - `proj_upsilon_st_A_vec` becomes `proj_epsilon_st_A_vec`.
   - The `epsilon_st` column from `predict()` is unchanged.

6. **Indexes now work.** `do_index` is defunct on main. Use
   `get_index(fit, newdata = grid)`, and include the group column in `grid`;
   you get one index for whichever group level(s) the grid contains.

7. **`project()` errors on grouped fits.** That wasn't handled on the old
   branch.

Unchanged: the `upsilon_stg` parameter name and its shape (vertex × time ×
group × component), the data names `n_groups`, `group_i`, and
`proj_group_i`, and the rules on groups (factor column,
`spatiotemporal = "rw"`, no delta or multi-family models).

The main branch also removed `experimental$epsilon_model` and
`experimental$epsilon_predictor` and deprecated
`predict(..., return_tmb_object = TRUE)`, but those aren't specific to this
feature.
