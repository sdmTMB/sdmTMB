# Check the Laplace approximation with simulation

Tests whether the Laplace approximation is accurate for a fitted model
with the simulation check of
[`RTMB::checkConsistency()`](https://rdrr.io/pkg/RTMB/man/TMB-interface.html).
Each simulation draws new random effects and observations from the
fitted model and takes the gradient of the marginal negative log
likelihood at the fitted fixed effects. If the Laplace approximation is
accurate, these gradients average zero.

## Usage

``` r
check_laplace(object, n = 100, ...)

# S3 method for class 'sdmTMB_laplace_check'
print(x, digits = 2, ...)
```

## Arguments

- object:

  An object from
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md).

- n:

  Number of simulations. Must be greater than the number of estimated
  (non-random) parameters, `length(object$model$par)`, so that
  [`summary()`](https://rdrr.io/r/base/summary.html) can invert the
  covariance of the simulated gradients. A few hundred gives a more
  reliable test.

- ...:

  Passed to
  [`RTMB::checkConsistency()`](https://rdrr.io/pkg/RTMB/man/TMB-interface.html).
  For example, `estimate = TRUE` also refits the model to each simulated
  data set.

- x:

  An object from `check_laplace()`.

- digits:

  Number of significant digits to print.

## Value

An object of class `sdmTMB_laplace_check` (which also inherits from
`checkConsistency`). Printing it shows (1) the marginal p-value, a test
of whether the Laplace approximation is accurate, (2) the joint p-value,
a test of whether the model's simulation and likelihood agree, which
should not be small, and (3) the implied bias in each estimated
parameter (on its internal scale, e.g., `ln_tau_O`) next to its standard
error. Parameters with more than one element are numbered in order
(e.g., `ln_tau_E[1]` and `ln_tau_E[2]` for the two components of a delta
model). [`summary()`](https://rdrr.io/r/base/summary.html) returns these
as a list (`marginal$p.value`, `marginal$bias`, `joint$p.value`).

## Details

If the marginal p-value is small but the joint p-value is not, the
Laplace approximation is likely inaccurate for this model. Small
p-values can arise from a small but real bias, so look at the size of
each bias compared to its standard error (`bias/se` in the printed
output, which is sorted by its absolute value). A bias that is small
relative to the standard error is unlikely to matter. Whether a larger
one matters depends on how the parameter affects the quantities you're
interested in. The bias estimates are themselves noisy, so use more
simulations before acting on a borderline result.

Priors on fixed effects (see
[`sdmTMBpriors()`](https://sdmTMB.github.io/sdmTMB/reference/priors.md))
add their gradient to both tests, so check a model fit without them.

The check first tries RTMB's faster method, which tapes the model once
with the observations as parameters. Some families can't be taped this
way; for those, the model is rebuilt for each simulation instead, which
is slower.

Models fit with REML (`reml = TRUE`) can't be checked, since their fixed
effects are integrated as random effects and aren't simulated.

## References

Kristensen, K., Nielsen, A., Berg, C. W., Skaug, H., & Bell, B. M.
(2016). TMB: Automatic differentiation and Laplace approximation.
Journal of Statistical Software, 70(5), 1–21.
[doi:10.18637/jss.v070.i05](https://doi.org/10.18637/jss.v070.i05)

Kristensen, K., Nielsen, A., Albertsen, C. M., Berg, C. W., & Trijoulet,
V. (2026). RTMB: An R package for fitting latent variable models with
Template Model Builder. Ecology and Evolution, 16(11), e74572.
[doi:10.1002/ece3.74572](https://doi.org/10.1002/ece3.74572)

## Examples

``` r
mesh <- make_mesh(pcod_2011, c("X", "Y"), cutoff = 10)
fit <- sdmTMB(present ~ 1, data = pcod_2011, mesh = mesh, family = binomial())
set.seed(1)
chk <- check_laplace(fit, n = 100)
chk
#> Laplace approximation check (100 simulations)
#> 
#> Marginal p-value (Laplace approximation): 0.08
#> Joint p-value (simulation vs. likelihood): 0.84
#> 
#> Estimated bias in each parameter (internal scale), largest first:
#>  parameter    bias   se bias/se
#>   ln_tau_O  0.0476 0.29   0.167
#>   ln_kappa -0.0170 0.26  -0.066
#>        b_j  0.0089 0.39   0.023
s <- summary(chk)
s$marginal$p.value
#> [1] 0.0800742
```
