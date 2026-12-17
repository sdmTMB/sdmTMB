# Checking the Laplace approximation

**If the code in this vignette has not been evaluated, a rendered
version is available on the [documentation
site](https://sdmTMB.github.io/sdmTMB/index.html) under ‘Articles’.**

``` r

library(sdmTMB)
library(ggplot2)
```

sdmTMB integrates over the random effects (e.g., the spatial and
spatiotemporal random fields) with the Laplace approximation via TMB
(Kristensen *et al.* 2016). The Laplace approximation treats the random
effects as Gaussian given the data and parameters. That is usually a
good approximation, but it can be poor when the data carry little
information about each random effect, such as with binary observations
or the encounter component of a delta model. When it is poor, variance
parameters can be biased, and so can derived quantities such as a
biomass index.

This article shows how to:

1.  check the Laplace approximation with
    [`check_laplace()`](https://sdmTMB.github.io/sdmTMB/reference/check_laplace.md),
    and
2.  if the check fails, sample the random effects with MCMC using the
    [SparseNUTS](https://github.com/noaa-afsc/SparseNUTS) package,
    holding the variance and correlation parameters at their maximum
    likelihood estimates, and use the samples for predictions and an
    index.

## Fitting a model

We will fit a delta-gamma model to the Pacific cod survey data, with
spatial and spatiotemporal random fields and a separate mean for each
year.

``` r

mesh <- make_mesh(pcod, c("X", "Y"), cutoff = 10)
fit <- sdmTMB(
  density ~ 0 + factor(year),
  data = pcod,
  mesh = mesh,
  family = delta_gamma(),
  time = "year",
  spatiotemporal = "iid",
  silent = FALSE
)
#> attempting to improve convergence with Newton update(s)
#> accepting parameters from Newton update
#> running TMB sdreport
```

``` r

sanity(fit)
#> ✔ Non-linear minimizer suggests successful convergence
#> ✔ Hessian matrix is positive definite
#> ✔ No extreme or very small eigenvalues detected
#> ✔ No gradients with respect to fixed effects are >= 0.001
#> ✔ No fixed-effect standard errors are NA
#> ✔ No standard errors look unreasonably large
#> ✔ No sigma parameters are < 0.01
#> ✔ No sigma parameters are > 100
#> ✔ Range parameters don't look unreasonably large
```

## Checking the Laplace approximation

[`check_laplace()`](https://sdmTMB.github.io/sdmTMB/reference/check_laplace.md)
simulates new data and random effects from the fitted model many times.
For each simulated dataset, it calculates the gradient of the marginal
log likelihood at the parameter values used to simulate. If the Laplace
approximation is accurate, these gradients should average to zero. The
function is a small wrapper for
[`RTMB::checkConsistency()`](https://rdrr.io/pkg/RTMB/man/TMB-interface.html)
(Kristensen *et al.* 2026). See
[`?check_laplace`](https://sdmTMB.github.io/sdmTMB/reference/check_laplace.md)
for details.

``` r

set.seed(1)
check <- check_laplace(fit, n = 200)
check
#> Laplace approximation check (200 simulations)
#> 
#> Marginal p-value (Laplace approximation): <2e-16
#> Joint p-value (simulation vs. likelihood): 0.18
#> 
#> Estimated bias in each parameter (internal scale), largest first:
#>    parameter    bias    se bias/se
#>  ln_tau_E[1]  0.4461 0.333  1.3389
#>  ln_tau_O[1]  0.1347 0.200  0.6750
#>  ln_kappa[1] -0.1016 0.179 -0.5677
#>       ln_phi -0.0222 0.054 -0.4112
#>  ln_kappa[2]  0.0966 0.289  0.3341
#>      b_j2[3]  0.0515 0.183  0.2813
#>  ln_tau_E[2] -0.1227 0.459 -0.2677
#>      b_j2[5]  0.0515 0.195  0.2644
#>       b_j[9] -0.1076 0.469 -0.2292
#>       b_j[1] -0.0902 0.475 -0.1900
#>       b_j[7] -0.0872 0.466 -0.1870
#>      b_j2[1]  0.0365 0.198  0.1841
#>       b_j[3] -0.0697 0.471 -0.1481
#>      b_j2[6]  0.0254 0.199  0.1280
#>  ln_tau_O[2] -0.0565 0.490 -0.1154
#>      b_j2[4]  0.0220 0.196  0.1123
#>       b_j[4] -0.0478 0.468 -0.1022
#>       b_j[5] -0.0381 0.469 -0.0813
#>      b_j2[7]  0.0131 0.176  0.0746
#>       b_j[2] -0.0344 0.468 -0.0734
#>      b_j2[2] -0.0117 0.184 -0.0636
#>       b_j[8]  0.0139 0.467  0.0298
#>      b_j2[8] -0.0051 0.184 -0.0276
#>       b_j[6]  0.0034 0.468  0.0072
#>      b_j2[9]  0.0004 0.204  0.0020
```

The marginal p-value tests whether the gradients average to zero. Here
it is very small, so the Laplace approximation is not accurate here.

A small p-value alone doesn’t mean the problem matters: with enough
simulations, even a tiny error is detectable. So look at the estimated
bias in each parameter compared to its standard error (`bias/se`), which
the output sorts from largest to smallest. The bias is on the internal
(e.g., log) scale that sdmTMB estimates parameters on. Parameters with
more than one element are numbered: in a delta model, `[1]` is the
encounter (binomial) component and `[2]` is the positive (gamma)
component for parameters such as `ln_tau_E`. The fixed effects are
numbered in order, with `b_j` for the encounter component and `b_j2` for
the positive component.

The largest bias is in `ln_tau_E[1]`, which controls the spatiotemporal
standard deviation in the encounter component. A bias that is a
substantial fraction of the standard error (here, more than one standard
error) is worth taking seriously. If all the biases were a small
fraction of their standard errors, we could stop here and keep the
Laplace approximation.

The joint test checks that the model’s simulator matches its likelihood.
A small joint p-value points to a problem with the model’s code rather
than with the Laplace approximation.

## Sampling the random effects with SparseNUTS

One fix is to sample the random effects with MCMC instead of
approximating them. Sampling all parameters is possible, but the
variance and correlation parameters are often slow to mix and need
priors. A practical alternative is to fix those parameters at their
maximum likelihood estimates and sample the fixed effects and random
effects. These sample quickly, and the Laplace approximation’s Gaussian
assumption no longer enters predictions or the index.

We fix (map) every parameter except the fixed effects (`b_j` and `b_j2`)
at its estimate.

``` r

pars <- get_pars(fit)
hyper <- setdiff(unique(names(fit$tmb_obj$par)), c("b_j", "b_j2"))
hyper
map <- lapply(pars[hyper], function(x) factor(rep(NA, length(x))))
fit_fixed <- update(
  fit,
  control = sdmTMBcontrol(start = pars[hyper], map = map),
  bayesian = TRUE
)
#> ℹ Initiating `ln_tau_O` at specified starting value(s) of:
#> 0.109, 0.713
#> ℹ Initiating `ln_tau_E` at specified starting value(s) of:
#> 1.379, 0.009
#> ℹ Initiating `ln_kappa` at specified starting value(s) of:
#> -2.272, -2.272, -1.534, -1.534
#> ℹ Initiating `ln_phi` at specified starting value(s) of:
#> 0.071
#> ℹ Fixing or mirroring `ln_tau_O`
#> ℹ Fixing or mirroring `ln_tau_E`
#> ℹ Fixing or mirroring `ln_kappa`
#> ℹ Fixing or mirroring `ln_phi`
#> attempting to improve convergence with Newton update(s)
#> accepting parameters from Newton update
#> running TMB sdreport
```

The `bayesian = TRUE` argument turns on Jacobian adjustments for
transformed parameters. It has no effect here, since all transformed
parameters are fixed, but it is good practice for any model passed to a
sampler.

SparseNUTS is not on CRAN. To install it, first install its dependency
StanEstimators (here from R-universe, which avoids compiling it), then
install SparseNUTS from GitHub:

``` r

install.packages("StanEstimators",
  repos = c("https://andrjohns.r-universe.dev", "https://cloud.r-project.org"))
remotes::install_github("noaa-afsc/SparseNUTS")
```

[`SparseNUTS::sample_snuts()`](https://noaa-afsc.github.io/SparseNUTS/reference/sample_snuts.html)
samples a TMB model with the no-U-turn sampler from Stan. It uses the
sparse precision matrix from the fitted model to rescale the posterior
and remove its correlations and to choose starting values, so it needs
only a short warmup (Monnahan *et al.* 2026). Leaving `num_warmup` at
its default lets the package pick the warmup length. **Ordinarily, you
would use more samples (e.g., try 500 or 1000), but we use only 200 here
so that this vignette article can build quickly on a server.** The model
is already optimized above, so we set `skip_optimization = TRUE`.

``` r

samp <- SparseNUTS::sample_snuts(
  fit_fixed$tmb_obj,
  num_samples = 200,
  chains = 4,
  cores = 4,
  skip_optimization = TRUE,
  seed = 1,
  refresh = 0
)
```

By default, in this case, SparseNUTS used 150 warmup iterations.

Before using the samples, check the diagnostics. Following Vehtari *et
al.* (2021), look for no divergent transitions, R-hat values below 1.01,
and a minimum bulk effective sample size (ESS) of at least 400 (100 per
chain). With thousands of random effects, a few R-hat values may land
just above 1.01 by chance.

``` r

samp
#> Model 'RTMB' has 4118 pars and was fit using SNUTS with a 'sparse' metric
#> 4 chain(s) of 350 total iterations (150 warmup) were used
#> Run time per chain: average= 1.77 and max= 1.94 minutes 
#> Min bulk ESS=253.8 (31.73%) [lp__] and maximum Rhat=1.054 [epsilon_st[1569]]
#> There were 0 divergences after warmup
```

If these checks fail, run more samples (`num_samples`) or see the
[SparseNUTS documentation](https://noaa-afsc.github.io/SparseNUTS/) for
tuning options.

## Predictions and an index from the samples

To predict, pass a matrix of posterior draws to
[`predict()`](https://rdrr.io/r/stats/predict.html) through
`mcmc_samples`, with one row per parameter and one column per draw.
`extract_samples()` returns one row per draw, so we transpose it.
Predicting on a large grid for thousands of draws uses a lot of memory,
so we keep every 2nd draw (400 in total), which is plenty for an index
here.

``` r

draws <- t(as.matrix(SparseNUTS::extract_samples(samp)))
draws <- draws[, seq(1, ncol(draws), by = 2)]
grid <- replicate_df(qcs_grid, "year", unique(pcod$year))
pred <- predict(fit_fixed, newdata = grid, mcmc_samples = draws)
dim(pred)
#> [1] 65826   400
```

Each column is one posterior draw of the prediction (in link space) for
every grid cell. For example, the posterior mean and standard deviation
for 2017:

``` r

grid$mean <- apply(exp(pred), 1, mean)
ggplot(subset(grid, year == 2017), aes(X, Y, fill = mean)) +
  geom_raster() +
  scale_fill_viridis_c(trans = "sqrt") +
  coord_fixed() +
  labs(fill = "Posterior\nmean density")
```

![](laplace-check_files/figure-html/predict-map-1.png)

[`get_index_sims()`](https://sdmTMB.github.io/sdmTMB/reference/get_index_sims.md)
sums the draws over the grid in each year. The grid cells are 2 km x 2
km, so each has an area of 4 km². We summarize the draws with their
mean, which is what the bias-corrected index from
[`get_index()`](https://sdmTMB.github.io/sdmTMB/reference/get_index.md)
estimates.

``` r

index_mcmc <- get_index_sims(pred, area = rep(4, nrow(grid)), est_function = mean)
```

We can ignore that warning, which doesn’t know that `pred` comes from
MCMC sampling vs. sampling from the TMB joint precision matrix.

For comparison, here is the index from the Laplace approximation with
bias correction:

``` r

index_laplace <- get_index(fit, newdata = grid, area = 4, bias_correct = TRUE)
```

``` r

index_mcmc$method <- "SparseNUTS"
index_laplace$method <- "Laplace"
cols <- c("year", "est", "lwr", "upr", "method")
both <- rbind(index_laplace[, cols], index_mcmc[, cols])
ggplot(both, aes(year, est / 1000)) +
  geom_line(aes(colour = method)) +
  geom_ribbon(aes(ymin = lwr / 1000, ymax = upr / 1000, fill = method), alpha = 0.3) +
  coord_cartesian(ylim = c(0, NA)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Year", y = "Biomass", colour = "Method", fill = "Method") +
  scale_colour_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  theme_light()
```

![](laplace-check_files/figure-html/index-plot-1.png)

The ratio of the two indices and of their standard errors (on the log
scale):

``` r

data.frame(
  year = index_laplace$year,
  ratio = index_laplace$est / index_mcmc$est,
  se_ratio = index_laplace$se / index_mcmc$se
)
#>   year     ratio  se_ratio
#> 1 2003 0.9362025 1.0214871
#> 2 2004 0.9521230 0.8963678
#> 3 2005 0.9500067 0.8771478
#> 4 2007 0.9616367 0.9333223
#> 5 2009 0.9473764 0.9186028
#> 6 2011 0.9281841 0.8790455
#> 7 2013 0.9363181 0.8787502
#> 8 2015 0.9244860 0.8752727
#> 9 2017 0.9458313 0.8975386
```

In this example, the Laplace index is somewhat lower than the MCMC index
in every year and its standard errors are slightly narrower. The
differences are modest relative to the uncertainty, but they are
consistent across years.

## Summary

- Run
  [`check_laplace()`](https://sdmTMB.github.io/sdmTMB/reference/check_laplace.md)
  on models whose estimates matter (e.g., when using a standardized
  index in a stock assessment), especially those with binary data or
  delta families.
- Judge the result by the size of the biases relative to the standard
  errors, not by the p-value alone.
- If the biases are large, sample the fixed and random effects with
  [`SparseNUTS::sample_snuts()`](https://noaa-afsc.github.io/SparseNUTS/reference/sample_snuts.html),
  holding the variance and correlation parameters at their maximum
  likelihood estimates, and check R-hat, ESS and divergences.
- Pass the draws to `predict(..., mcmc_samples = )` and
  [`get_index_sims()`](https://sdmTMB.github.io/sdmTMB/reference/get_index_sims.md)
  for predictions and an index.

## References

Kristensen, K., Nielsen, A., Albertsen, C.M., Berg, C.W. & Trijoulet, V.
(2026). [RTMB: An R package for fitting latent variable models with
Template Model Builder](https://doi.org/10.1002/ece3.74572). *Ecology
and Evolution*, **16**, e74572.

Kristensen, K., Nielsen, A., Berg, C.W., Skaug, H. & Bell, B.M. (2016).
[TMB: Automatic differentiation and Laplace
approximation](https://doi.org/10.18637/jss.v070.i05). *Journal of
Statistical Software*, **70**, 1–21.

Monnahan, C.C., Kristensen, K., Thorson, J.T. & Carpenter, B. (2026).
Leveraging sparsity to improve no-U-turn sampling efficiency for
hierarchical Bayesian models. Retrieved from
<https://arxiv.org/abs/2603.02437>

Vehtari, A., Gelman, A., Simpson, D., Carpenter, B. & Bürkner, P.-C.
(2021). [Rank-normalization, folding, and localization: An improved
R-hat for assessing convergence of MCMC (with
discussion)](https://doi.org/10.1214/20-BA1221). *Bayesian Analysis*,
**16**, 667–718.
