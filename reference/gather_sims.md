# Extract parameter simulations from the joint precision matrix

`spread_sims()` returns a wide-format data frame. `gather_sims()`
returns a long-format data frame. The format matches the format in the
tidybayes `spread_draws()` and `gather_draws()` functions.

## Usage

``` r
spread_sims(object, nsim = 200)

gather_sims(object, nsim = 200)
```

## Arguments

- object:

  Output from
  [`sdmTMB()`](https://sdmTMB.github.io/sdmTMB/reference/sdmTMB.md).

- nsim:

  The number of simulation draws.

## Value

A data frame. `gather_sims()` returns a long-format data frame:

- `.iteration`: the sample ID

- `.variable`: the parameter name

- `.value`: the parameter sample value

`spread_sims()` returns a wide-format data frame:

- `.iteration`: the sample ID

- columns for each parameter with a sample per row

With `share_range = FALSE`, `range` is for the spatial field and
`range_spatiotemporal` is for the spatiotemporal field. With more than
one spatially varying coefficient, their SDs are named `sigma_Z_`
followed by the coefficient name, or `sigma_Z` if they all share one SD.

## Examples

``` r
m <- sdmTMB(density ~ depth_scaled,
  data = pcod_2011, mesh = pcod_mesh_2011, family = tweedie())
head(spread_sims(m, nsim = 10))
#>   .iteration X.Intercept. depth_scaled    range      phi tweedie_p  sigma_O
#> 1          1     2.419359   -0.8462556 22.13833 15.09457  1.593622 1.991023
#> 2          2     2.936434   -0.6770026 98.77122 13.51913  1.603369 1.092105
#> 3          3     2.757140   -0.5972525 13.92147 16.26669  1.581942 2.485183
#> 4          4     2.747302   -0.4767804 17.23270 14.95400  1.593083 2.953871
#> 5          5     3.022775   -0.6908099 69.14661 14.89779  1.589412 2.026469
#> 6          6     3.016050   -0.5815699 37.14867 15.04742  1.610290 1.925919
head(gather_sims(m, nsim = 10))
#>   .iteration    .variable   .value
#> 1          1 X.Intercept. 3.017320
#> 2          2 X.Intercept. 2.774385
#> 3          3 X.Intercept. 2.719869
#> 4          4 X.Intercept. 3.467361
#> 5          5 X.Intercept. 3.487347
#> 6          6 X.Intercept. 3.477467
samps <- gather_sims(m, nsim = 1000)

if (require("ggplot2", quietly = TRUE)) {
  ggplot(samps, aes(.value)) + geom_histogram() +
    facet_wrap(~.variable, scales = "free_x")
}
#> `stat_bin()` using `bins = 30`. Pick better value `binwidth`.
```
