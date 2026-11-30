# Plot Marginal Subgroup Treatment Effects

Creates a forest plot from a `subgroup_summary` object or list of
objects.

## Usage

``` r
# S3 method for class 'subgroup_summary'
plot(x, x_lab = NULL, title = NULL, ...)
```

## Arguments

- x:

  `subgroup_summary` or `list`. Object created by
  [`summary_subgroup_effects()`](https://openpharma.github.io/bonsaiforest2/reference/summary_subgroup_effects.md),
  or a named list of such objects for comparison plots.

- x_lab:

  `character(1)` or `NULL`. Custom label for x-axis.

- title:

  `character(1)` or `NULL`. Custom title for plot.

- ...:

  Additional arguments (currently unused).

## Value

`ggplot`. Forest plot visualization of subgroup treatment effects.

## Details

This function creates forest plots for subgroup treatment effects. It
supports two modes:

**Single Model Plot**: When `x` is a single `subgroup_summary` object,
creates a traditional forest plot with estimates and confidence
intervals displayed as text.

**Multiple Model Comparison**: When `x` is a named list of
`subgroup_summary` objects, creates a comparative plot where different
models are distinguished by colors and shapes. This is useful for
comparing one-way models vs global models, different prior
specifications, or sensitivity analyses.

## Examples

``` r
# \donttest{
fit <- run_brms_analysis(
  data = shrink_data,
  response_formula = y ~ trt,
  response_type = "continuous",
  unshrunk_terms_formula = ~ x1 + x2,
  shrunk_predictive_formula = ~ 0 + trt:x1 + trt:x2,
  shrunk_predictive_prior = "horseshoe(scale_global = 0.3)",
  chains = 1, iter = 500, warmup = 250, refresh = 0
)
#> Step 1: Preparing formula and data...
#> 
#> Step 2: Fitting the brms model...
#> Using default priors for unspecified effects:
#>   - intercept: brms default
#>   - unshrunk terms: brms default
#> Fitting brms model...
#> Compiling Stan program...
#> Start sampling
#> Warning: There were 2 divergent transitions after warmup. See
#> https://mc-stan.org/misc/warnings.html#divergent-transitions-after-warmup
#> to find out why this is a problem and how to eliminate them.
#> Warning: Examine the pairs() plot to diagnose sampling problems
#> Warning: Bulk Effective Samples Size (ESS) is too low, indicating posterior means and medians may be unreliable.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#bulk-ess
#> Warning: Tail Effective Samples Size (ESS) is too low, indicating posterior variances and tail quantiles may be unreliable.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#tail-ess
#> 
#> Analysis complete.
subgroup_summary <- summary_subgroup_effects(brms_fit = fit)
#> --- Calculating specific subgroup effects... ---
#> Step 1: Identifying subgroups and creating counterfactuals...
#> ...detected subgroup variable(s): x1_onehot, x2_onehot
#> Step 2: Generating posterior predictions...
#> Step 3: Calculating marginal effects...
#> Done.
plot(subgroup_summary, title = "Subgroup Effects")
#> Preparing data for plotting...
#> Generating plot...
#> Done.

# }
```
