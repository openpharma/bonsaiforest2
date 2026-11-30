# Combine Multiple Subgroup Summaries for Comparison Plotting

Combines estimates from multiple subgroup summary objects into a single
summary object that can be plotted to compare models.

## Usage

``` r
combine_summaries(summary_list)
```

## Arguments

- summary_list:

  Named list of `subgroup_summary` objects.

## Value

`subgroup_summary`. Combined object with a "Model" column in estimates.

## Examples

``` r
# \donttest{
fit_oneway <- run_brms_analysis(
  data = shrink_data,
  response_formula = y ~ trt,
  response_type = "continuous",
  unshrunk_terms_formula = ~ x1,
  shrunk_predictive_formula = ~ (0 + trt || x1),
  shrunk_predictive_prior = brms::set_prior("normal(0, 0.3)", class = "sd"),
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
#> 
#> Analysis complete.
fit_global <- run_brms_analysis(
  data = shrink_data,
  response_formula = y ~ trt,
  response_type = "continuous",
  unshrunk_terms_formula = ~ x1,
  shrunk_predictive_formula = ~ 0 + trt:x1,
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
#> Warning: There were 4 divergent transitions after warmup. See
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

combined <- combine_summaries(list(
  "One-way model" = summary_subgroup_effects(brms_fit = fit_oneway),
  "Global model" = summary_subgroup_effects(brms_fit = fit_global)
))
#> --- Calculating specific subgroup effects... ---
#> Step 1: Identifying subgroups and creating counterfactuals...
#> ...detected subgroup variable(s): x1
#> Step 2: Generating posterior predictions...
#> Step 3: Calculating marginal effects...
#> Done.
#> --- Calculating specific subgroup effects... ---
#> Step 1: Identifying subgroups and creating counterfactuals...
#> ...detected subgroup variable(s): x1_onehot
#> Step 2: Generating posterior predictions...
#> Step 3: Calculating marginal effects...
#> Done.
plot(combined)
#> Preparing data for plotting...
#> Generating plot...
#> Done.

# }
```
