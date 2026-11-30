# Fit a Bayesian Hierarchical Model using brms

This function serves as a wrapper to fit a Bayesian model using the
`brms` package. It uses a formula and data prepared by
`prepare_formula_model` and simplifies the process of assigning complex
priors to the different non-linear components of the model.

## Usage

``` r
fit_brms_model(
  prepared_model,
  intercept_prior = NULL,
  unshrunk_prior = NULL,
  shrunk_prognostic_prior = NULL,
  shrunk_predictive_prior = NULL,
  stanvars = NULL,
  ...
)
```

## Arguments

- prepared_model:

  A list object. Object returned from
  [`prepare_formula_model()`](https://openpharma.github.io/bonsaiforest2/reference/prepare_formula_model.md)
  containing the elements: `formula` (a `brmsformula` object), `data` (a
  modified `data.frame` with appropriate contrast coding),
  `response_type` (a character string), and `trt_var` (a character
  string). The `trt_var` element is stored as an attribute on the fitted
  model for use by downstream functions like
  [`estimate_subgroup_effects()`](https://openpharma.github.io/bonsaiforest2/reference/estimate_subgroup_effects.md).

- intercept_prior:

  A character string, `brmsprior` object, or `NULL`. Prior specification
  for the model intercept in the `unshrunktermeffect` component. Not
  used for survival models (Cox models have no intercept).

- unshrunk_prior:

  A character string, `brmsprior` object, or `NULL`. Prior specification
  for unshrunk terms in the `unshrunktermeffect` component (excludes
  intercept). These are main effects and interactions for which no
  regularization is desired.

- shrunk_prognostic_prior:

  A character string, `brmsprior` object, or `NULL`. Prior specification
  for regularized prognostic effects in the `shprogeffect` component.
  These are main effects for which strong shrinkage/regularization is
  desired.

- shrunk_predictive_prior:

  A character string, `brmsprior` object, or `NULL`. Prior specification
  for regularized predictive effects (treatment interactions) in the
  `shpredeffect` component. These are treatment interactions for which
  strong shrinkage/regularization is desired.

- stanvars:

  A `stanvars` object or `NULL`. Custom Stan code created via
  [`brms::stanvar()`](https://paulbuerkner.com/brms/reference/stanvar.html)
  for implementing hierarchical priors or other advanced Stan
  functionality. See the brms documentation for details on creating
  `stanvars` objects.

- ...:

  Additional arguments passed to
  [`brms::brm()`](https://paulbuerkner.com/brms/reference/brm.html).
  Common arguments include `chains` (number of MCMC chains), `iter`
  (number of iterations per chain), `cores` (number of CPU cores to
  use), `backend` (Stan backend), and `refresh` (progress update
  frequency).

## Value

`brmsfit`. Fitted Bayesian model object with attributes: `response_type`
(`character`), `model_data` (`data.frame`), and `trt_var` (`character`)
for downstream analysis functions.

## Prior Specification

Priors are specified separately for each model component using dedicated
parameters. This provides explicit control and prevents errors. The
function accepts prior definitions as character strings (e.g.,
`"normal(0, 2.5)"`) or as `brmsprior` objects for complex hierarchical
or parameter-specific priors.

**Available prior parameters:**

- `intercept_prior`: Prior for the intercept in the unshrunk component

- `unshrunk_prior`: Prior for all unshrunk terms (main effects you
  trust)

- `shrunk_prognostic_prior`: Prior for shrunk prognostic effects
  (regularized)

- `shrunk_predictive_prior`: Prior for shrunk predictive effects
  (regularized)

**Default Priors by Response Type and Model Structure:**

If you don't specify priors, the function uses sensible defaults that
adapt to the model structure:

**For all response types (continuous, binary, count, survival):**

- `intercept_prior`: `NULL` (brms default)

- `unshrunk_prior`: `NULL` (brms default)

- `shrunk_prognostic_prior`: `horseshoe(1)` (strong regularization)

- `shrunk_predictive_prior`: `horseshoe(1)` (strong regularization)

**For models with random effects (One-way model) (pipe-pipe `||`
syntax):**

Random effects in shrunk predictive terms (e.g.,
`~ (0 + trt || subgroup)`) automatically receive `normal(0, 1)` priors
on the standard deviation scale for each coefficient and group
combination, regardless of the shrunk_predictive_prior setting. For
example:

- `prior(normal(0, 1), class = "sd", coef = "trt", group = "subgroup")`

**Example:**

    fit_brms_model(
      prepared_model = prepared,
      unshrunk_prior = "normal(0, 2.5)",
      shrunk_prognostic_prior = "horseshoe(1)",
      shrunk_predictive_prior = "horseshoe(1)"
    )

## Examples

``` r
if (require("brms") && require("survival")) {
  # 1. Create Sample Data
  set.seed(123)
  n <- 100
  sim_data <- data.frame(
    time = round(runif(n, 1, 100)),
    status = sample(0:1, n, replace = TRUE),
    trt = sample(0:1, n, replace = TRUE),
    age = rnorm(n, 50, 10),
    region = sample(c("A", "B"), n, replace = TRUE),
    subgroup = sample(c("S1", "S2", "S3"), n, replace = TRUE)
  )
  sim_data$trt <- factor(sim_data$trt, levels = c(0, 1))
  sim_data$region <- as.factor(sim_data$region)
  sim_data$subgroup <- as.factor(sim_data$subgroup)

  # 2. Prepare the formula and data using colon syntax with recommended ~ 0 + for shrunk terms
  prepared_model <- prepare_formula_model(
    data = sim_data,
    response_formula = Surv(time, status) ~ trt,
    shrunk_predictive_formula = ~ 0 + trt:subgroup,
    unshrunk_terms_formula = ~ age,
    shrunk_prognostic_formula = ~ 0 + subgroup,
    response_type = "survival",
    stratification_formula = ~ region
  )

  # 2b. Alternatively, using one-way model (random effects) with pipe-pipe notation
  # prepared_model <- prepare_formula_model(
  #   data = sim_data,
  #   response_formula = Surv(time, status) ~ trt,
  #   unshrunk_terms_formula = ~ age,
  #   shrunk_predictive_formula = ~ (0 + trt || subgroup),
  #   response_type = "survival",
  #   stratification_formula = ~ region
  # )

  # 3. Fit the model
  # \donttest{
  fit <- fit_brms_model(
    prepared_model = prepared_model,
    unshrunk_prior = "normal(0, 2)",
    shrunk_prognostic_prior = "horseshoe(scale_global = 1)",
    shrunk_predictive_prior = "horseshoe(scale_global = 1)",
    chains = 2, iter = 1000, warmup = 500, refresh = 0
  )

  print(fit)
  # }
}
#> Loading required package: brms
#> Loading required package: Rcpp
#> Loading 'brms' package (version 2.23.0). Useful instructions
#> can be found by typing help('brms'). A more detailed introduction
#> to the package is available through vignette('brms_overview').
#> 
#> Attaching package: ‘brms’
#> The following object is masked from ‘package:stats’:
#> 
#>     ar
#> Loading required package: survival
#> 
#> Attaching package: ‘survival’
#> The following object is masked from ‘package:brms’:
#> 
#>     kidney
#> Response type is 'survival'. Modeling the baseline hazard explicitly using bhaz().
#> Applying stratification: estimating separate baseline hazards by 'region'.
#> Fitting brms model...
#> Compiling Stan program...
#> Start sampling
#> Warning: There were 5 divergent transitions after warmup. See
#> https://mc-stan.org/misc/warnings.html#divergent-transitions-after-warmup
#> to find out why this is a problem and how to eliminate them.
#> Warning: Examine the pairs() plot to diagnose sampling problems
#> Warning: Tail Effective Samples Size (ESS) is too low, indicating posterior variances and tail quantiles may be unreliable.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#tail-ess
#> Warning: There were 5 divergent transitions after warmup. Increasing adapt_delta above 0.8 may help. See http://mc-stan.org/misc/warnings.html#divergent-transitions-after-warmup
#>  Family: cox 
#>   Links: mu = log 
#> Formula: time | cens(1 - status) + bhaz(Boundary.knots = c(0.02, 99.98), knots = c(24, 46, 69), intercept = FALSE, gr = region) ~ unshrunktermeffect + shprogeffect + shpredeffect 
#>          unshrunktermeffect ~ 0 + age + trt
#>          shprogeffect ~ 0 + subgroup
#>          shpredeffect ~ 0 + trt:subgroup
#>    Data: data (Number of observations: 100) 
#>   Draws: 2 chains, each with iter = 1000; warmup = 500; thin = 1;
#>          total post-warmup draws = 1000
#> 
#> Regression Coefficients:
#>                             Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS
#> unshrunktermeffect_age          0.01      0.01    -0.01     0.02 1.01      778
#> unshrunktermeffect_trt          0.04      0.43    -0.82     0.93 1.00      629
#> shprogeffect_subgroupS1         0.20      0.35    -0.34     1.03 1.00      443
#> shprogeffect_subgroupS2        -0.10      0.30    -0.89     0.40 1.00      660
#> shprogeffect_subgroupS3         0.10      0.28    -0.40     0.83 1.00      451
#> shpredeffect_trt:subgroupS1    -0.02      0.38    -0.88     0.86 1.00      739
#> shpredeffect_trt:subgroupS2    -0.18      0.42    -1.28     0.48 1.00      773
#> shpredeffect_trt:subgroupS3     0.12      0.40    -0.59     1.05 1.00      472
#>                             Tail_ESS
#> unshrunktermeffect_age           744
#> unshrunktermeffect_trt           565
#> shprogeffect_subgroupS1          759
#> shprogeffect_subgroupS2          513
#> shprogeffect_subgroupS3          725
#> shpredeffect_trt:subgroupS1      599
#> shpredeffect_trt:subgroupS2      699
#> shpredeffect_trt:subgroupS3      674
#> 
#> Draws were sampled using sampling(NUTS). For each parameter, Bulk_ESS
#> and Tail_ESS are effective sample size measures, and Rhat is the potential
#> scale reduction factor on split chains (at convergence, Rhat = 1).
```
