# Create a publication-ready summary table of a fitted `mltsfit` model

Create a summary table containing posterior estimates and credible
intervals for fixed effects, random effect standard deviations, random
effect correlations, and optionally predictors of random effects.

## Usage

``` r
mlts_tab(
  fit,
  bpe = c("mean", "median"),
  ci.level = 0.95,
  cols = NULL,
  add_RE = TRUE,
  add_cor = TRUE,
  add_ranef_pred = FALSE,
  add_cis = TRUE,
  add_cor_cis = TRUE,
  cor_diag_string = "-",
  FE_prefix = "FE__",
  RE_prefix = "RE__",
  RE_pred_prefix = "Par.ON__",
  RE_cor_prefix = "RE COR__",
  NA_string = " ",
  digits = 2,
  digits_cor_ci = 2,
  out_as_list = TRUE
)
```

## Arguments

- fit:

  An object of class `mltsfit`.

- bpe:

  Character. The Bayesian posterior estimate to report. Either `"mean"`
  (the default) or `"median"`.

- ci.level:

  Numeric. The desired width of the credible interval, specified as a
  value between 0 and 1. Defaults to `.95`.

- cols:

  Character vector. Additional summary statistics to include in the
  table. These correspond to the column names returned by
  `rstan::summary()`, such as `"sd"`, `"se_mean"`, `"n_eff"`, and
  `"Rhat"`. The selected posterior estimate and credible interval
  columns are added automatically.

- add_RE:

  Logical. Whether to include random effect standard deviations in the
  summary table. Defaults to `TRUE`.

- add_cor:

  Logical. Whether to include the correlation matrix of the random
  effects. Defaults to `TRUE`.

- add_ranef_pred:

  Logical. Whether to include predictors of random effects in the
  summary table. Defaults to `FALSE`.

- add_cis:

  Logical. Whether to include posterior credible intervals for the
  reported parameters. Defaults to `TRUE`.

- add_cor_cis:

  Logical. Whether to report credible intervals for random effect
  correlations. Defaults to `TRUE`. If `FALSE`, the upper triangular
  part of the correlation matrix is left blank.

- cor_diag_string:

  Character. String used to represent the diagonal elements of the
  random effect correlation matrix. Defaults to `"-"`.

- FE_prefix:

  Character. Prefix added to the column names containing fixed effect
  estimates and summary statistics. Defaults to `"FE__"`.

- RE_prefix:

  Character. Prefix added to the column names containing random effect
  standard deviations and summary statistics. Defaults to `"RE__"`.

- RE_pred_prefix:

  Character. Prefix added to the column names containing estimates of
  predictors of random effects. Defaults to `"Par.ON__"`.

- RE_cor_prefix:

  Character. Prefix added to the column names of the random effect
  correlation matrix. Defaults to `"RE COR__"`.

- NA_string:

  Character or `NULL`. String used to replace missing values in the
  resulting table. If `NULL`, missing values are retained as `NA`.
  Defaults to `" "`.

- digits:

  Integer. Number of decimal places used for fixed effects, random
  effect standard deviations, and random effect correlations. Defaults
  to `2`.

- digits_cor_ci:

  Integer. Number of decimal places used for the lower and upper bounds
  of random effect correlation credible intervals. Defaults to `2`.

- out_as_list:

  Logical. Whether to return the summary tables as a list. If `TRUE`, a
  list containing one table per group is returned. If `FALSE`, the
  group-specific tables are combined into a single data frame. Defaults
  to `FALSE`.

## Value

A data frame or a list of data frames containing posterior summaries of
the model parameters. Depending on the selected arguments, the output
can include fixed effects, random effect standard deviations, random
effect correlations, and predictors of random effects. For models with
multiple groups, the group identifier is included in the output.

## Examples

``` r
# \donttest{
# build simple vector-autoregressive mlts model for two time-series variables
var_model <- mlts_model(q = 2)

# fit model with (artificial) dataset ts_data
fit <- mlts_fit(
  model = var_model,
  data = ts_data,
  ts = c("Y1", "Y2"), # time-series variables
  id = "ID", # identifier variable
)
#> Time series variables as indicated by parameter subscripts: 
#>    1 --> Y1
#>    2 --> Y2
#> 
#>  Note that obtaining (standardized) estimates by cluster,
#>     requires settting `monitor_person_pars = TRUE`. However, keeping the default option
#>     (`monitor_person_pars = FALSE`) can improve sampling times.
#> Warning: There were 2 chains where the estimated Bayesian Fraction of Missing Information was low. See
#> https://mc-stan.org/misc/warnings.html#bfmi-low
#> Warning: Examine the pairs() plot to diagnose sampling problems
#> Warning: The largest R-hat is NA, indicating chains have not mixed.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#r-hat
#> Warning: Bulk Effective Samples Size (ESS) is too low, indicating posterior means and medians may be unreliable.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#bulk-ess
#> Warning: Tail Effective Samples Size (ESS) is too low, indicating posterior variances and tail quantiles may be unreliable.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#tail-ess

# prepare the results table
mlts_tab(fit)
#> Error in loadNamespace(x): there is no package called ‘MOTE’
# }
```
