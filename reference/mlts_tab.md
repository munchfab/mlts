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
#> Warning: There were 74 divergent transitions after warmup. See
#> https://mc-stan.org/misc/warnings.html#divergent-transitions-after-warmup
#> to find out why this is a problem and how to eliminate them.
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
#> [[1]]
#>        params FE__mean FE__2.5% FE__97.5% RE__mean RE__2.5% RE__97.5%
#> 1 ln.sigma2_1    -0.20    -0.28     -0.10     0.15     0.02      0.28
#> 2 ln.sigma2_2    -0.30    -0.41     -0.19     0.28     0.13      0.41
#> 3        mu_1     0.81     0.48      1.06     1.02     0.85      1.24
#> 4        mu_2     0.30    -0.02      0.67     1.32     1.07      1.57
#> 5   phi(1)_11     0.36     0.29      0.42     0.09     0.01      0.19
#> 6   phi(1)_12    -0.09    -0.20     -0.01     0.24     0.12      0.33
#> 7   phi(1)_21     0.05    -0.03      0.12     0.18      0.1      0.29
#> 8   phi(1)_22     0.13     0.06      0.22      0.2      0.1      0.28
#> 9   r.zeta_12    -0.13    -0.20     -0.08                            
#>   RE COR__mu_1 RE COR__mu_2 RE COR__phi(1)_11 RE COR__phi(1)_12
#> 1          .08          .00               .12               .24
#> 2          .32          .00               .03               .00
#> 3            -  [-.39, .17]       [-.59, .51]       [-.08, .55]
#> 4         -.08            -       [-.64, .43]       [-.27, .41]
#> 5          .04         -.05                 -       [-.62, .58]
#> 6          .24          .03               .04                 -
#> 7         -.10          .10               .17              -.25
#> 8         -.14         -.42               .12               .15
#> 9                                                              
#>   RE COR__phi(1)_21 RE COR__phi(1)_22 RE COR__ln.sigma2_1 RE COR__ln.sigma2_2
#> 1               .08               .33                   -         [-.64, .48]
#> 2              -.29              -.14                -.11                   -
#> 3       [-.44, .31]       [-.46, .26]         [-.48, .59]         [-.11, .61]
#> 4       [-.24, .47]      [-.70, -.11]         [-.50, .43]         [-.37, .32]
#> 5       [-.39, .64]       [-.49, .73]         [-.45, .74]         [-.66, .52]
#> 6       [-.68, .17]       [-.35, .53]         [-.44, .73]         [-.44, .46]
#> 7                 -       [-.23, .70]         [-.56, .58]         [-.69, .23]
#> 8               .29                 -         [-.37, .76]         [-.59, .34]
#> 9                                                                            
#> 
# }
```
