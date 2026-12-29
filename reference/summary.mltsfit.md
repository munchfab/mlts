# Create a summary of a fitted model with class `mltsfit`

Create a summary of a fitted model with class `mltsfit`

## Usage

``` r
# S3 method for class 'mltsfit'
summary(
  object,
  priors = FALSE,
  se = FALSE,
  prob = 0.95,
  bpe = c("mean"),
  diag_incl_pp = FALSE,
  digits = 3,
  flag_signif = FALSE,
  ...
)
```

## Arguments

- object:

  An object of class `mltsfit`.

- priors:

  Add prior information (default = FALSE).

- se:

  Logical. Should the Monte Carlo Standard Error be included in the
  summary? Defaults to `FALSE`.

- prob:

  A value between 0 and 1 to indicate the width of the credible
  interval. Default is .95.

- bpe:

  Bayesian posterior estimate can be either "mean" (the default) or the
  "median" of the posterior distribution.

- diag_incl_pp:

  Logical. Should person-specific parameters be included in the
  calculation of model convergence diagnostics (default = `FALSE`). Note
  this is only relevant if the model was estimated with
  `monitor_person_pars = TRUE`.

- digits:

  Number of digits.

- flag_signif:

  Add significance flags based on `prob` (default = FALSE).

- ...:

  Additional arguments affecting the summary produced.

## Value

A summary of model parameters.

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
  time = "time",
  tinterval = 1 # interval for approximation of continuous-time dynamic model,
)
#> Time series variables as indicated by parameter subscripts: 
#>    1 --> Y1
#>    2 --> Y2
#> 
#>  Note that obtaining (standardized) estimates by cluster,
#>     requires settting `monitor_person_pars = TRUE`. However, keeping the default option
#>     (`monitor_person_pars = FALSE`) can improve sampling times.
#> Warning: There were 6 divergent transitions after warmup. See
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

# inspect model summary
summary(fit)
#> Time series variables as indicated by parameter subscripts: 
#>    1 --> Y1
#>    2 --> Y2
#> Data: 1100 observations in 55 IDs
#> Model convergence criteria: 
#>   Maximum Potential Scale Reduction Factor (PSR; Rhat): 1.379 (should be < 1.01)
#>   Minimum Bulk ESS: 5 (should be > 200, 100 per chain) 
#>   Minimum Tail ESS: 28 (should be > 200, 100 per chain) 
#>   Number of divergent transitions: 6 (should be 0) 
#> 
#> Posterior Summary Statistics
#> Fixed Effects:
#>                Mean    SD   2.5%  97.5%  Rhat Bulk_ESS Tail_ESS
#>         mu_1  0.788 0.146  0.497  1.072 1.003      624      338
#>         mu_2  0.336 0.186 -0.038  0.681 1.000      384      376
#>    phi(1)_11  0.358 0.036  0.283  0.421 1.017       95      203
#>    phi(1)_12 -0.109 0.047 -0.204 -0.021 1.001      235      355
#>    phi(1)_21  0.051 0.038 -0.027  0.119 1.011      161      165
#>    phi(1)_22  0.131 0.044  0.043  0.217 1.000      199      285
#>  ln.sigma2_1 -0.192 0.052 -0.294 -0.094 1.016       54       50
#>  ln.sigma2_2 -0.294 0.065 -0.418 -0.173 1.007      213      261
#>    r.zeta_12 -0.145 0.032 -0.204 -0.079 0.998      397      314
#> 
#> Random Effects SDs:
#>                     Mean    SD  2.5% 97.5%  Rhat Bulk_ESS Tail_ESS
#>         sigma_mu_1 1.015 0.114 0.819 1.281 1.007      356      287
#>         sigma_mu_2 1.297 0.147 1.027 1.610 1.014      590      281
#>    sigma_phi(1)_11 0.095 0.050 0.017 0.208 1.379        5       28
#>    sigma_phi(1)_12 0.229 0.058 0.112 0.339 1.037       50       30
#>    sigma_phi(1)_21 0.180 0.044 0.083 0.268 1.025       69       68
#>    sigma_phi(1)_22 0.180 0.047 0.082 0.276 1.033      103       94
#>  sigma_ln.sigma2_1 0.134 0.078 0.026 0.293 1.084       25      107
#>  sigma_ln.sigma2_2 0.277 0.085 0.126 0.452 1.046       44       99
#> 
#> Random Effects Correlations:
#>                            Mean    SD   2.5%  97.5%  Rhat Bulk_ESS Tail_ESS
#>                mu_1.mu_2 -0.113 0.125 -0.343  0.130 1.003      452      264
#>           mu_1.phi(1)_11 -0.017 0.276 -0.536  0.526 1.024      236      223
#>           mu_1.phi(1)_12  0.233 0.182 -0.110  0.558 1.020      204      351
#>           mu_1.phi(1)_21 -0.043 0.189 -0.414  0.328 1.005      192      314
#>           mu_1.phi(1)_22 -0.132 0.211 -0.538  0.322 1.015      162      284
#>         mu_1.ln.sigma2_1  0.090 0.274 -0.384  0.572 1.034      129      272
#>         mu_1.ln.sigma2_2  0.214 0.219 -0.208  0.627 1.024      121      182
#>           mu_2.phi(1)_11 -0.116 0.278 -0.624  0.445 1.059       32      220
#>           mu_2.phi(1)_12  0.068 0.178 -0.249  0.417 1.007      351      304
#>           mu_2.phi(1)_21  0.103 0.194 -0.272  0.500 1.021      121      132
#>           mu_2.phi(1)_22 -0.414 0.169 -0.730 -0.088 1.003      163      337
#>         mu_2.ln.sigma2_1 -0.092 0.254 -0.569  0.437 1.008      234      254
#>         mu_2.ln.sigma2_2 -0.036 0.206 -0.416  0.332 1.004      281      377
#>      phi(1)_11.phi(1)_12  0.020 0.284 -0.562  0.556 1.020      120      238
#>      phi(1)_11.phi(1)_21  0.237 0.318 -0.379  0.789 1.042       53       69
#>      phi(1)_11.phi(1)_22  0.225 0.290 -0.358  0.711 1.033       61      178
#>    phi(1)_11.ln.sigma2_1  0.100 0.323 -0.467  0.675 1.015       96      232
#>    phi(1)_11.ln.sigma2_2 -0.060 0.283 -0.664  0.405 1.027      147      232
#>      phi(1)_12.phi(1)_21 -0.266 0.238 -0.670  0.237 1.010      139      260
#>      phi(1)_12.phi(1)_22  0.126 0.235 -0.322  0.613 1.002      183      241
#>    phi(1)_12.ln.sigma2_1  0.181 0.323 -0.491  0.735 1.012       72      195
#>    phi(1)_12.ln.sigma2_2  0.006 0.250 -0.475  0.495 1.005      170      261
#>      phi(1)_21.phi(1)_22  0.162 0.250 -0.289  0.638 1.016       89      137
#>    phi(1)_21.ln.sigma2_1 -0.067 0.300 -0.578  0.577 1.010      118      217
#>    phi(1)_21.ln.sigma2_2 -0.225 0.235 -0.642  0.283 1.004      139      248
#>    phi(1)_22.ln.sigma2_1  0.217 0.264 -0.323  0.712 1.001      155      335
#>    phi(1)_22.ln.sigma2_2 -0.077 0.257 -0.509  0.434 1.015      107      271
#>  ln.sigma2_1.ln.sigma2_2 -0.140 0.325 -0.679  0.503 1.010       80      178
#> 
#> Samples were drawn using NUTS on Tue Dec 29 07:55:03 2026.
#> For each parameter, Bulk_ESS and Tail_ESS are measures of effective
#> sample size, and Rhat is the potential scale reduction factor
#> on split chains (at convergence, Rhat = 1).
# }
```
