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
#> Warning: There were 1 divergent transitions after warmup. See
#> https://mc-stan.org/misc/warnings.html#divergent-transitions-after-warmup
#> to find out why this is a problem and how to eliminate them.
#> Warning: There were 1 chains where the estimated Bayesian Fraction of Missing Information was low. See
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
#>   Maximum Potential Scale Reduction Factor (PSR; Rhat): 1.076 (should be < 1.01)
#>   Minimum Bulk ESS: 24 (should be > 200, 100 per chain) 
#>   Minimum Tail ESS: 47 (should be > 200, 100 per chain) 
#>   Number of divergent transitions: 1 (should be 0) 
#> 
#> Posterior Summary Statistics
#> Fixed Effects:
#>                Mean    SD   2.5%  97.5%  Rhat Bulk_ESS Tail_ESS
#>         mu_1  0.783 0.158  0.488  1.095 1.004      640      358
#>         mu_2  0.304 0.170 -0.034  0.629 1.005      910      337
#>    phi(1)_11  0.352 0.040  0.276  0.428 1.003      153      287
#>    phi(1)_12 -0.111 0.048 -0.205 -0.017 1.009      362      316
#>    phi(1)_21  0.055 0.038 -0.021  0.125 1.014      142      251
#>    phi(1)_22  0.144 0.044  0.066  0.234 1.018      223      138
#>  ln.sigma2_1 -0.200 0.054 -0.309 -0.100 1.003      166      260
#>  ln.sigma2_2 -0.294 0.060 -0.414 -0.187 1.002      228      368
#>    r.zeta_12 -0.149 0.032 -0.218 -0.087 1.000      463      274
#> 
#> Random Effects SDs:
#>                     Mean    SD  2.5% 97.5%  Rhat Bulk_ESS Tail_ESS
#>         sigma_mu_1 1.027 0.130 0.794 1.318 1.006      467      175
#>         sigma_mu_2 1.303 0.136 1.064 1.602 1.004      910      504
#>    sigma_phi(1)_11 0.120 0.046 0.043 0.213 1.060       41      140
#>    sigma_phi(1)_12 0.239 0.048 0.142 0.334 1.003      172      168
#>    sigma_phi(1)_21 0.184 0.048 0.083 0.274 1.045       44       57
#>    sigma_phi(1)_22 0.186 0.049 0.093 0.281 1.019       83       47
#>  sigma_ln.sigma2_1 0.186 0.075 0.059 0.337 1.071       24       65
#>  sigma_ln.sigma2_2 0.288 0.086 0.128 0.462 1.076       33       69
#> 
#> Random Effects Correlations:
#>                            Mean    SD   2.5%  97.5%  Rhat Bulk_ESS Tail_ESS
#>                mu_1.mu_2 -0.118 0.138 -0.376  0.156 1.009      815      345
#>           mu_1.phi(1)_11 -0.052 0.284 -0.572  0.488 0.999      245      378
#>           mu_1.phi(1)_12  0.233 0.180 -0.149  0.563 1.002      333      373
#>           mu_1.phi(1)_21 -0.058 0.210 -0.455  0.357 1.016      235      406
#>           mu_1.phi(1)_22 -0.137 0.202 -0.495  0.316 1.004      198      221
#>         mu_1.ln.sigma2_1  0.055 0.253 -0.461  0.553 1.004      284      270
#>         mu_1.ln.sigma2_2  0.240 0.193 -0.140  0.592 1.001      415      316
#>           mu_2.phi(1)_11 -0.173 0.233 -0.591  0.330 1.008      380      286
#>           mu_2.phi(1)_12  0.076 0.178 -0.269  0.427 0.998      476      504
#>           mu_2.phi(1)_21  0.118 0.190 -0.220  0.488 1.005      358      248
#>           mu_2.phi(1)_22 -0.412 0.172 -0.714 -0.062 1.003      387      380
#>         mu_2.ln.sigma2_1 -0.067 0.250 -0.536  0.416 1.022      154      293
#>         mu_2.ln.sigma2_2 -0.057 0.195 -0.433  0.297 1.001      308      340
#>      phi(1)_11.phi(1)_12  0.094 0.271 -0.472  0.623 1.012      153       97
#>      phi(1)_11.phi(1)_21  0.170 0.263 -0.322  0.636 1.025       89      255
#>      phi(1)_11.phi(1)_22  0.283 0.257 -0.261  0.740 1.002      155      295
#>    phi(1)_11.ln.sigma2_1  0.239 0.299 -0.389  0.747 1.035       76      252
#>    phi(1)_11.ln.sigma2_2 -0.069 0.304 -0.670  0.512 1.010      109      217
#>      phi(1)_12.phi(1)_21 -0.245 0.230 -0.678  0.179 1.014      144      168
#>      phi(1)_12.phi(1)_22  0.139 0.230 -0.344  0.549 1.011      153      214
#>    phi(1)_12.ln.sigma2_1  0.255 0.280 -0.381  0.731 1.011      148      217
#>    phi(1)_12.ln.sigma2_2  0.035 0.238 -0.385  0.480 1.014      230      401
#>      phi(1)_21.phi(1)_22  0.137 0.239 -0.348  0.597 1.031      149      250
#>    phi(1)_21.ln.sigma2_1 -0.085 0.278 -0.605  0.492 1.000      146      243
#>    phi(1)_21.ln.sigma2_2 -0.245 0.244 -0.693  0.238 1.012      239      283
#>    phi(1)_22.ln.sigma2_1  0.283 0.276 -0.273  0.758 1.016      179      232
#>    phi(1)_22.ln.sigma2_2 -0.042 0.254 -0.516  0.425 1.009      213      164
#>  ln.sigma2_1.ln.sigma2_2 -0.111 0.289 -0.617  0.522 1.005      230      350
#> 
#> Samples were drawn using NUTS on Tue Dec  1 12:13:24 2026.
#> For each parameter, Bulk_ESS and Tail_ESS are measures of effective
#> sample size, and Rhat is the potential scale reduction factor
#> on split chains (at convergence, Rhat = 1).
# }
```
