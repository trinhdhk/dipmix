# dipmix

Double inverse probability weighting for longitudinal mixed models observed
between recruitment and death. Measurements receive weights $w_{ij}$; Gaussian
subject effects receive weights $w'_i$, usually the weight at the first visit.
Both TMB and brms divide both weight vectors by the mean weight across subjects.
Bayesian parameter log priors are divided by
the same mean, except for the LKJ correlation prior. Stan's automatic parameter
Jacobians are unchanged.

```r
# From this directory, with TMB and RcppEigen installed:
# R CMD INSTALL .
library(dipmix)
d <- simulate_dipmix(n = 80, visits = 4, seed = 12)
fit <- dipme(y ~ time + (1 + time | id), d, id = "id", time = "time",
              probability = "probability", backend = "TMB")
summary(fit)
fixef(fit)  # Estimates, standard errors and interval limits.
ranef(fit)  # Subject intercept and slope estimates with uncertainty.
VarCorr(fit)  # Uses the glmmTMB arrangement and print method.
grid <- data.frame(time = seq(1, 4, length.out = 40))
predict(fit, grid, interval = "confidence")
conditional_plot(fit, grid)
# With brms and rstan installed, no Stan compiler is needed for TMB effects:
effects <- conditional_effects(fit, effects = "time", nsim = 2000, seed = 12)
plot(effects)
```

For Bayesian estimation install brms, posterior and a working Stan interface
(CmdStan through cmdstanr, or rstan). The default uses cmdstanr:

```r
spec <- dipme(y ~ time + (1 + time | id), d, "id", "time",
               probability = "probability", prepare = TRUE)
cat(spec$specification$code)
fit_bayes <- dipme(y ~ time + (1 + time | id), d, "id", "time",
                    probability = "probability", chains = 4, cores = 4,
                    iter = 2000, seed = 12)
posterior_summary(fit_bayes)
posterior_epred(fit_bayes, grid)
posterior_predict(fit_bayes, grid)
posterior_draws(fit_bayes)
posterior_linpred(fit_bayes, grid)
```

Both fitting methods accept a response family through `family`. TMB supports
Gaussian, Student-t, Poisson, negative binomial, Bernoulli, binomial, Gamma,
beta, lognormal, Weibull and exponential responses, plus zero-inflated Poisson
and negative binomial and hurdle Poisson, negative binomial, Gamma and lognormal
models. Use `dipmix_family("Gamma")`, `dipmix_family("negbinomial")`, an ordinary
R family or a brms family object. Trial counts can be supplied separately.

brms uses its response families and links, including ordinal and categorical
responses, and accepts univariate `brms::bf()` formulas with response additions
and auxiliary predictors. TMB currently requires one correlated Gaussian subject
effect term. brms checks and weights every Gaussian subject-effect vector grouped
by the same subject identifier. Missing model values are refused. Separate
processing methods may share the same subject and time; every measurement row
is retained. Tied earliest times use the first input row for the subject weight. See the [family vignette](vignettes/families.Rmd).

For non-linear links, predictions with zero subject effects do not average over
subject heterogeneity. TMB confidence limits set subject effects to zero and include
parameter uncertainty in the response mean; posterior methods require brms. Intervals condition on the supplied
weights. The combining method propagates variation across supplied parametric
bootstrap weights, retaining a main fit as the point estimate when requested. Neither weighting nor normalisation guarantees
unbiased estimates under an inadequate selection model.

The [theory](vignettes/theory.Rmd), [usage](vignettes/usage.Rmd) and
[worked example](vignettes/end-to-end.Rmd) describe assumptions and calculations.
The [source review](inst/notes/source-review.md) compares both helper versions
and explains the changes that glmmTMB would require.
The [TMB conditional-effects vignette](vignettes/tmb-conditional-effects.Rmd)
explains `tmb_draws()`, `draw_hessian()`, `as_brmsfit()` and brms plotting from the
inverse-Hessian normal approximation, including bootstrap-corrected effects.

To repeat the tests and measure R code coverage:

```sh
Rscript -e 'library(dipmix); testthat::test_dir("tests/testthat")'
Rscript tools/coverage.R
DIPMIX_TEST_STAN=true Rscript -e 'library(dipmix); testthat::test_dir("tests/testthat")'
R CMD build .
R CMD check dipmix_0.1.0.tar.gz
```

Stan tests are omitted by default so ordinary package checks do not require a
Stan compiler. The Gaussian and Poisson comparison uses four chains and checks
agreement between TMB and brms estimates within an absolute tolerance of 0.05.
Other short sampled examples check fitting and prediction; use adequate chains
and examine diagnostics for analysis.

Combine parametric bootstrap fits of the same model with the Rubin adaptation:

```r
pooled <- combine(list(fit1, fit2, fit3), reference = main_fit)
summary(pooled)
pooled$variance  # Within, Between, Finite.repeat and Total variances.
fixef(pooled)  # Main estimates and Rubin-corrected errors.
ranef(pooled)  # Subject estimates and corrected marginal errors.
vcov(pooled)
predict(pooled, prediction_grid, interval = "confidence")
plot(pooled, prediction_grid)
```

The methods pool each fit's estimates and uncertainty, including predictions on
appropriate scales. For brms, `posterior_draws(pooled)` retains an equal-weight
mixture of valid draws; `posterior_summary(pooled)` reports Rubin-corrected
standard errors and t intervals. Mixture quantiles and Rubin intervals differ.
The requested variance is the mean within-fit covariance plus `(1 + 1/m)`
times the between-bootstrap second moment about the main fit.
The main fit supplies the point estimate and predicted curve. See the
[combining fits vignette](vignettes/combining-fits.Rmd) for the variance components,
finite-repeat correction and a complete parametric bootstrap example.

If the bootstrap datasets have not been fitted, refit and combine in one call:

```r
pooled <- mix(main_fit, bootstrap_data, weights = "weight")
```

Supply a list of datasets with the same weight-column name. Omit `weights` to
inherit the main fit's column setup, or use `replicate = "repeat"` for stacked
data. The main model and its priors are retained; fitting settings may be
overridden. The returned object has the same summary, prediction and plot methods.

When there is no fitted main model, save a template with empty data:

```r
template <- dipme(y ~ time + (1 | id), data.frame(), "id", "time",
  weights = "weight", backend = "TMB")
pooled <- mix(template, bootstrap_data)

# A formula call follows the same calculation.
pooled <- mix(y ~ time + (1 | id), bootstrap_data,
  id = "id", time = "time", weights = "weight", backend = "TMB")
```

Both forms use the mean bootstrap parameter estimates as the point estimate.
Between-repeat variance is centred on that mean, and the reference is `NULL`.
The [templates vignette](vignettes/model-templates.Rmd) gives a complete example.

Compare two covariate profiles using paired draws:

```r
contrast <- conditional_contrast(fit,
  groupA = list(treatment = "active"),
  groupB = list(treatment = "control"),
  conditions = data.frame(time = seq(0, 4, length.out = 30)), seed = 12)
summary(contrast)
plot(contrast, condition_variable = "time")
```

The contrast is group A minus group B, calculated before summarising so that
the covariance of both predictions is retained. Both backends and combined
bootstrap fits are supported. See the
[conditional contrasts vignette](vignettes/conditional-contrasts.Rmd) for
response scales, subject effects and bootstrap uncertainty.

TMB fits can store normal draws and use the same prediction methods:

```r
fit <- dipme(y ~ time + (1 | id), d, "id", "time",
  probability = "probability", backend = "TMB",
  draw_hessian = TRUE, nsim = 4000, simulation_seed = 42)
posterior_epred(fit, newdata = grid)
posterior_predict(fit, newdata = grid)
predict(fit, grid, simulate = TRUE)  # Returns predictive draws.
draw_hessian(fit, nsim = 4000, seed = 43)  # Replaces stored parameter draws.
```

These are inverse-Hessian likelihood draws, rather than MCMC samples. `draw_H()`
is a short alias for `draw_hessian()`.
See the [stored draws vignette](vignettes/stored-tmb-draws.Rmd) for subject
predictions, draw formats, saved fits and bootstrap correction.

Use `plot_weights(fit)` to display observation weights over time for every
subject. For bootstrap fits, `plot_weights(pooled)` also displays corrected
intervals. Supply `observation = "method"` when several measurements at the
same subject and time need a processing-method label for matching across repeats.
See the [observation weights vignette](vignettes/observation-weights.Rmd).
