# Double Inverse-Probability weighted Mixed-Effects Model

`dipmix` fits mixed models for repeated measurements when the chance of being
observed varies by person and visit. One weight accounts for observing each
measurement. A second accounts for observing each person.

## Fit a model

```r
library(dipmix)

observed <- simulate_dipmix(n = 120, visits = 4, seed = 16)
fit <- dipme(y ~ time + (1 | id), observed, "id", "time",
           probability = "probability", backend = "TMB")

summary(fit)
predict(fit, data.frame(time = 1:4), interval = "confidence")
```

Supply observation probabilities with `probability` or calculated weights with
`weights`. The earliest measurement gives the default subject weight. Use
`subject_weights` if you have separate recruitment weights.

Choose `backend = "TMB"` for likelihood estimation with RTMB or
`backend = "brms"` for Bayesian estimation with Stan. Use `dipmix_family()`
to choose distributions for continuous outcomes, counts or categories.

## Check and report results

Use `fixef()` for regression coefficients, `ranef()` and `VarCorr()` for
subject effects, and `conditional_effects()` or `conditional_contrast()`
for plots and comparisons. Use `plot_weights()` to inspect measurement weights.

Intervals from a single fit treat the weights as given. When you have several
bootstrap datasets with re-estimated weights, use
`mix(fit, bootstrap_data)` to refit the model and combine its estimates and
uncertainty. 

## Installation

```R
# install.packages("remotes")
remotes::install_github("trinhdhk/dipmix", dependencies = TRUE)
```
(c) Trinh Dong, 2026