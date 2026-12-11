test_that("TMB estimates agree with brms within an absolute tolerance of 0.05", {
  # Sampling requires an installed Stan compiler. Use the same switch as the
  # other sampled tests, so ordinary checks can run with TMB alone.
  skip_if(Sys.getenv("DIPMIX_TEST_STAN") != "true")
  skip_if_not_installed("brms")
  skip_if_not_installed("cmdstanr")
  skip_if_not_installed("posterior")

  tolerance <- .025
  for (family in c("gaussian", "poisson")) {
    # Use a fixed simulation and enough subjects to make weak-prior posterior
    # means close to likelihood estimates. brms is the numerical reference,
    # rather than the known population parameter: finite-sample estimates need
    # not be within 0.05 of the population value in every simulated dataset.
    set.seed(if (family == "gaussian") 731 else 732)
    n <- 300L
    time <- seq(-1, 1, length.out = 6)
    d <- data.frame(id = rep(seq_len(n), each = length(time)), time = rep(time, n))
    sd <- if (family == "gaussian") c(.65, .3) else c(.45, .3)
    covariance <- outer(sd, sd) * matrix(c(1, .35, .35, 1), 2)
    b <- matrix(rnorm(2*n), n, 2) %*% chol(covariance)
    eta <- 1.3 - .2*d$time + b[d$id, 1] + b[d$id, 2]*d$time
    d$y <- if (family == "gaussian") eta + rnorm(nrow(d), sd = .45) else rpois(nrow(d), exp(eta))
    # Vary weights across both subjects and visits. Their first-visit mean is
    # above one, so omitting the common normalisation must not pass this test.
    d$weight <- 1.1 + .4*(d$id %% 2) + .07*d$time
    formula <- y ~ time + (1 + time | id)
    tmb <- dipme(formula, d, "id", "time", weights = "weight",
                   backend = "TMB", family = dipmix_family(family))
    prior <- brms::prior(normal(0, 10), class = "b") +
      brms::prior(normal(0, 10), class = "Intercept") +
      brms::prior(student_t(3, 0, 5), class = "sd") +
      brms::prior(lkj(1), class = "cor")
    if (family == "gaussian") prior <- prior + brms::prior(student_t(3, 0, 5), class = "sigma")
    # The Gaussian covariance parameters need more retained draws to meet
    # the same effective sample size criterion as the Poisson reference.
    stan <- dipme(formula, d, "id", "time", weights = "weight",
                    backend = "brms", family = dipmix_family(family), prior = prior,
                    chains = 4, cores = 4, iter = if (family == "gaussian") 5000 else 2000,
                    warmup = 1000,
                    seed = if (family == "gaussian") 1731 else 1732, refresh = 0,
                    control = list(adapt_delta = .95))
    expect_equal(tmb$weights, stan$weights)
    expect_equal(fixef(stan), brms::fixef(stan$fit))
    expect_equal(ranef(stan), brms::ranef(stan$fit))
    expect_equal(brms::fixef(tmb), fixef(tmb))
    expect_equal(brms::ranef(tmb), ranef(tmb))
    expect_equal(stats::vcov(stan), stats::vcov(stan$fit))
    expect_equal(summary(stan)$model, summary(stan$fit))
    expect_equal(summary(stan, prob = .8)$model, summary(stan$fit, prob = .8))
    expect_equal(summary(stan, probs = c(.1,.9))$model, summary(stan$fit, prob = .8))
    expect_error(summary(stan, probs = c(.1,.8)), "symmetric")
    expect_output(print(stan, digits = 2), "Population-Level Effects|Regression Coefficients")
    expect_equal(tmb$fit$opt$convergence, 0L, info = family)
    expect_true(tmb$fit$pdHess, info = family)

    # Check that the reference has mixed adequately and that its Monte Carlo
    # uncertainty is much smaller than the specified agreement tolerance.
    variables <- c("b_Intercept", "b_time", "sd_id__Intercept", "sd_id__time",
                   "cor_id__Intercept__time", if (family == "gaussian") "sigma")
    draws <- posterior::subset_draws(posterior::as_draws_array(stan$fit), variable = variables)
    diagnostics <- posterior::summarise_draws(draws, "rhat", "ess_bulk", "mcse_mean")
    expect_true(all(is.finite(diagnostics$rhat) & diagnostics$rhat < 1.01), info = family)
    expect_true(all(diagnostics$ess_bulk > 400), info = paste(family,
      paste(diagnostics$variable, round(diagnostics$ess_bulk), sep = "=", collapse = ", ")))
    expect_true(all(diagnostics$mcse_mean < tolerance/10), info = family)
    expect_equal(sum(brms::nuts_params(stan$fit)$Value[
      brms::nuts_params(stan$fit)$Parameter == "divergent__"]), 0, info = family)

    # Compare fixed effects, both subject standard deviations, their correlation
    # and the full covariance on the model scale. Testing only the fixed effects
    # would miss the variance bias caused by incorrect subject weighting.
    fixed <- brms::fixef(stan$fit)[, "Estimate"]
    variance <- brms::VarCorr(stan$fit)
    reference_covariance <- variance$id$cov[, "Estimate", ]
    reference_correlation <- variance$id$cor[, "Estimate", ]
    actual <- c(Intercept = tmb$fit$coefficients[1], time = tmb$fit$coefficients[2],
                sd_Intercept = sqrt(tmb$fit$Sigma[1,1]), sd_time = sqrt(tmb$fit$Sigma[2,2]),
                correlation = stats::cov2cor(tmb$fit$Sigma)[1,2],
                variance_Intercept = tmb$fit$Sigma[1,1], variance_time = tmb$fit$Sigma[2,2],
                covariance = tmb$fit$Sigma[1,2])
    reference <- c(Intercept = fixed["Intercept"], time = fixed["time"],
                   sd_Intercept = variance$id$sd["Intercept", "Estimate"],
                   sd_time = variance$id$sd["time", "Estimate"],
                   correlation = reference_correlation["Intercept", "time"],
                   variance_Intercept = reference_covariance["Intercept", "Intercept"],
                   variance_time = reference_covariance["time", "time"],
                   covariance = reference_covariance["Intercept", "time"])
    # Remove the nested names added by c() to named scalar coefficients, then
    # align every comparison by its statistical quantity.
    names(actual) <- names(reference) <- c("Intercept", "time", "sd_Intercept", "sd_time",
                                          "correlation", "variance_Intercept", "variance_time", "covariance")
    if (family == "gaussian") {
      actual <- c(actual, sigma = tmb$fit$sigma)
      reference <- c(reference, sigma = variance$residual__$sd[1, "Estimate"])
    }
    for (quantity in names(reference)) {
      difference <- abs(actual[quantity] - reference[quantity])
      # expect_equal's tolerance can be relative. Explicit absolute differences
      # enforce 0.05 in the units of each estimate, independently of its size.
      expect_true(is.finite(difference) && difference <= tolerance,
        info = sprintf("%s %s: TMB %.6f; brms %.6f; absolute difference %.6f",
                       family, quantity, actual[quantity], reference[quantity], difference))
    }
    grid <- data.frame(time = c(-1, 0, 1))
    difference <- abs(predict(tmb, grid) - predict(stan, grid))
    expect_true(all(is.finite(difference) & difference <= tolerance),
                info = sprintf("%s predicted response means", as.character(family)))
  }
})
