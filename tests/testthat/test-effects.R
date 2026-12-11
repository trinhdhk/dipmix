test_that("TMB effect summaries have familiar columns and correct intervals", {
  d <- simulate_dipmix(90, 4, association = 0, seed = 45)
  fit <- dipme(y ~ time + (1 + time | id), d, "id", "time",
                weights = rep(1, nrow(d)), backend = "TMB")
  fixed <- fixef(fit)
  expect_equal(colnames(fixed), c("Estimate", "Est.Error", "Q2.5", "Q97.5"))
  expect_equal(rownames(fixed), colnames(fit$design$X))
  expect_equal(unname(fixed[, "Estimate"]), unname(fit$fit$coefficients[1:2]))
  expect_equal(unname(fixed[, "Est.Error"]), sqrt(diag(fit$fit$vcov)[1:2]), ignore_attr = TRUE)
  expect_equal(fixed[, "Q2.5"], fixed[, "Estimate"] - qnorm(.975)*fixed[, "Est.Error"])
  expect_equal(fixef(fit, summary = FALSE), fixed[, "Estimate"])
  expect_equal(fixef(fit, pars = "time"), fixed["time", , drop = FALSE])
  expect_equal(colnames(fixef(fit, probs = c(.1, .9))), c("Estimate", "Est.Error", "Q10", "Q90"))
  expect_equal(vcov(fit), fit$fit$vcov[1:2,1:2], ignore_attr = TRUE)
  expect_equal(rownames(vcov(fit)), rownames(fixed))
  expect_equal(rownames(vcov(fit, full = TRUE)), dipmix:::tmb_parameter_names(fit))
  expect_equal(nobs(fit), nrow(d))

  random <- ranef(fit)$id
  expect_equal(dim(random), c(length(fit$weights$labels), 4L, 2L))
  expect_equal(dimnames(random), list(fit$weights$labels, colnames(fixed), colnames(fit$design$Z)))
  expect_equal(unname(random[, "Estimate", ]), unname(t(fit$fit$modes)))
  expect_equal(unname(random[, "Est.Error", ]), unname(t(fit$fit$mode_se)))
  expect_equal(ranef(fit, summary = FALSE)$id, random[, "Estimate", ])
  expect_equal(ranef(fit, pars = "time")$id, random[, , "time", drop = FALSE])
  expect_equal(ranef(fit, groups = "unknown"), list())
  # Saved fits from previous versions recover errors without estimating again.
  older <- fit; older$fit$mode_se <- NULL
  expect_equal(ranef(older), ranef(fit))

  s <- summary(fit)
  expect_equal(s$model$fixed, fixed)
  expect_equal(s$model$coefficients$cond[, "z value"], fixed[, "Estimate"]/fixed[, "Est.Error"])
  expect_equal(s$model$coefficients$cond[, "Pr(>|z|)"],
               2*pnorm(-abs(s$model$coefficients$cond[, "z value"])))
  expect_equal(rownames(s$model$random$id), c("sd(Intercept)", "sd(time)", "cor(Intercept,time)"))
  expect_equal(s$model$dispersion["sigma", "Estimate"], fit$fit$sigma)
  output <- as.character(glue::glue_collapse(
    sprintf("%s", as.character(capture.output(print(fit)))),
    sep = "\n"
  ))
  expect_match(output, "Group-Level Effects")
  expect_match(output, "Regression Coefficients")
  expect_match(output, "Family Specific Parameters")
  expect_false(grepl("Rhat|Bulk_ESS|Tail_ESS|\\$model|\\$gradient", output))
  expect_equal(summary(fit, probs = c(.1,.9))$model$fixed, fixef(fit, probs = c(.1,.9)))
  expect_equal(summary(fit, prob = .8)$model$fixed, fixef(fit, probs = c(.1,.9)))
  expect_error(summary(fit, prob = 1), "between")
  expect_error(summary(fit, prob = .8, probs = c(.1,.9)), "not both")
  for (fun in list(fixef, ranef)) {
    expect_error(fun(fit, summary = NA), "TRUE or FALSE")
    expect_error(fun(fit, robust = TRUE), "robust = FALSE")
    expect_error(fun(fit, probs = c(.9,.1)), "increasing")
    expect_error(fun(fit, pars = "missing"), "distinct")
    expect_error(fun(fit, unused = 1), "further")
  }
  expect_error(vcov(fit, full = NA), "TRUE or FALSE")
  expect_error(vcov(fit, unused = 1), "further")
})

test_that("unit-weight subject modes and their errors agree with glmmTMB", {
  if (!suppressWarnings(requireNamespace("glmmTMB", quietly = TRUE)))
    skip("glmmTMB is not installed")
  d <- simulate_dipmix(90, 4, association = 0, seed = 45)
  fit <- dipme(y ~ time + (1 + time | id), d, "id", "time",
                weights = rep(1, nrow(d)), backend = "TMB")
  reference <- glmmTMB::glmmTMB(y ~ time + (1 + time | id), d)
  effects <- glmmTMB::ranef(reference)$cond$id
  labels <- fit$weights$labels
  expect_equal(unname(ranef(fit, summary = FALSE)$id), unname(as.matrix(effects[labels, ])),
               tolerance = 2e-3, ignore_attr = TRUE)
  variance <- attr(effects, "condVar")
  se <- t(vapply(seq_along(labels), function(i) {
    sqrt(diag(variance[, , match(labels[i], rownames(effects))]))
  }, numeric(2)))
  expect_equal(unname(ranef(fit)$id[, "Est.Error", ]), unname(se), tolerance = 2e-3)
  expect_equal(unname(fixef(fit, summary = FALSE)), unname(glmmTMB::fixef(reference)$cond), tolerance = 2e-4)
})

test_that("combined effects retain main estimates and use corrected errors", {
  d <- simulate_dipmix(50, 4, seed = 271)
  a <- dipme(y ~ time + (1 + time | id), d, "id", "time",
              weights = rep(1, nrow(d)), backend = "TMB")
  d$y <- 1.2*d$y
  b <- dipme(y ~ time + (1 + time | id), d, "id", "time",
              weights = rep(1, nrow(d)), backend = "TMB")
  pooled <- combine(a, b, reference = a, variables = "time")
  fixed <- fixef(pooled)
  delta <- fixef(b, summary = FALSE) - fixef(a, summary = FALSE)
  expected <- (vcov(a) + vcov(b))/2 + 1.5*tcrossprod(delta)
  expect_equal(fixed[, "Estimate"], fixef(a, summary = FALSE))
  expect_equal(fixed[, "Est.Error"], sqrt(diag(expected)))
  expect_equal(attr(fixed, "rubin")$total, expected)
  expect_equal(as.numeric(fixef(pooled, summary = FALSE)), as.numeric(fixef(a, summary = FALSE)))
  expect_equal(nobs(pooled), nobs(a))
  expect_equal(summary(pooled)$model$fixed, fixed)
  expect_output(print(pooled, digits = 2), "Regression Coefficients")
  expect_equal(summary(pooled)$model$random$id[, "Estimate"],
               summary(a)$model$random$id[, "Estimate"])
  expect_equal(dim(fixef(pooled, pars = "time")), c(1L,4L))

  random <- ranef(pooled)$id
  r0 <- ranef(a)$id; r1 <- ranef(b)$id
  expected <- (r0[, "Est.Error", ]^2 + r1[, "Est.Error", ]^2)/2 +
    1.5*(r1[, "Estimate", ] - r0[, "Estimate", ])^2
  expect_equal(random[, "Estimate", ], r0[, "Estimate", ])
  expect_equal(random[, "Est.Error", ], sqrt(expected))
  expect_equal(as.numeric(attr(ranef(pooled), "rubin")$id$total), as.numeric(expected))
  expect_equal(ranef(pooled, summary = FALSE)$id, r0[, "Estimate", ])
  expect_equal(ranef(pooled, groups = "absent"), structure(list(), rubin = list()))
  expect_equal(colnames(fixef(pooled, probs = c(.1,.9))), c("Estimate","Est.Error","Q10","Q90"))
  expect_equal(ranef(combine(a,b))$id[, "Estimate", ], (r0[, "Estimate", ]+r1[, "Estimate", ])/2)
  # Reordering stored subject coefficients must not change the pooling result.
  shuffled <- pooled
  shuffled$fits[[2]]$weights$labels <- rev(b$weights$labels)
  shuffled$fits[[2]]$fit$modes <- b$fit$modes[, rev(seq_along(b$weights$labels))]
  shuffled$fits[[2]]$fit$mode_se <- b$fit$mode_se[, rev(seq_along(b$weights$labels))]
  expect_equal(ranef(shuffled), ranef(pooled))
  bad <- pooled; bad$fits[[2]]$weights$labels[1] <- "absent"
  expect_error(ranef(bad), "same subject")
  expect_error(fixef(pooled, robust = TRUE), "robust = FALSE")
  expect_error(ranef(pooled, probs = c(.1,.8)), "symmetric")
})

test_that("Bayesian effect methods delegate and combine posterior moments", {
  skip_if_not_installed("brms")
  testthat::local_mocked_s3_method("fixef", "dipmix_effect_test", function(object,
      summary = TRUE, robust = FALSE, probs = c(.025,.975), pars = NULL, ...) {
    values <- object$fixed
    if (!is.null(pars)) values <- values[, pars, drop = FALSE]
    if (summary) brms::posterior_summary(values, probs = probs, robust = robust) else values
  })
  testthat::local_mocked_s3_method("ranef", "dipmix_effect_test", function(object,
      summary = TRUE, robust = FALSE, probs = c(.025,.975), pars = NULL, groups = NULL, ...) {
    if (!is.null(groups) && !"id" %in% groups) return(list())
    values <- object$random
    if (!is.null(pars)) values <- values[, , pars, drop = FALSE]
    list(id = if (summary) brms::posterior_summary(values, probs = probs, robust = robust) else values)
  })
  testthat::local_mocked_s3_method("vcov", "dipmix_effect_test", function(object, ...) cov(object$fixed))
  make_fit <- function(scale) {
    fixed <- cbind(Intercept = c(1,2,3,4)*scale, time = c(-.2,-.3,-.1,-.4)*scale)
    random <- array(seq_len(24)*scale/20, c(4,3,2),
                    dimnames = list(NULL, c("a","b","c"), c("Intercept","time")))
    structure(list(backend = "brms", fit = structure(list(fixed = fixed, random = random),
      class = "dipmix_effect_test")), class = "dipmix")
  }
  a <- make_fit(1); b <- make_fit(1.2)
  pooled <- structure(list(backend = "brms", fits = list(a,b), reference = a),
                      class = c("dipmix_combined","dipmix"))
  expect_equal(fixef(a), brms::fixef(a$fit))
  expect_equal(fixef(a, summary = FALSE), brms::fixef(a$fit, summary = FALSE))
  expect_equal(fixef(a, robust = TRUE), brms::fixef(a$fit, robust = TRUE))
  expect_equal(ranef(a), brms::ranef(a$fit))
  expect_equal(ranef(a, summary = FALSE), brms::ranef(a$fit, summary = FALSE))
  expect_equal(vcov(a), cov(a$fit$fixed))
  expect_error(vcov(a, full = TRUE), "only for TMB")
  delta <- colMeans(b$fit$fixed) - colMeans(a$fit$fixed)
  expected <- (cov(a$fit$fixed) + cov(b$fit$fixed))/2 + 1.5*tcrossprod(delta)
  fixed <- fixef(pooled)
  expect_equal(fixed[, "Estimate"], colMeans(a$fit$fixed))
  expect_equal(fixed[, "Est.Error"], sqrt(diag(expected)))
  raw <- fixef(pooled, summary = FALSE)
  expect_equal(dim(raw), c(8L,2L))
  expect_equal(attr(raw, "rubin")$total, expected)
  expect_equal(dim(fixef(pooled, pars = "time")), c(1L,4L))
  random <- ranef(pooled)$id
  r0 <- ranef(a)$id; r1 <- ranef(b)$id
  expected <- (r0[,"Est.Error",]^2 + r1[,"Est.Error",]^2)/2 +
    1.5*(r1[,"Estimate",] - r0[,"Estimate",])^2
  expect_equal(random[,"Estimate",], r0[,"Estimate",])
  expect_equal(random[,"Est.Error",], sqrt(expected))
  raw <- ranef(pooled, summary = FALSE)
  expect_equal(dim(raw$id), c(8L,3L,2L))
  expect_equal(as.numeric(attr(raw, "rubin")$id$total), as.numeric(expected))
  pooled$reference <- NULL
  expect_equal(fixef(pooled)[,"Estimate"], (colMeans(a$fit$fixed)+colMeans(b$fit$fixed))/2)
  expect_equal(ranef(pooled)$id[,"Estimate",], (r0[,"Estimate",]+r1[,"Estimate",])/2)
})

test_that("summary tables knit in HTML, LaTeX and Markdown", {
  skip_if_not_installed("knitr")
  estimates <- data.frame(Estimate = 1.235678, row.names = "marker_1 & <x>")
  fit_summary <- structure(list(backend = "TMB", formula = y ~ x,
    model = list(fixed = estimates, convergence = 0L, positive_definite = TRUE)),
    class = "summary.dipmix")
  combined_summary <- structure(list(coefficients = estimates, variance = estimates,
    m = 3L, centring = "main fit"), class = "summary.dipmix_combined")
  reports <- list(fit_summary, combined_summary)
  first <- "Estimation diagnostics"
  second <- "Regression coefficients"
  random_effects <- array(1.235678, c(1L, 1L, 2L),
    dimnames = list("marker_1 & <x>", "Estimate", c("Intercept", "Slope")))
  reports <- c(reports, list(knit_table(list(subject = random_effects))))
  env <- list2env(list(reports = reports))
  old <- knitr::opts_knit$get("rmarkdown.pandoc.to")
  on.exit(knitr::opts_knit$set(rmarkdown.pandoc.to = old), add = TRUE)
  for (format in c("html", "latex", "markdown")) {
    knitr::opts_knit$set(rmarkdown.pandoc.to = format)
    for (i in seq_along(reports)) {
      output <- knitr::knit(text = c('```{r, echo=FALSE}', sprintf("reports[[%d]]", i),
        '```'), envir = env, quiet = TRUE)
      expect_match(output, switch(format, html = "<table>", latex = "\\begin{tabular}",
        markdown = "| Estimate|"), fixed = TRUE)
      expect_match(output, switch(format, html = "marker_1 &amp; &lt;x&gt;",
        latex = "marker\\_1 \\&", markdown = "marker&#95;1 &#38; &#60;x&#62;"), fixed = TRUE)
      expect_false(grepl("^    ##", output))
      if (i == 1L) {
        expect_match(output, first, fixed = TRUE)
        expect_match(output, second, fixed = TRUE)
        expect_lt(regexpr(first, output, fixed = TRUE)[1L],
          regexpr(second, output, fixed = TRUE)[1L])
      }
    }
  }
  expect_identical(estimates$Estimate, 1.235678)
})

test_that("numerical extractors acquire a table display only during knitting", {
  skip_if_not_installed("knitr")
  values <- c(intercept = 1, time = 2)
  expect_identical(knit_extraction(values, "Fixed effects"), values)
  env <- list2env(list(values = values, extract = knit_extraction))
  target <- knitr::opts_knit$get("rmarkdown.pandoc.to")
  on.exit(knitr::opts_knit$set(rmarkdown.pandoc.to = target), add = TRUE)
  knitr::opts_knit$set(rmarkdown.pandoc.to = "html")
  output <- knitr::knit(text = c('```{r, echo=FALSE}',
    'extract(values, "Fixed effects")', '```'), envir = env, quiet = TRUE)
  expect_match(output, "Fixed effects", fixed = TRUE)
  expect_match(output, "<table>", fixed = TRUE)
  expect_match(output, "intercept", fixed = TRUE)
  expect_identical(knit_extraction(values, "Fixed effects"), values)
})
