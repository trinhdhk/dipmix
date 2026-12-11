test_that("TMB agrees with the analytic Gaussian weighted integral", {
  d <- simulate_dipmix(25, 4, seed = 72)
  d$w <- 1 + seq_len(nrow(d)) / nrow(d)
  spec <- dipme(y ~ time + (1+time|id), d, "id", "time", "w", backend = "TMB", prepare = TRUE)
  s <- spec$specification
  # Check the supplied powers independently of the prepared weight fields.
  # Otherwise this integral comparison could miss an unintended rescaling.
  first <- match(seq_along(spec$weights$labels),spec$weights$subject)
  mean_subject_weight <- mean(d$w[spec$weights$order][first])
  expect_equal(s$data$obs_weight,d$w[spec$weights$order]/mean_subject_weight)
  expect_equal(s$data$subject_weight,d$w[spec$weights$order][first]/mean_subject_weight)
  expect_equal(spec$weights$normalisation,mean_subject_weight)
  expect_equal(sum(s$data$subject_weight),length(spec$weights$labels))
  expect_gt(spec$weights$mean_subject_weight,1)
  s$parameters$beta <- c(1.8, -.25)
  s$parameters$log_sd <- log(c(.8, .3))
  s$parameters$corr <- .4
  s$parameters$log_sigma <- log(.6)
  obj <- dipmix:::make_tmb_object(s)
  actual <- obj$fn(obj$par)
  # Independently integrate a quadratic Gaussian density by completing the
  # square, retaining all normalising terms at observation and subject levels.
  rho <- .4 / sqrt(1 + .4^2)
  Sigma <- diag(c(.8,.3)) %*% matrix(c(1,rho,rho,1),2) %*% diag(c(.8,.3))
  inv <- solve(Sigma)
  ld <- function(x) as.numeric(determinant(x, logarithm = TRUE)$modulus)
  expected <- 0
  for (i in seq_along(spec$weights$labels)) {
    rows <- s$data$subject == i-1
    Z <- s$data$Z[rows, , drop = FALSE]
    r <- s$data$y[rows] - s$data$X[rows,,drop=FALSE] %*% s$parameters$beta
    v <- s$data$obs_weight[rows]
    a <- s$data$subject_weight[i]
    H <- crossprod(Z, Z * (v/.6^2)) + a*inv
    h <- crossprod(Z, r * (v/.6^2))
    log_joint <- -.5*sum(v)*log(2*pi*.6^2) - .5*a*(2*log(2*pi)+ld(Sigma)) -
      .5*sum(v*r^2/.6^2)
    expected <- expected - (log_joint + log(2*pi) - .5*ld(H) + .5*sum(h*solve(H,h)))
  }
  expect_equal(as.numeric(actual), as.numeric(expected), tolerance = 1e-7)
})

test_that("TMB normalises supplied recruitment weights and retains their raw mean", {
  d <- simulate_dipmix(60,4,seed=23)
  d$w <- 2+.1*d$time
  d$recruitment <- 3+.01*d$id
  f <- dipme(y~time+(1|id),d,"id","time","w","recruitment",backend="TMB")
  normalisation <- mean(d$recruitment[match(f$weights$labels,as.character(d$id))])
  expect_equal(f$specification$data$obs_weight,d$w[f$weights$order]/normalisation)
  expect_equal(f$specification$data$subject_weight,
                d$recruitment[match(f$weights$labels,as.character(d$id))]/normalisation)
  expect_equal(summary(f)$mean_subject_weight,mean(f$weights$subject_raw))
  expect_equal(summary(f)$normalisation,normalisation)
})

test_that("normalisation removes the divergent raw variance-boundary term", {
  # This is a property of the specified powered integral, not an omitted
  # Jacobian. As a common random-intercept standard deviation s tends to zero,
  # the integral contains s^(n - sum(w'_i)). With weights above one the
  # negative log likelihood therefore tends to minus infinity.
  d <- data.frame(id=rep(1:3,each=2),time=rep(0:1,3),y=c(.2,-.1,.4,.3,-.2,.1),w=2)
  f <- dipme(y~time+(1|id),d,"id","time","w",backend="TMB",prepare=TRUE)
  s <- f$specification
  s$parameters$beta <- c(0,0)
  s$parameters$log_sigma <- 0
  raw_data <- s$data
  raw_data$obs_weight <- f$weights$observation_raw
  raw_data$subject_weight <- f$weights$subject_raw
  raw_specification <- s
  raw_specification$data <- raw_data
  raw <- dipmix:::make_tmb_object(raw_specification)
  normalised <- dipmix:::make_tmb_object(s)
  evaluate <- function(obj) vapply(c(-3,-8,-13),function(log_sd) {
      p <- obj$par
      p["log_sd"] <- log_sd
      as.numeric(obj$fn(p))
    },numeric(1))
  raw_values <- evaluate(raw)
  normalised_values <- evaluate(normalised)
  expect_true(all(diff(raw_values)<0))
  expect_equal(unname(raw_values[3]-raw_values[2]),-5*(sum(raw_data$subject_weight)-3),tolerance=1e-6)
  expect_equal(unname(normalised_values[3]-normalised_values[2]),0,tolerance=1e-6)
})

test_that("non-unit weights no longer drive fitting into NaN evaluations", {
  set.seed(420)
  d <- data.frame(id=rep(1:100,each=4),time=rep(0:3,100),w=1.25)
  d$y <- .3+.15*d$time+rnorm(100,sd=.35)[d$id]+rnorm(400,sd=.6)
  # This example previously shrank the raw-weight standard deviation to about
  # 8e-155 and emitted repeated NaN warnings. Both normalised vectors are now
  # exactly one, so the fit must match the same data with unit input weights.
  fit <- expect_warning(dipme(y~time+(1|id),d,"id","time","w",backend="TMB"),NA)
  unit <- dipme(y~time+(1|id),d,"id","time",weights=rep(1,nrow(d)),backend="TMB")
  expect_equal(fit$fit$opt$convergence,0L)
  expect_true(fit$fit$pdHess)
  expect_true(all(is.finite(fit$fit$vcov)))
  expect_equal(fit$fit$coefficients,unit$fit$coefficients)
  expect_equal(fit$weights$normalisation,1.25)
})

test_that("TMB and brms prepare identical observation and subject powers", {
  skip_if_not_installed("brms")
  d <- simulate_dipmix(25,4,seed=72)
  d$recruitment <- 2+.01*d$id
  tmb <- dipme(y~time+(1+time|id),d,"id","time",probability="probability",
                 subject_weights="recruitment",backend="TMB",prepare=TRUE)
  stan <- dipme(y~time+(1+time|id),d,"id","time",probability="probability",
                  subject_weights="recruitment",backend="brms",prepare=TRUE)
  expect_equal(tmb$weights,stan$weights)
  expect_equal(tmb$specification$data$obs_weight,
                as.numeric(stan$specification$stan_data$weights))
  expect_equal(tmb$specification$data$subject_weight,
                as.numeric(stan$specification$stan_data$dipmix_subject_weight))
})

test_that("unit-weight fits agree with glmmTMB maximum likelihood", {
  # Suppress only the installed binary version warning during loading; leave
  # warnings from model fitting visible.
  if (!suppressWarnings(requireNamespace("glmmTMB", quietly = TRUE)))
    skip("glmmTMB is not installed")
  d <- simulate_dipmix(90, 4, association = 0, seed = 45)
  f <- dipme(y~time+(1+time|id), d, "id", "time", weights = rep(1,nrow(d)), backend = "TMB")
  g <- glmmTMB::glmmTMB(y~time+(1+time|id), d, family = gaussian(), REML = FALSE)
  expect_equal(unname(f$fit$coefficients[1:2]), unname(glmmTMB::fixef(g)$cond), tolerance = 2e-4)
  expect_equal(unname(f$fit$Sigma), unname(as.matrix(glmmTMB::VarCorr(g)$cond$id)), tolerance = 2e-4, ignore_attr = TRUE)
  expect_equal(f$fit$sigma, sigma(g), tolerance = 2e-4)
})

test_that("summaries, predictions and conditional curves work", {
  d <- simulate_dipmix(60, 4, seed = 23)
  d$sex <- factor(ifelse(d$id %% 2, "F", "M"))
  # Shuffle rows to test restoration of the original measurement order.
  d <- d[rev(seq_len(nrow(d))), ]
  f <- dipme(y~time+sex+(1|id), d, "id", "time", probability = "probability", backend = "TMB")
  expect_s3_class(f, "dipmix")
  expect_true(f$fit$pdHess)
  s <- summary(f)
  expect_s3_class(s, "summary.dipmix")
  expect_output(print(f), "Double inverse")
  expect_equal(rownames(s$model$fixed), c("(Intercept)", "time", "sexM"))
  expect_length(predict(f), nrow(d))
  expect_equal(predict(f), predict(f, d))
  nd <- data.frame(time = 0:3, sex = factor("F", levels = levels(d$sex)))
  p <- predict(f, nd, interval = "confidence")
  expect_equal(dim(p), c(4L,3L))
  expect_true(all(p[,"lower"] < p[,"fit"] & p[,"upper"] > p[,"fit"]))
  expect_equal(p[,"fit"], as.vector(cbind(1,0:3,0) %*% f$fit$coefficients[1:3]))
  expect_length(predict(f, re_formula = NULL), nrow(d))
  expect_error(predict(f, nd, re_formula = NULL), "known")
  nd$id <- f$weights$labels[1]
  expect_error(predict(f, nd, re_formula = NULL, interval = "confidence"), "require")
  expect_error(predict(f, nd, level = 1), "between")
  expect_error(predict(f, nd, re_formula = ~1), "NULL or NA")
  expect_error(predict(f, nd, unknown = TRUE), "further")
  for (method in list(posterior_draws, posterior_epred, posterior_predict, posterior_summary, posterior_linpred))
    expect_error(method(f), "Store TMB draws")
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    plot <- conditional_effects(f, newdata = nd)
    expect_s3_class(plot, "ggplot")
    expect_equal(plot$data$fit, p[,"fit"])
    nd$group <- "F"
    grid_plot <- conditional_effects(f, newdata = nd, group = "group", prob = .8)
    expect_s3_class(grid_plot, "ggplot")
    values <- conditional_effects(f, newdata = nd, group = "group", prob = .8, plot = FALSE)
    expect_identical(values, grid_plot$data)
    expect_true(all(values$upper - values$lower <= plot$data$upper - plot$data$lower))
    expect_error(conditional_effects(f, newdata = nd, axis = "missing"), "columns")
    expect_error(conditional_effects(f, newdata = nd, conditions = nd), "either conditions or newdata")
  }
})

test_that("Poisson and Bernoulli fits respect their response ranges", {
  set.seed(120)
  d <- data.frame(id = rep(1:60, each = 4), time = rep(0:3, 60), w = 1)
  b <- rnorm(60, sd = .65)
  d$y <- rpois(nrow(d), exp(.2 + .12*d$time + b[d$id]))
  f <- dipme(y~time+(1|id),d,"id","time","w",backend="TMB",family=poisson())
  expect_true(all(predict(f, interval="confidence") > 0))
  expect_equal(log(predict(f)), predict(f, type="link"))
  d$y <- rbinom(nrow(d),1,plogis(-.2 + .25*d$time + b[d$id]))
  f <- dipme(y~time+(1|id),d,"id","time","w",backend="TMB",family=binomial())
  p <- predict(f, interval="confidence")
  expect_true(all(p > 0 & p < 1))
  expect_equal(plogis(predict(f,type="link")),predict(f))
})

test_that("unsupported models and missing rows are refused", {
  d <- simulate_dipmix(20, seed=1)
  prep <- function(formula = y~time+(1|id), ...) dipme(formula,d,"id","time",probability="probability",backend="TMB",prepare=TRUE,...)
  expect_output(print(prep()), "Prepared")
  expect_error(prep(y~time), "exactly one")
  expect_error(prep(y~time+id+(1|id)), "cannot also")
  expect_error(prep(y~time+(1|id)+(0+time|id)), "exactly one")
  expect_error(prep(log(y)~time+(1|id)), "single data")
  expect_error(prep(y~time+offset(time)+(1|id)), "Offsets")
  expect_error(prep(y~time+I(2*time)+(1|id)), "full rank")
  expect_error(prep(family=Gamma()), "supports links")
  expect_error(prep(prior=1), "does not use")
  expect_error(prep(chains=2), "only control")
  expect_error(prep(family=poisson()), "integers")
  expect_error(prep(family=binomial()), "number of trials")
  d$y[1] <- NA
  expect_error(prep(), "missing")
})
