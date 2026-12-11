test_that("RTMB retains C++ densities, derivatives and Laplace integrals", {
  reference <- readRDS(test_path("fixtures","cpp-reference.rds"))
  expect_length(reference$evaluations,21L)
  for (name in names(reference$evaluations)) {
    r <- reference$evaluations[[name]]
    joint <- dipmix:::make_tmb_object(r$specification,random=NULL,map=list())
    expect_equal(as.numeric(joint$fn(joint$par)),as.numeric(r$joint),tolerance=1e-10,info=name)
    expect_equal(as.numeric(joint$gr(joint$par)),as.numeric(r$gradient),tolerance=1e-9,info=name)
    expect_equal(unname(joint$he(joint$par)),unname(r$hessian),tolerance=1e-8,info=name)
    expect_equal(joint$report()$Sigma,r$covariance,tolerance=1e-12,info=name)
    # The comparison includes the integrated likelihood and its derivative,
    # rather than checking only a joint density at fixed subject effects.
    marginal <- dipmix:::make_tmb_object(r$specification)
    expect_equal(as.numeric(marginal$fn(marginal$par)),as.numeric(r$marginal),tolerance=1e-9,info=name)
    expect_equal(as.numeric(marginal$gr(marginal$par)),as.numeric(r$marginal_gradient),tolerance=1e-8,info=name)
  }
})

test_that("RTMB fitted estimates and uncertainty agree with the archived C++ fits", {
  reference <- readRDS(test_path("fixtures","cpp-reference.rds"))
  expect_length(reference$fits,17L)
  for (name in names(reference$fits)) {
    r <- reference$fits[[name]]
    fit <- dipmix:::fit_tmb(r$specification)
    expect_identical(fit$engine,"RTMB")
    expect_identical(names(fit$coefficients),names(r$coefficients))
    expect_equal(fit$opt$convergence,0L,info=name)
    expect_true(fit$pdHess,info=name)
    expect_equal(fit$opt$objective,r$objective,tolerance=1e-8,info=name)
    expect_equal(fit$coefficients,r$coefficients,tolerance=1e-5,info=name)
    expect_equal(fit$vcov,r$covariance,tolerance=1e-5,info=name)
    expect_equal(fit$modes,r$modes,tolerance=1e-5,info=name)
    expect_equal(fit$mode_se,r$mode_se,tolerance=1e-5,info=name)
    expect_equal(fit$report,r$report,tolerance=1e-5,info=name)
  }
})

test_that("mixture probabilities and hurdle normalisers retain derivatives in the tails", {
  reference <- readRDS(test_path("fixtures","cpp-reference.rds"))
  for (name in c("zero_inflated_poisson","hurdle_gamma","hurdle_lognormal")) {
    s <- reference$evaluations[[name]]$specification
    s$parameters$extra_logit <- 40
    obj <- dipmix:::make_tmb_object(s,random=NULL,map=list())
    expect_true(is.finite(obj$fn(obj$par)),info=name)
    expect_true(all(is.finite(obj$gr(obj$par))),info=name)
  }
  # Very small means make 1-exp(log(p0)) lose precision. The log/expm1 form
  # retains a finite positive-count hurdle density and finite derivatives.
  for (name in c("hurdle_poisson","hurdle_negbinomial")) {
    s <- reference$evaluations[[name]]$specification
    s$parameters$beta <- c(-30,0)
    obj <- dipmix:::make_tmb_object(s,random=NULL,map=list())
    expect_true(is.finite(obj$fn(obj$par)),info=name)
    expect_true(all(is.finite(obj$gr(obj$par))),info=name)
  }
})
