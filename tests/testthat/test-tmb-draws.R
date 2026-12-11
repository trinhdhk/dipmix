test_that("TMB normal draws recover the inverse Hessian and preserve seeded state", {
  d <- simulate_dipmix(60,4,seed=23)
  f <- dipme(y~time+(1+time|id),d,"id","time",probability="probability",backend="TMB")
  set.seed(82)
  previous <- .Random.seed
  draws <- tmb_draws(f, nsim=40000, seed=91)
  expect_identical(.Random.seed, previous)
  expect_equal(colnames(draws), dipmix:::tmb_parameter_names(f))
  expect_equal(attr(draws,"estimate"), dipmix:::fit_pooling_moments(f)$estimate)
  expect_equal(attr(draws,"covariance"), vcov(f,full=TRUE))
  # Independent Monte Carlo checks use errors measured in units of the target
  # standard errors, rather than a relative comparison of small covariances.
  target <- attr(draws,"estimate"); covariance <- attr(draws,"covariance")
  expect_true(all(abs(colMeans(draws)-target)/sqrt(diag(covariance)) < .025))
  standard <- sweep(draws,2,target,`-`)
  standard <- t(backsolve(chol(covariance),t(standard),transpose=TRUE))
  expect_true(max(abs(cov(standard)-diag(ncol(draws)))) < .025)
  expect_equal(draw_hessian(f,nsim=5,seed=91), tmb_draws(f,nsim=5,seed=91))
  expect_equal(dim(draw_hessian(f,seed=91)), c(1L,length(f$fit$coefficients)))
  expect_equal(dim(tmb_draws(f,nsim=3)), c(3L,length(f$fit$coefficients)))
  joint <- tmb_draws(f,nsim=5,seed=91,include_ranef=TRUE)
  p <- length(f$fit$coefficients)
  expect_equal(attr(joint,"covariance")[seq_len(p),seq_len(p)], vcov(f,full=TRUE), tolerance=1e-7)
  expect_equal(unname(tail(attr(joint,"estimate"), length(f$fit$modes))), as.vector(f$fit$modes))
  expect_equal(unname(tail(diag(attr(joint,"covariance")),length(f$fit$modes))),
               as.vector(f$fit$mode_se)^2,tolerance=1e-7)
  for (n in list(0,1.5,NA,Inf,"5")) expect_error(tmb_draws(f,nsim=n),"positive integer")
  expect_error(tmb_draws(f,include_ranef=NA),"TRUE or FALSE")
  expect_error(tmb_draws(f,seed=-1),"non-negative")
  expect_error(draw_hessian(f,unused=1),"further")
  expect_error(tmb_draws(1),"fitted TMB")
  bad <- f; bad$fit$pdHess <- FALSE
  expect_error(tmb_draws(bad),"positive definite Hessian")
  bad <- f; bad$fit$vcov[1,1] <- -1
  expect_error(tmb_draws(bad),"positive definite")
  bad <- f; bad$fit$vcov[1,1] <- NA_real_
  expect_error(tmb_draws(bad),"finite")
})

test_that("combined normal draws use all corrected parameter moments", {
  d <- simulate_dipmix(50,4,seed=271)
  a <- dipme(y~time+(1|id),d,"id","time",weights=rep(1,nrow(d)),backend="TMB")
  d$y <- 1.15*d$y
  b <- dipme(y~time+(1|id),d,"id","time",weights=rep(1,nrow(d)),backend="TMB")
  subset <- combine(a,b,reference=a,variables="time")
  complete <- combine(a,b,reference=a)
  draws <- tmb_draws(subset,nsim=20,seed=91)
  expect_equal(attr(draws,"estimate"),coef(complete))
  expect_equal(attr(draws,"covariance"),vcov(complete))
  expect_equal(attr(draws,"rubin"),complete$pool)
  expect_equal(draw_hessian(subset,nsim=20,seed=91),draws)
  unanchored <- tmb_draws(combine(a,b),nsim=5,seed=91)
  expect_equal(attr(unanchored,"estimate"),coef(combine(a,b)))
  joint <- tmb_draws(subset,nsim=5,seed=91,include_ranef=TRUE)
  p <- length(a$fit$coefficients)
  expect_equal(attr(joint,"covariance")[seq_len(p),seq_len(p)],vcov(complete),tolerance=1e-7)
  expect_equal(unname(tail(diag(attr(joint,"covariance")),length(a$fit$modes))),
               as.vector(attr(ranef(subset),"rubin")$id$total),tolerance=1e-7)
  if (requireNamespace("brms",quietly=TRUE) && requireNamespace("rstan",quietly=TRUE)) {
    adapter <- as_brmsfit(subset,draws=draws,seed=92)
    expect_equal(adapter$dipmix_approximation$rubin,complete$pool)
    effects <- conditional_effects(subset,effects="time",nsim=200,seed=91,
                                   resolution=5,robust=FALSE)
    expect_equal(attr(effects,"dipmix_approximation")$covariance,vcov(complete))
    expect_equal(attr(effects,"dipmix_approximation")$rubin,complete$pool)
    matching <- tmb_draws(subset,nsim=200,seed=91)
    X <- dipmix:::.prediction_design(a,effects$time)$X
    means <- matching[,seq_len(ncol(X))] %*% t(X)
    expect_equal(effects$time$estimate__,unname(colMeans(means)),tolerance=1e-10)
    expect_equal(effects$time$se__,unname(apply(means,2,sd)),tolerance=1e-10)
  }
  bad <- subset; bad$fits[[2]]$weights$labels[1] <- "absent"
  expect_error(tmb_draws(bad,include_ranef=TRUE),"same complete")
})

test_that("TMB normal draws supply exact matching brms predictions and effects", {
  skip_if_not_installed("brms")
  skip_if_not_installed("rstan")
  d <- simulate_dipmix(60,4,seed=23)
  d$sex <- factor(ifelse(d$id%%2,"F","M"))
  f <- dipme(y~time*sex+(1+time|id),d,"id","time",probability="probability",backend="TMB")
  draws <- tmb_draws(f,nsim=1000,seed=91)
  before <- .Random.seed
  adapter <- as_brmsfit(f,draws=draws,seed=92)
  expect_identical(.Random.seed,before)
  expect_s3_class(adapter,"brmsfit")
  expect_s3_class(adapter,"dipmix_brms_approximation")
  expect_equal(summary(adapter),summary(f))
  expect_output(print(adapter),"normal likelihood draws")
  expect_false(grepl("Rhat|Bulk_ESS|Tail_ESS",as.character(glue::glue_collapse(
    sprintf("%s", as.character(capture.output(print(adapter)))),
    sep = "\n"
  ))))
  grid <- data.frame(time=c(1,2,3,4),sex=factor(c("F","M","F","M"),levels=levels(d$sex)))
  expected <- draws[,seq_len(ncol(f$design$X))] %*% t(dipmix:::.prediction_design(f,grid)$X)
  actual <- brms::posterior_epred(adapter,newdata=grid,re_formula=NA)
  # CSV reading may permute draw order. Check column distributions and their
  # covariance, including interactions and the uncentred fitted intercept.
  expect_equal(unname(colMeans(actual)),unname(colMeans(expected)),tolerance=1e-10)
  expect_equal(unname(cov(actual)),unname(cov(expected)),tolerance=1e-10)
  effects <- conditional_effects(f,effects="time",conditions=data.frame(sex="F"),
    nsim=1000,seed=91,resolution=5,robust=FALSE)
  expect_identical(.Random.seed,before)
  expect_s3_class(effects,"brms_conditional_effects")
  expect_equal(effects,brms::conditional_effects(f,effects="time",conditions=data.frame(sex="F"),
    nsim=1000,seed=91,resolution=5,robust=FALSE))
  reference <- brms::conditional_effects(adapter,effects="time",conditions=data.frame(sex="F"),
    resolution=5,robust=FALSE)
  expect_equal(effects$time,reference$time,tolerance=1e-10)
  profiles <- data.frame(sex = c("F", "M"), row.names = c("Female", "Male"))
  conditioned <- conditional_effects(f, effects = "time", conditions = profiles,
    nsim = 1000, seed = 91, resolution = 5, prob = .8, robust = FALSE)
  reference <- brms::conditional_effects(adapter, effects = "time",
    conditions = profiles, resolution = 5, prob = .8, robust = FALSE)
  expect_equal(conditioned$time, reference$time, tolerance = 1e-10)
  expect_equal(as.character(unique(conditioned$time$sex)), c("F", "M"))

  expect_equal(conditional_effects(adapter,effects="time",resolution=5)$time,
                brms::conditional_effects(adapter,effects="time",resolution=5)$time)
  # The effects' standard errors agree with the independently calculated
  # simulated mean trajectories at exactly the returned covariate grid.
  expected_grid <- effects$time
  expected_grid$sex <- factor(expected_grid$sex,levels=levels(d$sex))
  values <- draws[,seq_len(ncol(f$design$X))] %*% t(dipmix:::.prediction_design(f,expected_grid)$X)
  expect_equal(effects$time$estimate__,unname(colMeans(values)),tolerance=1e-10)
  expect_equal(effects$time$se__,unname(apply(values,2,sd)),tolerance=1e-10)
  plots <- plot(effects,plot=FALSE,ask=FALSE)
  expect_s3_class(plots[[1]],"ggplot")
  # Check the Bayesian delegation branch with the same known brms prediction
  # object. Separate sampled tests exercise genuinely Bayesian fits.
  delegated <- f; delegated$backend <- "brms"; delegated$fit <- adapter
  expect_equal(conditional_effects(delegated,effects="time",resolution=5),
                brms::conditional_effects(adapter,effects="time",resolution=5))
  class(delegated) <- c("dipmix_combined","dipmix")
  expect_error(conditional_effects(delegated),"combined Bayesian")

  joint <- tmb_draws(f,nsim=100,seed=91,include_ranef=TRUE)
  adapter_joint <- as_brmsfit(f,draws=joint,include_ranef=TRUE,seed=92)
  random <- brms::ranef(adapter_joint)$id
  expect_true(all(is.finite(random)))
  point <- colMeans(joint[, dipmix:::tmb_subject_draw_names(f)])
  expected_random <- t(matrix(point,nrow=ncol(f$design$Z),
    dimnames=list(c("Intercept","time"),f$weights$labels)))
  expect_equal(random[,"Estimate",],expected_random[dimnames(random)[[1]],],tolerance=1e-10)
  actual <- brms::posterior_epred(adapter_joint,re_formula=NULL)
  # Use the same draw's regression and subject coefficients together; drawing
  # them independently would lose their fitted covariance and fail this check.
  linear <- joint[,seq_len(ncol(f$design$X))] %*% t(f$design$X)
  p <- length(f$fit$coefficients)
  for (j in seq_len(nrow(f$data))) {
    i <- f$weights$subject[j]
    linear[,j] <- linear[,j] + joint[,p+(i-1)*ncol(f$design$Z)+seq_len(ncol(f$design$Z))] %*% f$design$Z[j,]
  }
  expect_equal(unname(colMeans(actual)),unname(colMeans(linear)),tolerance=1e-10)
  expect_s3_class(conditional_effects(f,effects="time",re_formula=NULL,
    conditions=data.frame(id=f$weights$labels[1],sex="F"),nsim=100,seed=91,resolution=5),"brms_conditional_effects")
  expect_error(as_brmsfit(f,draws=draws[1,,drop=FALSE]),"at least two")
  expect_error(as_brmsfit(f,draws=draws[,-1,drop=FALSE]),"complete named")
  expect_error(as_brmsfit(f,include_ranef=NA),"TRUE or FALSE")
  bad <- draws; bad[1,1] <- Inf
  expect_error(as_brmsfit(f,draws=bad),"finite")
  expect_error(as_brmsfit(1),"fitted TMB")
  plain <- draws
  attr(plain,"estimate") <- attr(plain,"covariance") <- attr(plain,"approximation") <- NULL
  expect_equal(as_brmsfit(f,draws=plain,seed=92)$dipmix_approximation$covariance,vcov(f,full=TRUE))
})

test_that("conversion retains transformed predictors and formulas without an intercept", {
  skip_if_not_installed("brms")
  skip_if_not_installed("rstan")
  d <- simulate_dipmix(60,4,seed=23)
  for (formula in list(y~1+(1|id),y~0+time+(1|id),
                       y~splines::ns(time,df=2)+(1+time|id))) {
    fit <- dipme(formula,d,"id","time",probability="probability",backend="TMB")
    draws <- tmb_draws(fit,nsim=50,seed=91)
    adapter <- as_brmsfit(fit,draws=draws,seed=92)
    expected <- draws[,seq_len(ncol(fit$design$X)),drop=FALSE] %*% t(fit$design$X)
    actual <- brms::posterior_epred(adapter,re_formula=NA)
    expect_equal(unname(colMeans(actual)),unname(colMeans(expected)),tolerance=1e-10)
  }
})
