test_that("Stan uses normalised weights and leaves the LKJ prior unchanged", {
  skip_if_not_installed("brms")
  d <- simulate_dipmix(25, seed=8)
  d$w <- 1/d$probability
  f <- dipme(y~time+(1+time|id), d,"id","time","w", prepare=TRUE,
              prior=brms::prior(lkj(2), class="cor"))
  expect_s3_class(f,"dipmix_spec")
  sd <- f$specification$stan_data
  expect_equal(sd$weights, f$weights$observation, ignore_attr=TRUE)
  expect_equal(sd$dipmix_subject_weight, f$weights$subject_weight, ignore_attr=TRUE)
  expect_equal(sd$dipmix_mean_subject_weight, f$weights$normalisation)
  expect_equal(as.integer(sd$J_1), f$weights$subject)
  expect_match(f$specification$code, "lkj_corr_cholesky_lpdf(L_1 | 2)", fixed=TRUE)
  expect_match(f$specification$code, "(dipmix_subject_weight[i] - 1)", fixed=TRUE)
  expect_match(f$specification$code, "real dipmix_lkj_prior = lkj_corr_cholesky_lpdf(L_1 | 2);", fixed=TRUE)
  expect_match(f$specification$code, "(lprior - dipmix_lkj_prior) / dipmix_mean_subject_weight", fixed=TRUE)
  expect_false(grepl("target()", f$specification$code, fixed=TRUE))
  expect_error(dipme(y~time+(1|id),d,"id","time","w",prepare=TRUE,threads=2), "Unsupported")
})

test_that("prior scaling includes every LKJ block and rejects unfamiliar contributions", {
  code <- "real lprior = 0; lprior += normal_lpdf(b | 0, 2); lprior += lkj_corr_cholesky_lpdf(L_1 | 2); lprior += lkj_corr_cholesky_lpdf(L_2 | 3); target += lprior;"
  addition <- dipmix:::.stan_prior_scaling(code)
  expect_match(addition, "lkj_corr_cholesky_lpdf(L_1 | 2) + lkj_corr_cholesky_lpdf(L_2 | 3)", fixed=TRUE)
  expect_error(dipmix:::.stan_prior_scaling("target += normal_lpdf(b | 0, 2);"),"unsupported")
  unfamiliar <- sub("lkj_corr_cholesky_lpdf(L_1 | 2)",
                    "2 * lkj_corr_cholesky_lpdf(L_1 | 2)", code, fixed=TRUE)
  expect_error(dipmix:::.stan_prior_scaling(unfamiliar),"LKJ prior contribution is unsupported")
  skip_if_not_installed("brms")
  d <- simulate_dipmix(25,seed=8)
  f <- dipme(brms::bf(y~time+(1+time|id),sigma~time+(1+time|id)),
              d,"id","time",probability="probability",prepare=TRUE)
  expect_match(f$specification$code,
               "lkj_corr_cholesky_lpdf(L_1 | 1) + lkj_corr_cholesky_lpdf(L_2 | 1)",fixed=TRUE)
  single <- dipme(y~time+(1|id),d,"id","time",probability="probability",prepare=TRUE)
  expect_match(single$specification$code,"real dipmix_lkj_prior = 0;",fixed=TRUE)
})

test_that("Stan log densities scale parameter priors but retain LKJ and Jacobians", {
  skip_if(Sys.getenv("DIPMIX_TEST_STAN") != "true")
  skip_if_not_installed("brms")
  skip_if_not_installed("cmdstanr")
  # Equal raw observation and subject weights leave both normalised weight
  # vectors at one. Changing their common value can therefore change only
  # the non-LKJ parameter prior. Three subject coefficients ensure that even
  # LKJ(1) has a non-constant Cholesky density, unlike the two-dimensional case.
  d <- data.frame(id=rep(1:4,each=3),time=rep(0:2,4),y=seq(.2,1.8,length.out=12),w=1)
  prior <- brms::prior(normal(0,2),class="b") +
    brms::prior(normal(0,3),class="Intercept") +
    brms::prior(exponential(1.3),class="sigma") +
    brms::prior(exponential(.8),class="sd") + brms::prior(lkj(2),class="cor")
  f <- dipme(y~time+I(time^2)+(1+time+I(time^2)|id),d,"id","time","w",prior=prior,prepare=TRUE)
  model <- cmdstanr::cmdstan_model(cmdstanr::write_stan_file(f$specification$code),quiet=TRUE)
  R <- matrix(c(1,.2,.3,.2,1,.1,.3,.1,1),3)
  pars <- list(b=c(.1,-.05),Intercept=.7,sigma=.8,sd_1=c(.6,.9,1.1),
               z_1=matrix(seq(-.4,.4,length.out=12),3),L_1=t(chol(R)))
  parameter_file <- tempfile(fileext=".json")
  cmdstanr::write_stan_json(pars,parameter_file)
  # Evaluate the same constrained parameters with and without automatic
  # Jacobians. Neither the LKJ density nor these Jacobians should change
  # when the raw mean weight changes from one to four.
  values <- matrix(NA_real_,2,2)
  for (jacobian in 0:1) for (k in 1:2) {
    stan_data <- f$specification$stan_data
    stan_data$dipmix_mean_subject_weight <- c(1,4)[k]
    data_file <- tempfile(fileext=".json")
    output_file <- tempfile(fileext=".csv")
    cmdstanr::write_stan_json(stan_data,data_file)
    result <- system2(model$exe_file(),
                      c("log_prob",sprintf("constrained_params=%s", as.character(shQuote(parameter_file))),
                        sprintf("jacobian=%s", as.character(jacobian)),"data",sprintf(
                          "file=%s",
                          as.character(shQuote(data_file))
                        ),
                        "output",sprintf("file=%s", as.character(shQuote(output_file))),"sig_figs=18"),
                      stdout=TRUE,stderr=TRUE)
    expect_null(attr(result,"status"),info=as.character(glue::glue_collapse(
      sprintf("%s", as.character(result)),
      sep = "\n"
    )))
    values[k,jacobian+1] <- read.csv(output_file,comment.char="#",check.names=FALSE)[[1]][1]
  }
  non_lkj <- sum(dnorm(pars$b,0,2,log=TRUE)) + dnorm(pars$Intercept,0,3,log=TRUE) +
    dexp(pars$sigma,1.3,log=TRUE) + sum(dexp(pars$sd_1,.8,log=TRUE))
  expect_equal(values[2,]-values[1,],rep((1/4-1)*non_lkj,2),tolerance=1e-5)
  expect_equal(values[2,2]-values[2,1],values[1,2]-values[1,1],tolerance=1e-5)
  expect_gt(abs(values[1,2]-values[1,1]),.01)
})

test_that("a sampled Bayesian fit supports all posterior methods", {
  # Run explicitly when a working Stan compiler is available. Ordinary checks
  # exercise generation and indexing without requiring a Stan installation.
  skip_if(Sys.getenv("DIPMIX_TEST_STAN") != "true")
  skip_if_not_installed("brms")
  skip_if_not_installed("cmdstanr")
  d <- simulate_dipmix(30, 3, seed=32)
  f <- dipme(y~time+(1|id),d,"id","time",probability="probability",
              chains=2, cores=2, iter=400, warmup=200, seed=10, refresh=0)
  expect_s3_class(f$fit,"brmsfit")
  expect_equal(VarCorr(f),brms::VarCorr(f$fit))
  expect_equal(brms::VarCorr(f),brms::VarCorr(f$fit))
  expect_s3_class(summary(f),"summary.dipmix")
  expect_equal(conditional_effects(f,effects="time",resolution=5),
                brms::conditional_effects(f$fit,effects="time",resolution=5))
  expect_equal(ncol(posterior_epred(f)),nrow(d))
  expect_equal(ncol(posterior_predict(f)),nrow(d))
  expect_true(ncol(posterior_draws(f)) > 2)
  expect_true(nrow(posterior_summary(f)) > 2)
  expect_equal(ncol(posterior_linpred(f)),nrow(d))
  expect_equal(dim(brms::posterior_epred(f)),dim(posterior_epred(f)))
  expect_equal(dim(brms::posterior_predict(f)),dim(posterior_predict(f)))
  expect_equal(brms::posterior_summary(f),posterior_summary(f))
  expect_equal(dim(brms::posterior_linpred(f)),dim(posterior_linpred(f)))
  expect_length(predict(f),nrow(d))
  expect_equal(dim(predict(f,interval="confidence")), c(nrow(d),3L))
  expect_length(predict(f,type="link"),nrow(d))
  expect_length(predict(f,re_formula=NULL),nrow(d))
  grid <- data.frame(time = c(1, 2))
  expect_equal(dim(posterior_epred(f, grid)), c(400L, 2L))
  expect_equal(dim(posterior_predict(f, grid)), c(400L, 2L))
  # Identical fits have no between-fit variation: this checks the actual brms
  # draws, prediction dimensions and the delayed brms method registrations.
  pooled <- combine(f, f)
  variance <- VarCorr(pooled)
  expect_equal(variance$id$sd[,"Estimate"],VarCorr(f)$id$sd[,"Estimate"])
  expect_equal(variance$id$sd[,"Est.Error"],VarCorr(f)$id$sd[,"Est.Error"])
  expect_equal(dim(VarCorr(pooled,summary=FALSE)$id$sd),c(800L,1L))
  expect_equal(as.numeric(coef(pooled)), as.numeric(colMeans(as.matrix(posterior_draws(pooled)))))
  expect_equal(brms::posterior_summary(pooled), posterior_summary(pooled))
  expect_equal(dim(brms::posterior_epred(pooled, grid)), c(800L, 2L))
  expect_equal(dim(brms::posterior_predict(pooled, grid)), c(800L, 2L))
  expect_equal(dim(brms::posterior_linpred(pooled, newdata = grid)), c(800L, 2L))
  pr <- predict(pooled, grid, interval = "confidence")
  expect_equal(pr[, "fit"], as.numeric(predict(f, grid)))
  expect_equal(attr(pr, "rubin")$between, rep(0, 2))
  # Refit two sets of weights using the actual fitted priors and changed
  # sampling settings, then check the retained main-fit prediction centre.
  first <- second <- d
  first$boot_weight <- exp(.02*d$time)/d$probability
  second$boot_weight <- exp(-.02*d$time)/d$probability
  boot <- mix(f,list(first,second),weights="boot_weight",
                    chains=2,cores=2,iter=400,warmup=200,seed=61,refresh=0)
  expect_s3_class(boot,"dipmix_combined")
  expect_equal(boot$fits[[1]]$setup$arguments$seed,61L)
  expect_equal(boot$fits[[2]]$setup$arguments$seed,62L)
  expect_equal(boot$fits[[1]]$specification$arguments$prior$prior,f$fit$prior$prior)
  expect_equal(predict(boot,grid,interval="confidence")[,"fit"],as.numeric(predict(f,grid)))
  expect_equal(posterior_summary(boot)[,"Estimate"],coef(boot))
  expect_equal(length(boot$fits),2L)
  # Preserve a short fit for examining diagnostics during local development.
  if (nzchar(Sys.getenv("DIPMIX_STAN_FIT"))) saveRDS(f,Sys.getenv("DIPMIX_STAN_FIT"))
})

test_that("brms retains all measurements when processing methods share a visit", {
  skip_if_not_installed("brms")
  set.seed(713)
  d <- expand.grid(method=factor(c("A","B")),time=0:2,id=1:20)
  d$y <- 1+.2*d$time+.3*(d$method=="B")+rnorm(20,sd=.7)[d$id]+rnorm(nrow(d),sd=.5)
  d$w <- 1+.1*d$time
  specification <- dipme(y~time+method+(1|id),d,"id","time","w",prepare=TRUE)
  expect_equal(specification$specification$stan_data$N,nrow(d))
  expect_equal(specification$specification$stan_data$N_1,20L)
  expect_equal(as.integer(specification$specification$stan_data$J_1),specification$weights$subject)
  expect_equal(length(specification$specification$stan_data$weights),nrow(d))
  expect_equal(specification$weights$subject_raw,rep(1,20))
  skip_if(Sys.getenv("DIPMIX_TEST_STAN")!="true")
  fit <- dipme(y~time+method+(1|id),d,"id","time","w",
                 chains=2,cores=2,iter=400,warmup=200,seed=73,refresh=0)
  expect_equal(ncol(posterior_epred(fit)),nrow(d))
  expect_length(predict(fit),nrow(d))
})

test_that("portable priors require a parameter assignment and preserve the law", {
  skip_if_not_installed("brms")
  law <- dipmix_prior("laplace", mu = -0.25, scale = 0.5)
  native <- as_dipmix_prior(law, class = "b", coef = "time")
  expect_equal(native$prior, "double_exponential(-0.25, 0.5)")
  expect_equal(native$coef, "time")
  data <- simulate_dipmix(25, seed = 8)
  prepared <- dipme(y ~ time + (1 | id), data, "id", "time",
                  probability = "probability", prior = native, prepare = TRUE)
  expect_match(prepared$specification$code,
    "double_exponential_lpdf\\(b\\[1\\] \\| -0.25, 0.5\\)", perl = TRUE)
  expect_error(dipme(y ~ time + (1 | id), data, "id", "time",
    probability = "probability", prior = law, prepare = TRUE), "as_dipmix_prior")
  expect_error(as_dipmix_prior(dipmix_prior(mu = 1:2), class = "b"), "scalar")
  law$df <- 2
  expect_error(as_dipmix_prior(law, class = "b"), "unused")
  expect_error(dipmix_prior(mu = 1i), "finite numbers")
})

test_that("portable priors print their coefficient values in constructor order", {
  law <- dipmix_prior("student_t", df = 7, mu = c(0, 1), scale = c(1, 0.5))
  expect_identical(capture.output(print(law)),
    "prior_student_t(df = 7, mu = c(0, 1), scale = c(1.0, 0.5))")
})

test_that("the prepared model exposes saved and default brms priors", {
  skip_if_not_installed("brms")
  d <- simulate_dipmix(n = 14, visits = 3, seed = 24)
  spec <- dipme(y ~ time + (1 | id), d, "id", "time",
              probability = "probability", backend = "brms", prepare = TRUE)
  expect_identical(spec$priors, spec$specification$brms$prior)
  expect_gt(nrow(default_prior(spec)), 0L)
  expect_identical(default_prior(spec), brms::default_prior(spec))
})
