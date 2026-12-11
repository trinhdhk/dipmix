test_that("empty data save a model without calculating observation quantities", {
  formula <- y ~ time + (1 | id)
  template <- dipme(formula, data.frame(), "id", "time", weights = "w",
    backend = "TMB", control = list(iter.max = 1200), draw_hessian = TRUE,
    nsim = 100, simulation_seed = 29, include_ranef = TRUE)
  expect_s3_class(template, "dipmix_template")
  expect_s3_class(template, "dipmix")
  expect_identical(template$formula, formula)
  expect_equal(nrow(template$data), 0L)
  for (name in c("fit", "weights", "design", "specification", "trial_values"))
    expect_null(template[[name]])
  expect_identical(template$setup$weights, "w")
  expect_equal(template$setup$arguments$control$iter.max, 1200)
  expect_true(template$setup$arguments$draw_hessian)
  expect_true(template$setup$arguments$include_ranef)
  expect_equal(template$setup$arguments$nsim, 100)
  expect_equal(template$setup$arguments$simulation_seed, 29)
  expect_output(print(template), "bootstrap mean")
  expect_error(summary(template), "Fit the template")
  expect_error(predict(template), "Fit the template")
  expect_s3_class(dipme(formula, data.frame(time = numeric()), "id", "time",
    backend = "TMB", prepare = TRUE), "dipmix_template")
  expect_error(dipme(formula, data.frame(), "id", "time", weights = 1:3), "column name")
  expect_error(dipme(formula, data.frame(), "id", "time", trials = 5), "column name")
  expect_error(dipme(formula, data.frame(), c("id", "other"), "time"), "single column")
  expect_error(dipme(~time, data.frame(), "id", "time"), "two-sided")
  expect_error(dipme(formula, data.frame(), "id", "time", weights="w", probability="p"), "not both")
  expect_error(dipme(formula, data.frame(), "id", "time", numerator="r"), "requires probability")
  expect_error(dipme(formula, data.frame(), "id", "time", backend="TMB", prior=1), "does not use prior")
  expect_error(dipme(formula, data.frame(), "id", "time", backend="TMB", iter=20), "only control")
  expect_error(dipme(y|trials(n)~time+(1|id),data.frame(),"id","time",trials="n"), "not both")
})

test_that("templates and formulas pool estimates about the bootstrap mean", {
  d <- simulate_dipmix(50, 4, seed = 961)
  d$w <- 1/d$probability
  datasets <- lapply(c(.1, .4, .7), function(shift) {
    repeat_data <- d
    repeat_data$y <- d$y + shift
    repeat_data$w <- d$w * exp(shift * .05 * d$time)
    repeat_data
  })
  names(datasets) <- c("first", "second", "third")
  formula <- y ~ time + (1 | id)
  template <- dipme(formula, data.frame(), "id", "time", weights="w", backend="TMB",
                   control=list(iter.max=1100,eval.max=1600))
  result <- mix(template, datasets)
  expected <- combine(lapply(datasets, function(data)
    dipme(formula, data, "id", "time", weights="w",backend="TMB",
      control=list(iter.max=1100,eval.max=1600))))
  direct <- mix(formula, datasets, id="id", time="time", weights="w",backend="TMB",
                  control=list(iter.max=1100,eval.max=1600))
  expect_s3_class(result,"dipmix_combined")
  expect_s3_class(result,"dipmix")
  expect_null(result$reference)
  expect_identical(result$template,template)
  expect_null(template$fit)
  expect_null(template$weights)
  expect_equal(result$pool,expected$pool)
  expect_equal(direct$pool,expected$pool)
  expect_identical(names(result$fits),names(datasets))
  # Calculate the mean and both variance terms independently of combine().
  # The template supplies no parameter estimate or extra covariance term.
  moments <- lapply(result$fits,dipmix:::fit_pooling_moments)
  estimates <- do.call(rbind,lapply(moments,`[[`,"estimate"))
  within <- Reduce(`+`,lapply(moments,`[[`,"covariance"))/3
  between <- cov(estimates)
  expect_equal(coef(result),colMeans(estimates))
  expect_equal(result$within,within)
  expect_equal(result$between,between)
  expect_equal(result$total,within+4/3*between)
  expect_equal(summary(result)$centring,"bootstrap mean")
  expect_output(print(result),"bootstrap mean")
  grid <- data.frame(time=0:3)
  expect_equal(predict(result,grid,interval="confidence"),predict(expected,grid,interval="confidence"))
  expect_equal(fixef(result),fixef(expected))
  expect_equal(ranef(result),ranef(expected))
  if (suppressWarnings(requireNamespace("glmmTMB",quietly=TRUE)))
    expect_equal(VarCorr(result),VarCorr(expected))
  expect_equal(weight_data(result)$.weight,
    rowMeans(do.call(cbind,lapply(result$fits,function(f) f$weights$observation_raw))))
  expect_equal(predict(direct,grid),predict(result,grid))
  # Stacked repeats use the same saved model and the same order of repeats.
  stacked <- do.call(rbind,Map(function(data,name) {
    data$repeat_id <- name
    data
  },datasets,names(datasets)))
  expect_equal(mix(template,stacked,replicate="repeat_id")$pool,result$pool)
  expect_equal(mix(formula,stacked,id="id",time="time",weights="w",backend="TMB",
    replicate="repeat_id",control=list(iter.max=1100,eval.max=1600))$pool,result$pool)
  subset <- mix(template,datasets,variables="time")
  expect_equal(coef(subset),coef(result)["time"])
  expect_equal(dim(subset$total),c(1L,1L))
  if (requireNamespace("brms",quietly=TRUE) && requireNamespace("rstan",quietly=TRUE)) {
    samples <- draw_H(result,nsim=50,seed=18)
    expect_equal(attr(samples,"estimate"),coef(result))
    expect_equal(attr(samples,"covariance"),vcov(result))
    expect_equal(dim(posterior_epred(result,grid)),c(50L,4L))
    expect_equal(nrow(conditional_contrast(result,list(time=2),list(time=0))),1L)
  }
  # A template can leave weight columns undecided until the data are supplied.
  unweighted_template <- dipme(formula,data.frame(),"id","time",backend="TMB",
                            control=list(iter.max=1100,eval.max=1600))
  expect_equal(mix(unweighted_template,datasets,weights="w")$pool,result$pool)
  expect_error(mix(unweighted_template,datasets),"Supply weights")
  expect_error(suppressWarnings(mix(template,datasets,variables="missing")),"at least two successful")
})

test_that("binomial templates retain trial columns and response additions", {
  d <- simulate_dipmix(60,4,seed=18)
  d$n <- 8
  set.seed(91); subject <- rnorm(60,sd=.7)
  d$y <- rbinom(nrow(d),d$n,plogis(-.4+.2*d$time+subject[d$id]))
  datasets <- list(d,d)
  template <- dipme(y~time+(1|id),data.frame(),"id","time",probability="probability",
                  family="binomial",trials="n",backend="TMB")
  fit <- mix(template,datasets)
  direct <- mix(y~time+(1|id),datasets,id="id",time="time",probability="probability",
                family="binomial",trials="n",backend="TMB")
  addition <- mix(y|trials(n)~time+(1|id),datasets,id="id",time="time",
                  probability="probability",family="binomial",backend="TMB")
  expect_equal(direct$pool,fit$pool)
  expect_equal(addition$pool,fit$pool)
  expect_true(all(fit$fits[[1]]$trial_values == 8))
  expect_equal(as.numeric(predict(fit,data.frame(time=0:2,n=8))),
               2*as.numeric(predict(fit,data.frame(time=0:2,n=4))))
})

test_that("Bayesian templates retain supplied priors and need no main posterior", {
  skip_if_not_installed("brms")
  prior <- brms::set_prior("normal(0, 3)", class="b")
  formula <- brms::bf(y~time+(1|id),sigma~time)
  template <- dipme(formula,data.frame(),"id","time",weights="w",backend="brms",
    prior=prior,stan_backend="rstan",iter=800,seed=11)
  expect_identical(dipmix:::bootstrap_setup(template)$prior,prior)
  captured <- list()
  # Known posterior samples make the pooling calculation and prior handling
  # exact, without Monte Carlo error from fitting a new Stan model.
  testthat::local_mocked_bindings(
    posterior_draws.dipmix=function(object,...) object$fit$draws,
    dipme=function(formula,data,id,time,backend,family,prior,stan_backend,trials,weights,
                   subject_weights,probability,numerator,...) {
      args <- list(...)
      captured[[length(captured)+1L]] <<- c(list(prior=prior),args)
      structure(list(formula=formula,data=data,id=id,time=time,backend=backend,
        family=gaussian(),fit=list(draws=cbind(b_Intercept=(1:4)+mean(data$w)))),class="dipmix")
    },.package="dipmix")
  first <- data.frame(id=1,time=0,y=1,w=1)
  second <- first; second$w <- 3
  fit <- mix(template,list(first,second))
  expect_null(fit$reference)
  expect_equal(coef(fit),c(b_Intercept=4.5))
  expect_equal(captured[[1]]$seed,11L)
  expect_equal(captured[[2]]$seed,12L)
  expect_identical(captured[[1]]$prior,prior)
  expect_identical(captured[[2]]$prior,prior)
  # An absent prior must stay NULL rather than being read from a nonexistent
  # fitted model. brms supplies its defaults when each repeat is fitted.
  template$setup$prior <- NULL
  captured <- list()
  mix(template,list(first,second))
  expect_null(captured[[1]]$prior)
})

test_that("brms formula calls save the same model settings before fitting", {
  skip_if_not_installed("brms")
  formula <- brms::bf(y~time+(1|id),sigma~time)
  prior <- brms::set_prior("normal(0, 2)",class="b")
  d <- data.frame(id=1,time=0,y=1,w=1)
  # Stop at the shared model-object method to examine the template made by a
  # brms formula call. The ordinary formula path is fitted in the tests above.
  testthat::local_mocked_bindings(mix.dipmix=function(object,data,replicate,variables,on_bad_hessian) {
    expect_identical(on_bad_hessian,c("omit","error"))
    expect_identical(data,list(d,d))
    expect_identical(replicate,"repeat_id")
    expect_identical(variables,"b_time")
    object
  },.package="dipmix")
  template <- mix(formula,list(d,d),id="id",time="time",weights="w",prior=prior,
    stan_backend="rstan",iter=800,replicate="repeat_id",variables="b_time")
  expect_s3_class(template,"dipmix_template")
  expect_identical(template$formula,formula)
  expect_identical(template$setup$prior,prior)
  expect_identical(template$setup$stan_backend,"rstan")
  expect_equal(template$setup$arguments$iter,800)
})
