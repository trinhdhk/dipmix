test_that("mix refits weight columns and automatically uses the main fit", {
  d <- simulate_dipmix(50,4,seed=961)
  d$w <- 1/d$probability
  main <- dipme(y~time+(1|id),d,"id","time",weights="w",backend="TMB",
                 control=list(iter.max=1100,eval.max=1600))
  a <- b <- d
  a$w <- d$w*exp(.06*d$time)
  b$w <- d$w*exp(-.06*d$time)
  b <- b[rev(seq_len(nrow(b))),]
  datasets <- list(first=a,second=b)
  pooled <- mix(main,datasets)
  expected <- combine(lapply(datasets,function(d)
    dipme(y~time+(1|id),d,"id","time",weights="w",backend="TMB",
             control=list(iter.max=1100,eval.max=1600))),reference=main)
  expect_s3_class(pooled,"dipmix_combined")
  expect_s3_class(pooled,"dipmix")
  expect_equal(pooled$pool,expected$pool)
  # Independently calculate both components using only the two refits. Their
  # deviations are about the main estimate, with denominator m-1 = 1 here.
  q0 <- dipmix:::fit_pooling_moments(main)$estimate
  qa <- dipmix:::fit_pooling_moments(pooled$fits[[1]])
  qb <- dipmix:::fit_pooling_moments(pooled$fits[[2]])
  within <- (qa$covariance + qb$covariance)/2
  between <- tcrossprod(qa$estimate-q0) + tcrossprod(qb$estimate-q0)
  dimnames(between) <- list(names(q0), names(q0))
  total <- within + 1.5*between
  expect_equal(pooled$within, within)
  expect_equal(pooled$between, between)
  expect_equal(pooled$total, total)
  expect_equal(rownames(pooled$variance), names(q0))
  expect_equal(colnames(pooled$variance), c("Within","Between","Finite.repeat","Total"))
  expect_equal(pooled$variance[,"Within"], diag(within))
  expect_equal(pooled$variance[,"Between"], diag(between))
  expect_equal(pooled$variance[,"Finite.repeat"], diag(between)/2)
  expect_equal(pooled$variance[,"Total"], diag(total))
  expect_equal(pooled$variance[,"Total"], pooled$variance[,"Within"] +
    pooled$variance[,"Between"] + pooled$variance[,"Finite.repeat"])
  expect_equal(summary(pooled)$variance, pooled$variance)
  expect_equal(summary(pooled)$coefficients[,"Est.Error"]^2, pooled$variance[,"Total"])
  expect_output(print(pooled),"Variance components")
  # Objects and summaries saved before the new report are still supported.
  older <- pooled; older$variance <- older$within <- older$between <- older$total <- NULL
  expect_equal(summary(older)$variance, pooled$variance)
  older_summary <- summary(pooled); older_summary$variance <- NULL
  expect_output(print(older_summary), "Finite.repeat")
  expect_identical(pooled$reference,main)
  expect_identical(names(pooled$fits),c("first","second"))
  expect_equal(pooled$bootstrap$columns$weights,"w")
  expect_equal(coef(pooled),dipmix:::fit_pooling_moments(main)$estimate)
  expect_equal(pooled$fits[[2]]$weights$observation_raw,dipmix_weights(b,"id","time","w")$observation_raw)
  for (repeat_fit in pooled$fits) {
    mean_subject_weight <- mean(repeat_fit$weights$subject_raw)
    expect_equal(repeat_fit$specification$data$obs_weight,repeat_fit$weights$observation_raw/mean_subject_weight)
    expect_equal(repeat_fit$specification$data$subject_weight,repeat_fit$weights$subject_raw/mean_subject_weight)
    expect_equal(repeat_fit$weights$normalisation,mean_subject_weight)
  }
  expect_identical(pooled$fits[[1]]$setup$arguments,main$setup$arguments)
  nd <- data.frame(time=0:3)
  expect_equal(predict(pooled,nd,interval="confidence"),predict(expected,nd,interval="confidence"))
  expect_output(print(pooled),"main fit")
  expect_equal(as.numeric(predict(pooled)),predict(main))
  expect_equal(predict(pooled,interval="confidence")[,"fit"],predict(main))
  if (requireNamespace("ggplot2",quietly=TRUE)) expect_s3_class(plot(pooled,nd),"ggplot")
  small <- mix(main,datasets,variables="time",
                     control=list(iter.max=1200,eval.max=1700))
  expect_equal(names(coef(small)),"time")
  expect_equal(dim(small$variance), c(1L,4L))
  expect_equal(rownames(small$variance), "time")
  expect_equal(small$fits[[1]]$setup$arguments$control$iter.max,1200)
  expect_true(is.finite(summary(small)$coefficients[1,"df"]))
  # A stacked frame gives the same calculation, preserving repeat appearance.
  a$repeat_id <- "b"; b$repeat_id <- "a"
  stacked <- mix(main,rbind(a,b),replicate="repeat_id")
  expect_equal(stacked$pool,pooled$pool)
  expect_equal(names(stacked$fits),c("b","a"))
  expect_equal(stacked$bootstrap$replicate,"repeat_id")
  expect_error(mix(pooled,datasets),"original fitted")
  expect_error(mix(1,datasets),"original fitted")
  saved_data <- list(pooled$fits[[1]]$data,pooled$fits[[2]]$data)
  expect_equal(mix(main,saved_data)$pool,pooled$pool)
  expect_error(mix(main,list(a)),"at least two")
  expect_error(mix(main,datasets,replicate="repeat_id"),"only with stacked")
  expect_error(mix(main,a),"Supply replicate")
  expect_error(mix(main,rbind(a,b),replicate="missing"),"observed repeat")
  a$repeat_id[1] <- NA
  expect_error(mix(main,rbind(a,b),replicate="repeat_id"),"observed repeat")
  expect_error(mix(main,datasets,variables="missing"),"distinct")
  expect_error(mix(main,datasets,family=poisson()),"main model")
  expect_error(mix(main,datasets,42),"single column")
  expect_error(mix(main,datasets,iter=1,iter=2),"distinct names")
})

test_that("bootstrap weight choices inherit probabilities or use supplied columns", {
  d <- simulate_dipmix(35,4,seed=412)
  d$r <- .9
  main <- dipme(y~time+(1|id),d,"id","time",probability="probability",numerator="r",backend="TMB")
  a <- b <- d
  a$probability <- d$probability^.9
  b$probability <- d$probability^1.1
  fits <- mix(main,list(a,b))
  expect_equal(fits$fits[[1]]$weights$observation_raw,
    dipmix_weights(a,"id","time",probability="probability",numerator="r")$observation_raw)
  a$w <- 1/a$probability; b$w <- 1/b$probability
  weighted <- mix(main,list(a,b),weights="w")
  expect_null(weighted$bootstrap$columns$probability)
  expect_null(weighted$bootstrap$columns$numerator)
  expect_equal(weighted$fits[[1]]$weights$observation_raw,a$w[weighted$fits[[1]]$weights$order])
  a$s <- b$s <- 2
  main <- dipme(y~time+(1|id),d,"id","time",probability="probability",backend="TMB")
  subject <- mix(main,list(a,b),weights="w",subject_weights="s")
  expect_equal(subject$fits[[1]]$weights$subject_raw,rep(2,length(subject$fits[[1]]$weights$labels)))
  main$data$s <- 2
  main$setup$subject_weights <- "s"
  inherited <- mix(main,list(a,b),weights="w")
  expect_equal(inherited$pool,subject$pool)
  first_visit <- mix(main,list(a,b),weights="w",subject_weights=NULL)
  expect_null(first_visit$bootstrap$columns$subject_weights)
  expect_error(mix(main,list(a,b),weights="w",probability="probability"),"not both")
  expect_error(mix(main,list(a,b),weights=rep(1,nrow(a))),"column name")
  bad <- b; bad$w[1] <- 0
  expect_error(mix(main,list(a,bad),weights="w"),"Bootstrap dataset 2.*positive")
  expect_error(mix(main,list(a,b),weights="missing"),"Bootstrap dataset 1.*not found")
  # Check all repeats before attempting a fit, including the second dataset.
  testthat::local_mocked_bindings(dipme=function(...) stop("a fit was attempted"),.package="dipmix")
  expect_error(mix(main,list(a,bad),weights="w"),"Bootstrap dataset 2.*positive")
  expect_error(suppressWarnings(mix(main,list(a,b),weights="w")),"at least two successful")
})

test_that("binomial refits preserve trial columns, formulas and shuffled trial vectors", {
  set.seed(218)
  d <- data.frame(id=rep(1:60,each=4),time=rep(0:3,60),w=1,n=rep(3:6,60))
  d$y <- rbinom(nrow(d),d$n,plogis(-.4+.2*d$time+rnorm(60,sd=.5)[d$id]))
  a <- b <- d
  a$w <- exp(.03*d$time); b$w <- exp(-.03*d$time)
  b <- b[rev(seq_len(nrow(b))),]
  main <- dipme(y~time+(1|id),d,"id","time","w",backend="TMB",family=binomial(),trials="n")
  column <- mix(main,list(a,b))
  expect_equal(column$fits[[2]]$design$trials,b$n[column$fits[[2]]$weights$order])
  vector_main <- dipme(y~time+(1|id),d,"id","time","w",backend="TMB",family=binomial(),trials=d$n)
  vector <- mix(vector_main,list(a,b))
  expect_equal(vector$pool,column$pool)
  formula_main <- dipme(y|trials(n)~time+(1|id),d,"id","time","w",backend="TMB",family=binomial())
  formula <- mix(formula_main,list(a,b))
  expect_equal(formula$pool,column$pool)
  expect_error(mix(formula_main,list(a,b),trials="n"),"formula supplies trials")
  bad <- b; bad$n[1] <- 1.5
  expect_error(mix(main,list(a,bad)),"Bootstrap dataset 2.*integers")
  new <- a; new$id[1] <- 1000
  expect_error(mix(vector_main,list(new,b)),"visits absent")
  a$trials_new <- a$n; b$trials_new <- b$n
  expect_equal(mix(vector_main,list(a,b),trials="trials_new")$pool,column$pool)
  # The binomial family with default single trials can also accept a supplied
  # count column for refits; this exercises trial checking before any fit.
  default_main <- main; default_main$trial_argument <- FALSE; default_main$trial_source <- NULL
  expect_error(mix(default_main,list(a,bad),trials="n"),"integers")
})

test_that("old fits retain literal column setup without evaluating their original call", {
  d <- simulate_dipmix(30,4,seed=871); d$w <- 1/d$probability
  main <- dipme(y~time+(1|id),d,"id","time",weights="w",backend="TMB")
  old <- main; old$setup <- NULL
  a <- b <- d; a$w <- d$w*exp(.02*d$time); b$w <- d$w*exp(-.02*d$time)
  expect_equal(mix(old,list(a,b))$pool,mix(main,list(a,b))$pool)
  numeric_main <- dipme(y~time+(1|id),d,"id","time",weights=d$w,backend="TMB")
  expect_error(mix(numeric_main,list(a,b)),"single column")
  expect_s3_class(mix(numeric_main,list(a,b),weights="w"),"dipmix_combined")
  old$call$weights <- NULL
  expect_error(mix(old,list(a,b)),"Supply weights")
})

test_that("Bayesian refits inherit fitted priors and advance a base seed", {
  # Known samples isolate the refitting choices from MCMC error. Actual Stan
  # refits are also checked by the optional sampled brms test.
  d <- data.frame(id=c("1","1"),time=0:1,y=c(1,2),w=c(1,2))
  prior <- data.frame(prior="normal(0, 3)",class="b")
  main <- structure(list(backend="brms",formula=y~time+(1|id),family=gaussian(),id="id",time="time",
    fit=list(prior=prior,draws=cbind(b_Intercept=1:4)),data=d,weights=list(order=1:2),
    trial_argument=FALSE,trial_values=c(1,1),setup=list(weights="w",prior=NULL,
      stan_backend="cmdstanr",arguments=list(seed=0,iter=800))),class="dipmix")
  captured <- list()
  broken <- FALSE
  testthat::local_mocked_bindings(
    posterior_draws.dipmix=function(object,...) object$fit$draws,
    dipme=function(formula,data,id,time,backend,family,prior,stan_backend,trials,weights,
                      subject_weights,probability,numerator,...) {
      args <- list(...)
      captured[[length(captured)+1]] <<- c(list(prior=prior,stan_backend=stan_backend),args)
      f <- main
      f$data <- data
      f$fit$draws <- main$fit$draws + mean(data[[weights]])/10
      if (broken) f$fit$draws[1,1] <- NA_real_
      f
    },.package="dipmix")
  result <- mix(main,list(d,d),iter=900)
  expect_equal(captured[[1]]$seed,0L)
  expect_equal(captured[[2]]$seed,1L)
  expect_equal(captured[[1]]$iter,900)
  expect_identical(captured[[1]]$prior,prior)
  expect_equal(coef(result),c(b_Intercept=2.5))
  expect_error(mix(main,list(d,d),seed=-1),"non-negative integer")
  expect_error(mix(main,list(d,d),seed=1.5),"non-negative integer")
  captured <- list()
  expect_s3_class(mix(main,list(d,d),seed=NA_integer_),"dipmix_combined")
  expect_true(is.na(captured[[1]]$seed))
  # Saved settings are optional for older fits; only the generated weight
  # Stan additions are discarded when reconstructing their fitting arguments.
  old <- main; old$setup <- NULL
  old$call <- quote(dipme(y~time+(1|id),d,"id","time",weights="w"))
  old$specification <- list(arguments=list(formula=main$formula,data=d,family=gaussian(),
    backend="rstan",prior=prior,stanvars="generated weights",iter=800))
  captured <- list()
  expect_s3_class(mix(old,list(d,d)),"dipmix_combined")
  expect_equal(captured[[1]]$stan_backend,"rstan")
  expect_equal(captured[[1]]$iter,800)
  invalid <- main; invalid$fit$draws[1,1] <- NA_real_
  expect_error(mix(invalid,list(d,d)),"main fit must have finite")
  broken <- TRUE
  expect_error(suppressWarnings(mix(main,list(d,d))),"at least two successful")
})

test_that("fits and bootstrap refits retain repeated times for separate methods", {
  set.seed(714)
  d <- expand.grid(method=factor(c("A","B")),time=0:3,id=1:60)
  b <- rnorm(60,sd=.7)
  d$y <- 1+.2*d$time+.35*(d$method=="B")+b[d$id]+rnorm(nrow(d),sd=.5)
  d$w <- 1
  main <- dipme(y~time+method+(1|id),d,"id","time","w",backend="TMB")
  expect_true(main$fit$pdHess)
  expect_equal(nrow(main$data),480L)
  expect_equal(length(main$weights$labels),60L)
  expect_equal(main$weights$normalisation,1)
  expect_equal(rownames(summary(main)$model$fixed),c("(Intercept)","time","methodB"))
  nd <- data.frame(time=c(1,1),method=factor(c("A","B"),levels=c("A","B")))
  p <- predict(main,nd)
  expect_equal(unname(p[2]-p[1]),unname(main$fit$coefficients[3]))
  first <- second <- d
  first$w <- exp(.02*d$time); second$w <- exp(-.02*d$time)
  second <- second[rev(seq_len(nrow(second))),]
  pooled <- mix(main,list(first,second))
  expect_equal(vapply(pooled$fits,function(f) nrow(f$data),integer(1)),c("1"=480L,"2"=480L))
  expect_equal(as.numeric(predict(pooled)),predict(main))
  expect_equal(predict(pooled,nd,interval="confidence")[,"fit"],p)
})

test_that("tied methods never silently share unequal binomial trial vectors", {
  d <- data.frame(id=c(1,1,2,2),time=c(0,0,0,0),method=c("A","B","A","B"),n=c(3,5,4,6))
  object <- list(id="id",time="time",data=d,trial_argument=TRUE,
                 trial_source=NULL,trial_values=d$n)
  expect_error(dipmix:::bootstrap_trials(object,d[4:1,]),"Trial counts differ.*trials column")
  expect_equal(dipmix:::bootstrap_trials(object,d[4:1,],"n"),"n")
  object$trial_values <- c(3,3,4,4)
  expect_equal(dipmix:::bootstrap_trials(object,d[4:1,]),c(4,4,3,3))
})
