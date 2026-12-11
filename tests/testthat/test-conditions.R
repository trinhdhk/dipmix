test_that("package errors and warnings use cli with practical instructions", {
  error <- tryCatch(dipmix:::dipmix_abort("A weight {literal} must be positive."),error=identity)
  expect_s3_class(error,"dipmix_error")
  expect_match(conditionMessage(error),"{literal}",fixed=TRUE)
  expect_match(conditionMessage(error),"Check the weighting columns",fixed=TRUE)
  warning <- NULL
  withCallingHandlers(dipmix:::dipmix_warn("A Hessian is not positive definite."),warning=function(w) {
    warning <<- w; invokeRestart("muffleWarning")
  })
  expect_s3_class(warning,"dipmix_warning")
  expect_match(conditionMessage(warning),"rescale predictors",fixed=TRUE)
  expect_error(dipmix:::dipmix_abort("Problem",hint="Supply complete data."),"Supply complete data")
  for(message in c("Bootstrap repeat failed","Install brms","Binomial trials invalid",
    "No posterior draws","Ordinal categories invalid","Measurement identifiers differ",
    "The brms subject ordering is unsupported","Unknown response family","re_formula is invalid",
    "The formula has redundant predictors","A data column is missing","seed must be integer",
    "normalise must be TRUE or FALSE","An unfamiliar calculation failed"))
    expect_true(nchar(dipmix:::.dipmix_condition_hint(message))>20)
})

test_that("mix omits failed fits and corrects variance using successful repeats", {
  d <- simulate_dipmix(40,4,seed=12); d$w <- 1/d$probability
  main <- dipme(y~time+(1|id),d,"id","time","w",backend="TMB")
  bad <- d; bad$y[1] <- NA_real_
  warnings <- character()
  pooled <- withCallingHandlers(mix(main,list(first=d,broken=bad,last=d)),warning=function(w) {
    expect_s3_class(w,"dipmix_warning")
    warnings <<- c(warnings,conditionMessage(w));invokeRestart("muffleWarning")
  })
  expect_length(warnings,1L)
  expect_match(warnings,"Bootstrap dataset 2 (broken) failed",fixed=TRUE)
  expect_identical(names(pooled$fits),c("first","last"))
  expect_identical(pooled$bootstrap$attempted,c("first","broken","last"))
  expect_identical(pooled$bootstrap$names,c("first","last"))
  expect_identical(pooled$bootstrap$failed$index,2L)
  expect_identical(pooled$bootstrap$failed$name,"broken")
  expect_match(pooled$bootstrap$failed$reason,"missing values|must be observed")
  expect_identical(pooled$pool$m,2L)
  expect_equal(pooled$pool,combine(pooled$fits,reference=main)$pool)
  expect_equal(dim(predict(pooled,data.frame(time=0:2),interval="confidence")),c(3L,3L))
  template <- dipme(y~time+(1|id),data.frame(),"id","time","w",backend="TMB")
  expect_warning(from_template <- mix(template,list(bad=bad,a=d,b=d)),"Bootstrap dataset 1")
  expect_null(from_template$reference)
  expect_equal(from_template$pool,combine(from_template$fits)$pool)
  # An unsuccessful last repeat must not remove a list position while fitting.
  expect_warning(last <- mix(main,list(a=d,b=d,bad=bad)),"Bootstrap dataset 3")
  expect_identical(names(last$fits),c("a","b"))
  expect_warning(expect_error(mix(main,list(good=d,bad=bad)),"Only 1 bootstrap fit succeeded"),
                 "Bootstrap dataset 2")
  all_warnings <- character()
  expect_error(withCallingHandlers(mix(main,list(a=bad,b=bad)),warning=function(w) {
    all_warnings <<- c(all_warnings,conditionMessage(w));invokeRestart("muffleWarning")
  }),"Only 0 bootstrap fits succeeded")
  expect_length(all_warnings,2L)
})

test_that("Bayesian bootstrap fits use the same failure handling", {
  d <- simulate_dipmix(40,4,seed=12);d$w <- 1/d$probability;d$fail <- FALSE
  main <- dipme(y~time+(1|id),d,"id","time","w",backend="TMB")
  main$backend <- "brms"
  set.seed(41)
  main$fit <- list(draws=cbind(b_Intercept=rnorm(100),b_time=rnorm(100)),prior=NULL)
  testthat::local_mocked_bindings(
    posterior_draws=function(object,...) object$fit$draws,
    dipme=function(...) {
      arguments <- list(...)
      if(isTRUE(arguments$data$fail[1L])) stop("The chain calculation failed.")
      main
    },.package="dipmix")
  bad <- d;bad$fail <- TRUE
  expect_warning(result <- mix(main,list(a=d,bad=bad,b=d)),"chain calculation failed")
  expect_identical(result$pool$m,2L)
  expect_equal(result$pool,combine(main,main,reference=main)$pool)
})

test_that("non-converged bootstrap fits are treated as failed fits", {
  d <- simulate_dipmix(40,4,seed=12);d$w <- 1/d$probability
  main <- dipme(y~time+(1|id),d,"id","time","w",backend="TMB")
  original <- dipme
  testthat::local_mocked_bindings(dipme=function(...) {
    arguments <- list(...)
    fit <- original(...)
    if(isTRUE(arguments$data$fail[1L])) fit$fit$opt$convergence <- 1L
    fit
  },.package="dipmix")
  d$fail <- FALSE;bad <- d;bad$fail <- TRUE
  expect_warning(result <- mix(main,list(d,bad,d)),"optimisation did not converge")
  expect_length(result$fits,2L)
  expect_identical(result$bootstrap$failed$index,2L)
})


test_that("formatted labels retain empty, missing and recycled entries", {
  expect_identical(sprintf_text("beta[%s]", integer(), .minimum = 1L), "beta[]")
  expect_identical(sprintf_text("%s:%s", integer(), character()), character())
  expect_identical(sprintf_text("%s:%s", 1:2, c("a", "é", NA)), c("1:a", "2:é", "1:NA"))
  expect_identical(sprintf_text(NULL, "c", c(2, 3), "%"), c("c2%", "c3%"))
  expect_identical(collapse_text(c(NA_character_, "é"), ", "), "NA, é")
  expect_identical(collapse_text(character(), ", "), "")
})
