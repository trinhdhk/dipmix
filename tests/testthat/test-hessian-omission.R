test_that("pooling omits invalid TMB Hessians unless errors are chosen", {
  d <- simulate_dipmix(40,4,seed=12);d$w <- 1/d$probability
  fit <- dipme(y~time+(1|id),d,"id","time","w",backend="TMB")
  bad <- fit;bad$fit$pdHess <- FALSE;bad$fit$vcov[,] <- NA_real_
  expect_warning(pooled <- combine(list(first=fit,bad=bad,last=fit)),"Bootstrap fit 2.*Hessian")
  expect_identical(names(pooled$fits),c("first","last"))
  expect_identical(pooled$pool$m,2L)
  expect_equal(pooled$pool,combine(fit,fit)$pool)
  expect_identical(pooled$omitted$index,2L)
  expect_identical(pooled$omitted$name,"bad")
  expect_equal(predict(pooled,data.frame(time=0:2)),predict(combine(fit,fit),data.frame(time=0:2)))
  expect_error(combine(fit,bad,fit,on_bad_hessian="error"),class="dipmix_hessian_error")
  expect_warning(expect_error(combine(fit,bad),"At least two TMB fits"),"positive definite Hessian")
  expect_warning(expect_null(dipmix:::fit_pooling_moments(bad)),"positive definite Hessian")
  expect_error(dipmix:::fit_pooling_moments(bad,on_bad_hessian="error"),class="dipmix_hessian_error")
  expect_warning(unanchored <- combine(fit,fit,reference=bad),"reference fit")
  expect_null(unanchored$reference)
  expect_equal(unanchored$pool,combine(fit,fit)$pool)
  expect_identical(unanchored$omitted$role,"reference")
  expect_error(combine(fit,fit,reference=bad,on_bad_hessian="error"),class="dipmix_hessian_error")
})

test_that("mix can omit the main fit and invalid bootstrap Hessians", {
  d <- simulate_dipmix(40,4,seed=12);d$w <- 1/d$probability;d$bad <- FALSE
  fit <- dipme(y~time+(1|id),d,"id","time","w",backend="TMB")
  bad_main <- fit;bad_main$fit$pdHess <- FALSE;bad_main$fit$vcov[,] <- NA_real_
  expect_warning(pooled <- mix(bad_main,list(d,d)),"main fit.*positive definite Hessian")
  expect_null(pooled$reference)
  expect_equal(pooled$pool,combine(pooled$fits)$pool)
  expect_identical(pooled$omitted$name,"main")
  expect_error(mix(bad_main,list(d,d),on_bad_hessian="error"),class="dipmix_hessian_error")
  original <- dipme
  testthat::local_mocked_bindings(dipme=function(...) {
    arguments <- list(...);result <- original(...)
    if(isTRUE(arguments$data$bad[1])) {
      result$fit$pdHess <- FALSE
      result$fit$opt$convergence <- 1L
    }
    result
  },.package="dipmix")
  bad <- d;bad$bad <- TRUE
  expect_warning(boot <- mix(fit,list(d,bad,d)),"positive definite Hessian")
  expect_length(boot$fits,2L)
  expect_identical(boot$bootstrap$failed$index,2L)
  expect_error(mix(fit,list(d,bad,d),on_bad_hessian="error"),class="dipmix_hessian_error")
  expect_warning(formula_fit <- mix(y~time+(1|id),list(d,bad,d),"id","time",weights="w",backend="TMB"),"positive definite Hessian")
  expect_length(formula_fit$fits,2L)
  expect_error(mix(y~time+(1|id),list(d,bad,d),"id","time",weights="w",backend="TMB",
    on_bad_hessian="error"),class="dipmix_hessian_error")
})
