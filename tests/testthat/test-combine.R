test_that("Rubin covariance and small-sample degrees of freedom match independent calculations", {
  Q <- list(c(a=1,b=2), c(a=3,b=5), c(a=2,b=8))
  U <- list(diag(c(2,4)), diag(c(3,6)), diag(c(4,8)))
  pool <- dipmix:::rubin_pool(Q,U)
  W <- diag(c(3,6))
  B <- cov(do.call(rbind,Q))
  expected <- W + 4/3*B
  expect_equal(unname(pool$estimate), c(2,5))
  expect_equal(unname(pool$total), unname(expected))
  expect_equal(pool$within, W)
  expect_equal(unname(pool$df), unname(2*(1+diag(W)/(4/3*diag(B)))^2))
  marginal <- dipmix:::rubin_pool(Q,lapply(U,diag))
  expect_equal(unname(marginal$total), unname(diag(expected)))
  expect_equal(dipmix:::rubin_variance_table(marginal), dipmix:::rubin_variance_table(pool))
  zero <- dipmix:::rubin_pool(rep(Q[1],3),U)
  expect_true(all(is.infinite(zero$df)))
  expect_equal(dipmix:::rubin_variance_table(zero)[,"Between"], c(a=0,b=0))
  expect_equal(dipmix:::rubin_variance_table(zero)[,"Finite.repeat"], c(a=0,b=0))
  expect_equal(dipmix:::rubin_table(zero)[,"Est.Error"], setNames(sqrt(c(3,6)),c("a","b")))
  expect_error(dipmix:::rubin_pool(list(c(NA),1),list(1,1)),"finite")
  expect_error(dipmix:::rubin_pool(list(1,1),list(-1,-1)),"non-negative")
})

test_that("TMB combined estimates, predictions and plots use corrected variances", {
  d <- simulate_dipmix(50,4,seed=271)
  a <- dipme(y~time+(1|id),d,"id","time",weights=rep(1,nrow(d)),backend="TMB")
  d$y <- d$y + .4 + .15*d$time
  b <- dipme(y~time+(1|id),d,"id","time",weights=rep(1,nrow(d)),backend="TMB")
  fit <- combine(a,b)
  expect_s3_class(fit,"dipmix_combined")
  weak <- b
  weak$fit$pdHess <- FALSE
  expect_error(combine(a, b, weak, on_bad_hessian = "error"),
    class = "dipmix_hessian_error")
  expect_error(combine(list(a, b, weak), on_bad_hessian = "error"),
    class = "dipmix_hessian_error")
  expect_warning(pooled <- combine(a, b, weak, on_bad_hessian = "omit"),
    "positive definite Hessian")
  expect_identical(pooled$omitted$index, 3L)

  expect_equal(coef(fit)[1:2], setNames((a$fit$coefficients[1:2]+b$fit$coefficients[1:2])/2,c("(Intercept)","time")))
  diff <- a$fit$coefficients-b$fit$coefficients
  expected <- (a$fit$vcov+b$fit$vcov)/2 + 1.5*tcrossprod(diff)/2
  expect_equal(unname(vcov(fit)),unname(expected))
  expect_equal(summary(fit)$total, vcov(fit))
  expect_equal(confint(fit),summary(fit)$coefficients[,c("Lower","Upper")])
  expect_equal(nrow(confint(fit,parm="time")),1L)
  # Reference-centred pooling reproduces fit_region: the original fit remains
  # the point estimate; it is not counted as a third bootstrap fit.
  anchored <- combine(a,b,reference=a)
  expect_equal(coef(anchored),dipmix:::fit_pooling_moments(a)$estimate)
  expected_reference <- (a$fit$vcov+b$fit$vcov)/2 + 1.5*tcrossprod(diff)
  expect_equal(unname(vcov(anchored)),unname(expected_reference))
  expect_equal(anchored$pool$m,2L)
  expect_equal(anchored$pooling,"parametric_bootstrap_rubin")
  reference_predictions <- predict(anchored,data.frame(time=0:3),interval="confidence")
  expect_equal(reference_predictions[,"fit"],predict(a,data.frame(time=0:3)))
  X_reference <- cbind(1,0:3)
  expect_equal(unname(attr(reference_predictions,"rubin")$total),
               diag(X_reference%*%expected_reference[1:2,1:2]%*%t(X_reference)),tolerance=1e-7)
  expect_error(combine(a,b,reference=fit),"original fitted")
  expect_error(combine(a,b,reference=1),"original fitted")
  expect_output(print(fit),"Rubin")
  expect_output(print(summary(fit)),"2 fits")
  nd <- data.frame(time=0:3)
  pr <- predict(fit,nd,interval="confidence")
  X <- cbind(1,nd$time)
  expect_equal(pr[,"fit"], as.vector(X%*%coef(fit)[1:2]))
  pool <- attr(pr,"rubin")
  expect_equal(unname(pool$total),diag(X%*%expected[1:2,1:2]%*%t(X)),tolerance=1e-7)
  limits <- qt(.975,pool$df)*sqrt(pool$total)
  expect_equal(pr[,"lower"],pr[,"fit"]-limits)
  expect_equal(as.numeric(predict(fit,nd)),pr[,"fit"])
  expect_length(predict(fit),nrow(d))
  expect_s3_class(combine(list(a,b)),"dipmix_combined")
  subset <- combine(a,b,variables="time")
  expect_equal(names(coef(subset)),"time")
  expect_equal(dim(vcov(subset)),c(1L,1L))
  expect_equal(predict(subset,nd)[1],predict(fit,nd)[1])
  if (requireNamespace("ggplot2",quietly=TRUE)) {
    curve <- plot(fit,nd)
    expect_s3_class(curve,"ggplot")
    expect_equal(curve$data$lower,pr[,"lower"])
    expect_s3_class(plot(fit, newdata = nd),"ggplot")
    expect_equal(conditional_effects(fit, newdata = nd, plot = FALSE),
      plot(fit, newdata = nd)$data)
  }
  expect_error(predict(fit,nd,re_formula=NULL),"require")
  expect_error(predict(fit,nd,other=1),"further")
  expect_error(summary(fit,other=1),"further")
  expect_error(posterior_draws(fit),"Store TMB draws")
  expect_error(combine(list(a)),"at least two")
  expect_error(combine(fit,a),"cannot be combined")
  expect_error(combine(list(a,b),a),"all fits")
  expect_error(combine(a,b,variables="missing"),"distinct")
  different <- b; different$family <- poisson()
  expect_error(combine(a,different),"same backend")
  different <- b; different$formula <- y~1+(1|id)
  expect_error(combine(a,different),"same backend")
  different <- b; different$data$time <- different$data$time+.1
  expect_error(predict(combine(a,different)),"common newdata")
})

test_that("positive and bounded TMB predictions pool on valid scales", {
  set.seed(721)
  d <- data.frame(id=rep(1:60,each=4),time=rep(0:3,60))
  effect <- rnorm(60,sd=.5)
  d$y <- rpois(nrow(d),exp(.2+.1*d$time+effect[d$id]))
  a <- dipme(y~time+(1|id),d,"id","time",weights=rep(1,nrow(d)),backend="TMB",family=poisson())
  b <- a; b$fit$coefficients[1] <- b$fit$coefficients[1]+.6
  fit <- combine(a,b)
  nd <- data.frame(time=0:3)
  pr <- predict(fit,nd,interval="confidence")
  expect_equal(pr[,"fit"],sqrt(predict(a,nd)*predict(b,nd)))
  expect_true(all(pr>0))
  expect_equal(as.numeric(predict(fit,nd,type="link")),log(pr[,"fit"]))
  d$y <- rbinom(nrow(d),5,plogis(-.3+.2*d$time+effect[d$id]))
  d$n <- 5
  a <- dipme(y~time+(1|id),d,"id","time",weights=rep(1,nrow(d)),backend="TMB",family=binomial(),trials="n")
  b <- a; b$fit$coefficients[1] <- b$fit$coefficients[1]+.8
  nd$n <- c(2,4,6,8)
  pr <- predict(combine(a,b),nd,interval="confidence")
  expect_true(all(pr>0 & pr<nd$n))
  eta <- (predict(a,nd,type="link")+predict(b,nd,type="link"))/2
  expect_equal(pr[,"fit"],nd$n*plogis(eta))
  # Trial vectors supplied at fitting must also work without a new grid.
  a$trial_source <- b$trial_source <- NULL
  a$trial_argument <- b$trial_argument <- TRUE
  pooled <- combine(a,b)
  expect_length(predict(pooled),nrow(d))
  expect_equal(as.numeric(predict(pooled)),5*plogis(as.numeric(predict(pooled,type="link"))))
  if (requireNamespace("ggplot2",quietly=TRUE)) expect_s3_class(plot(pooled),"ggplot")
  b$trial_values <- b$trial_values+1
  expect_error(predict(combine(a,b)),"common newdata")
})

test_that("Bayesian pooling separates mixture draws from Rubin moments", {
  # Known finite posterior samples make the check independent of MCMC error.
  # The second fit has more draws but must not receive more weight in inference.
  d <- data.frame(y=0,time=0,id="1")
  a <- structure(list(backend="brms",formula=y~time+(1|id),family=gaussian(),
                     id="id",time="time",data=d,weights=list(order=1),
                     trial_values=1,trial_argument=FALSE,
                     fit=list(draws=cbind(b_Intercept=c(-1,0,1,2),sigma=c(1,2,1,2)))),class="dipmix")
  b <- a; b$fit$draws <- cbind(b_Intercept=seq(1,4,length.out=8),sigma=rep(c(1,2),4))
  testthat::local_mocked_bindings(
    posterior_draws.dipmix=function(object,...) object$fit$draws,
    posterior_epred.dipmix=function(object,newdata=NULL,...) {
      outer(object$fit$draws[,"b_Intercept"],rep(1,nrow(newdata)))
    },
    posterior_linpred.dipmix=function(object,transform=FALSE,newdata=NULL,...) {
      outer(object$fit$draws[,"b_Intercept"],rep(1,nrow(newdata)))
    },
    posterior_predict.dipmix=function(object,newdata=NULL,...) {
      outer(object$fit$draws[,"b_Intercept"]+1,rep(1,nrow(newdata)))
    }, .package="dipmix")
  fit <- combine(a,b)
  expected <- dipmix:::rubin_pool(list(colMeans(a$fit$draws),colMeans(b$fit$draws)),
                                list(cov(a$fit$draws),cov(b$fit$draws)))
  expect_equal(fit$pool,expected)
  anchored <- combine(a,b,reference=a)
  anchored_expected <- dipmix:::rubin_pool(list(colMeans(a$fit$draws),colMeans(b$fit$draws)),
    list(cov(a$fit$draws),cov(b$fit$draws)),reference=colMeans(a$fit$draws))
  expect_equal(anchored$pool,anchored_expected)
  expect_equal(anchored$within, anchored_expected$within)
  expect_equal(anchored$between, anchored_expected$between)
  expect_equal(anchored$variance[,"Within"], diag(anchored_expected$within))
  expect_equal(anchored$variance[,"Between"], diag(anchored_expected$between))
  expect_equal(anchored$variance[,"Finite.repeat"], diag(anchored_expected$between)/2)
  expect_equal(summary(anchored)$variance, anchored$variance)
  expect_output(print(anchored), "Variance components")
  expect_equal(attr(posterior_draws(anchored),"rubin"),anchored_expected)
  expect_equal(posterior_summary(anchored)[,"Estimate"],colMeans(a$fit$draws))
  nd_reference <- data.frame(time=0:2,id="1")
  anchored_predictions <- predict(anchored,nd_reference,interval="confidence")
  expect_equal(anchored_predictions[,"fit"],rep(mean(a$fit$draws[,1]),3))
  expect_equal(attr(anchored_predictions,"rubin")$total,rep(anchored_expected$total[1,1],3))
  expect_equal(attr(posterior_epred(anchored,nd_reference),"rubin")$total,
               rep(anchored_expected$total[1,1],3))
  expect_equal(attr(posterior_linpred(anchored,newdata=nd_reference),"rubin")$estimate,
               rep(mean(a$fit$draws[,1]),3))
  expect_null(attr(posterior_predict(anchored,nd_reference),"rubin"))
  expect_error(combine(a,b,variables="b_Intercept",reference=structure(
    modifyList(a,list(fit=list(draws=matrix(1:4,ncol=1,dimnames=list(NULL,"sigma"))))),
    class="dipmix")),"distinct")
  mixed <- posterior_draws(fit)
  expect_equal(nrow(mixed),8L)
  expect_equal(as.numeric(mixed[1:4,1]),a$fit$draws[,1])
  expect_equal(as.numeric(mixed[5:8,1]),b$fit$draws[c(1,3,6,8),1])
  expect_equal(attr(mixed,"rubin"),expected)
  tab <- posterior_summary(fit)
  expect_equal(tab[,"Est.Error"],sqrt(diag(expected$total)))
  expect_equal(unname(tab[,"Q2.5"]),unname(expected$estimate-qt(.975,expected$df)*sqrt(diag(expected$total))))
  expect_equal(nrow(posterior_summary(fit,variables="sigma")),1L)
  expect_equal(ncol(posterior_draws(fit,variables="sigma")),1L)
  nd <- data.frame(time=0:2,id="1")
  p <- predict(fit,nd,interval="confidence")
  expect_equal(p[,"fit"],rep(mean(c(mean(a$fit$draws[,1]),mean(b$fit$draws[,1]))),3))
  expect_equal(attr(p,"rubin")$total,rep(expected$total[1,1],3))
  ep <- posterior_epred(fit,nd)
  expect_equal(dim(ep),c(8L,3L))
  expect_equal(attr(ep,"rubin")$total,rep(expected$total[1,1],3))
  expect_equal(dim(posterior_linpred(fit,newdata=nd)),c(8L,3L))
  pp <- posterior_predict(fit,nd)
  expect_null(attr(pp,"rubin"))
  expect_equal(pp[1:4,1],a$fit$draws[,1]+1)
  expect_error(posterior_draws(fit,variables="missing"),"distinct")
  expect_error(posterior_draws(fit,other=1),"variables")
  expect_error(posterior_summary(fit,variables="missing"),"distinct")
  expect_error(posterior_summary(fit,probs=c(.1,.8)),"symmetric")
  expect_error(posterior_summary(fit,robust=TRUE),"means")
  wrong <- b; colnames(wrong$fit$draws)[1] <- "b_other"
  expect_error(combine(a,wrong),"same parameters")
  centred <- a
  centred$fit$draws <- cbind(centred$fit$draws,Intercept=1:4)
  expect_false("Intercept" %in% names(coef(combine(centred,centred))))
  short <- a; short$fit$draws <- short$fit$draws[1,,drop=FALSE]
  expect_error(combine(a,short),"at least two")
})

test_that("category arrays and Bayesian transformed variances preserve their meaning", {
  a <- array(c(.2,.4,.6,.8,.8,.6,.4,.2),c(4,1,2),dimnames=list(NULL,NULL,c("no","yes")))
  b <- a*.5; b[,,2] <- 1-b[,,1]
  mixed <- dipmix:::mix_posterior_draws(list(a,b))
  expect_equal(dim(mixed),c(8L,1L,2L))
  expect_equal(dimnames(mixed)[[3]],c("no","yes"))
  expect_equal(rowSums(matrix(mixed,ncol=2)),rep(1,8))
  wrong <- b; dimnames(wrong)[[3]] <- c("yes","no")
  expect_error(dipmix:::mix_posterior_draws(list(a,wrong)),"same observations")
  object <- list(family=list(family="categorical",link="logit"))
  m <- dipmix:::bayesian_prediction_moments(a,object,data.frame(),"response")
  expect_equal(sum(m$estimate),1)
  expect_equal(m$inverse(c(-1,2)),c(0,1))
  object$family <- binomial()
  data <- data.frame(time=0); attr(data,"dipmix_trials") <- 2
  m <- dipmix:::bayesian_prediction_moments(matrix(c(.2,.4,.6,.8),ncol=1),object,data,"response")
  expect_equal(m$estimate,qlogis(.25))
  expect_equal(m$variance,var(c(.2,.4,.6,.8))/(2*.25*.75)^2)
  expect_equal(m$inverse(m$estimate),.5)
  object$family <- poisson()
  m <- dipmix:::bayesian_prediction_moments(matrix(1:4,ncol=1),object,data,"response")
  expect_equal(m$estimate,log(2.5))
  expect_equal(m$variance,var(1:4)/2.5^2)
  expect_error(dipmix:::bayesian_prediction_moments(matrix(-1:-4,ncol=1),object,data,"response"),"positive")
  object$family <- binomial()
  expect_error(dipmix:::bayesian_prediction_moments(matrix(0,nrow=3,ncol=1),object,data,"response"),"strictly")
})

test_that("combined category predictions and plots retain corrected marginal intervals", {
  d <- data.frame(y=factor("a",levels=c("a","b")),time=0,id="1")
  a <- structure(list(backend="brms",formula=y~time+(1|id),
    family=list(family="categorical",link="logit"),id="id",time="time",
    data=d,weights=list(order=1),trial_values=1,trial_argument=FALSE,
    fit=list(draws=matrix(1:4,ncol=1,dimnames=list(NULL,"b_mub_Intercept")),
             probabilities=c(.2,.3,.4,.5))),class="dipmix")
  b <- a; b$fit$probabilities <- c(.3,.4,.5,.6)
  testthat::local_mocked_bindings(
    posterior_draws.dipmix=function(object,...) object$fit$draws,
    posterior_epred.dipmix=function(object,newdata=NULL,...) {
      first <- outer(object$fit$probabilities,rep(1,nrow(newdata)))
      array(c(first,1-first),c(4,nrow(newdata),2),
            dimnames=list(NULL,NULL,c("a","b")))
    },.package="dipmix")
  fit <- combine(a,b)
  nd <- data.frame(time=0:2,id="1")
  pr <- predict(fit,nd,interval="confidence")
  expect_equal(dim(pr),c(3L,2L,3L))
  expect_equal(rowSums(pr[,,"fit"]),rep(1,3))
  expect_equal(pr[,"a","fit"],rep(.4,3))
  expect_true(all(pr>=0 & pr<=1))
  expect_equal(dim(predict(fit,nd)),c(3L,2L))
  expect_equal(dim(posterior_epred(fit,nd)),c(8L,3L,2L))
  if (requireNamespace("ggplot2",quietly=TRUE)) {
    curve <- plot(fit,nd,category="a")
    expect_equal(curve$data$lower,pr[,"a","lower"])
    expect_error(plot(fit,nd),"Choose a category")
  }
  # A brms formula can also describe auxiliary predictors. The same grid
  # selection works without requiring the response to agree between fits.
  a$formula <- structure(list(formula=y~time+(1|id),pforms=list()),class="brmsformula")
  b$formula <- a$formula
  expect_equal(dim(predict(combine(a,b))),c(1L,2L))
})
