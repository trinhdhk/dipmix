#' Simulate responses for comparisons of the additional families
#' @param family Response family name.
#' @param n Number of subjects.
#' @return A repeated-measurement data frame with observation weights.
extension_data <- function(family,n=150L) {
  set.seed(851)
  d <- data.frame(id=rep(seq_len(n),each=5),time=rep(seq(-1,1,length.out=5),n),w=1,trials=8)
  b <- rnorm(n,sd=.7)[d$id]; eta <- .2+.5*d$time+b
  if (family=="skew_normal") {
    d$y <- eta+abs(rnorm(nrow(d)))+rnorm(nrow(d),sd=.3)
  } else if (family %in% c("cumulative","sratio","cratio","acat")) {
    d$y <- ordered(cut(eta+rlogis(nrow(d)),c(-Inf,-.5,.8,Inf),labels=FALSE))
  } else if (family=="categorical") {
    e <- cbind(0,.5+.4*d$time+b,-.3-.7*d$time+rnorm(n,0,.6)[d$id])
    p <- exp(e)/rowSums(exp(e))
    d$y <- factor(vapply(seq_len(nrow(d)),function(i) sample(1:3,1,prob=p[i,]),integer(1)))
  } else {
    p <- if(family=="zero_inflated_binomial") plogis(eta) else
      rbeta(nrow(d),plogis(eta)*6,(1-plogis(eta))*6)
    d$y <- rbinom(nrow(d),8,p)
    if(grepl("zero",family)) d$y[runif(nrow(d))<.2] <- 0
  }
  d
}

test_that("ordinal category probabilities match the brms definitions", {
  skip_if_not_installed("brms")
  eta <- c(-1.2,.2,1.5); thresholds <- c(-.7,.8)
  for (family in c("cumulative","sratio","cratio","acat")) for(link in c("logit","probit","cloglog","cauchit")) {
    code <- match(family,c("cumulative","sratio","cratio","acat"))+19L
    link_code <- match(link,c("identity","log","logit","probit","cloglog","inverse","sqrt","cauchit"))-1L
    actual <- exp(dipmix:::.ordinal_log_probabilities(eta,thresholds,code,link_code))
    density <- getFromNamespace(sprintf("d%s", as.character(family)),"brms")
    expected <- t(vapply(eta,function(x) as.vector(density(1:3,
      eta=matrix(x,1,2),thres=matrix(thresholds,1),link=link)),numeric(3)))
    expect_equal(unname(actual),expected,tolerance=1e-10,info=sprintf(
      "%s %s",
      as.character(family),
      as.character(link)
    ))
    expect_equal(rowSums(actual),rep(1,3),tolerance=1e-12)
  }
})

test_that("new response families validate levels, thresholds and trials", {
  d <- extension_data("categorical",10)
  fit <- function(family, data=d) dipme(y~time+(1|id),data,"id","time","w",
    family=family,trials="trials",backend="TMB",prepare=TRUE)
  expect_error(fit("cumulative"),"ordered factors")
  d$y <- ordered(d$y,levels=c("1","2","3","absent"))
  expect_error(fit("cumulative",d),"Every response category")
  d$y <- rep(c(1,3),length.out=nrow(d))
  expect_error(fit("categorical",d),"numbered consecutively")
  d$y <- rep(1,nrow(d))
  expect_error(fit("categorical",d),"At least two")
  d$y <- rep(9,nrow(d))
  expect_error(fit("beta_binomial",d),"Binomial outcomes")
  expect_identical(dipmix_family("ordinal")$family,"cumulative")
  expect_identical(dipmix_family("betabinomial")$family,"beta_binomial")
  if (requireNamespace("brms",quietly=TRUE)) {
    expect_error(fit(brms::categorical(refcat=NA),extension_data("categorical",10)),"refcat")
    d$y <- ordered(rep(1:3,length.out=nrow(d)))
    expect_error(fit(brms::cumulative(threshold="equidistant"),d),"flexible")
  }
})

test_that("additional links are invertible and retain automatic derivatives", {
  for(link in c("softplus","squareplus","softit","probit_approx")) {
    f <- dipmix:::dipmix_link(link)
    eta <- c(-5,-.5,0,2,5)
    expect_equal(f$linkfun(f$linkinv(eta)),eta,tolerance=1e-9,info=link)
    h <- 1e-5
    expect_equal(f$mu.eta(eta),(f$linkinv(eta+h)-f$linkinv(eta-h))/(2*h),tolerance=1e-7)
  }
  for(family in c("beta_binomial","cumulative","skew_normal")) {
    d <- extension_data(family,12)
    for(link in if(family=="skew_normal") c("softplus","squareplus") else c("probit_approx","softit")) {
      s <- dipme(y~time+(1|id),d,"id","time","w",trials="trials",
        backend="TMB",family=dipmix_family(family,link),prepare=TRUE)$specification
      obj <- dipmix:::make_tmb_object(s,random=NULL)
      expect_true(is.finite(obj$fn(obj$par)))
      expect_true(all(is.finite(obj$gr(obj$par))))
      expect_true(all(is.finite(obj$he(obj$par))))
    }
  }
})

test_that("new joint densities apply both powers to independent density calculations", {
  for(family in c("beta_binomial","zero_inflated_binomial","zero_inflated_beta_binomial","skew_normal")) {
    d <- extension_data(family,8); d$w <- seq(1,2,length.out=nrow(d))
    s <- dipme(y~time+(1|id),d,"id","time","w",trials="trials",backend="TMB",
      family=family,prepare=TRUE)$specification
    s$parameters$beta <- c(.3,.2); s$parameters$b[,] <- .1
    s$parameters$log_sd <- log(.6); s$parameters$log_shape <- log(4)
    s$parameters$log_sigma <- log(.8)
    eta <- .3+.2*d$time+.1; p <- plogis(eta); phi <- 4
    logf <- if(family=="skew_normal") {
      alpha <- s$parameters$alpha; delta <- alpha/sqrt(1+alpha^2)
      omega <- .8/sqrt(1-2/pi*delta^2); location <- eta-omega*delta*sqrt(2/pi)
      z <- (d$y-location)/omega
      log(2)+dnorm(z,log=TRUE)+pnorm(alpha*z,log.p=TRUE)-log(omega)
    } else if(family=="zero_inflated_binomial") dbinom(d$y,8,p,log=TRUE) else
      lchoose(8,d$y)+lbeta(d$y+p*phi,8-d$y+(1-p)*phi)-lbeta(p*phi,(1-p)*phi)
    if(grepl("zero",family)) {
      zero <- d$y==0
      logf[zero] <- log(.2+.8*exp(logf[zero])); logf[!zero] <- log(.8)+logf[!zero]
    }
    expected <- -sum(s$data$obs_weight*logf)-sum(s$data$subject_weight*dnorm(.1,0,.6,log=TRUE))
    obj <- dipmix:::make_tmb_object(s,random=NULL)
    expect_equal(as.numeric(obj$fn(obj$par)),expected,tolerance=1e-10,info=family)
  }
})

test_that("new family fits retain analytic predictions and brms draw predictions", {
  skip_if_not_installed("brms"); skip_if_not_installed("rstan")
  for(family in c("beta_binomial","zero_inflated_binomial","zero_inflated_beta_binomial",
      "skew_normal","cumulative","sratio","cratio","acat","categorical")) {
    d <- extension_data(family)
    fit <- dipme(y~time+(1|id),d,"id","time","w",trials="trials",family=family,backend="TMB")
    expect_true(fit$fit$pdHess,info=family); expect_identical(fit$fit$opt$convergence,0L)
    expect_s3_class(summary(fit),"summary.dipmix")
    expect_true(all(is.finite(fixef(fit))))
    expect_true(all(is.finite(ranef(fit)[[1L]])))
    grid <- d[1:3,]; point <- predict(fit,grid)
    intervals <- predict(fit,grid,interval="confidence")
    if(family %in% c("cumulative","sratio","cratio","acat","categorical")) {
      expect_equal(dim(point),c(3L,3L));expect_equal(rowSums(point),rep(1,3),tolerance=1e-12)
      expect_equal(dim(intervals),c(3L,3L,3L))
    } else expect_equal(dim(intervals),c(3L,3L))
    # Supply repeated point estimates to isolate the conversion and prediction
    # formulas from Monte Carlo variation in the normal approximation.
    draws <- tmb_draws(fit,20,seed=3,include_ranef=TRUE)
    draws[,] <- matrix(attr(draws,"estimate"),20,ncol(draws),byrow=TRUE)
    adapter <- as_brmsfit(fit,draws=draws,include_ranef=TRUE)
    actual <- brms::posterior_epred(adapter,newdata=grid,re_formula=NULL)
    expected <- predict(fit,grid,re_formula=NULL)
    first_draw <- if(length(dim(actual))==3L) actual[1,,,drop=FALSE] else actual[1,,drop=FALSE]
    expect_equal(as.numeric(first_draw),as.numeric(expected),tolerance=1e-9,info=family)
    expect_equal(dim(brms::posterior_predict(adapter,newdata=grid,re_formula=NULL)),c(20L,3L))
    draw_H(fit,40,seed=2)
    expect_equal(dim(posterior_predict(fit,grid)),c(40L,3L))
    expect_s3_class(conditional_effects(fit,effects="time",resolution=3,
      categorical=family %in% c("cumulative","sratio","cratio","acat","categorical")),"brms_conditional_effects")
    pooled <- combine(fit,fit)
    expect_equal(as.numeric(predict(pooled,grid)),as.numeric(point),tolerance=1e-9)
    expect_equal(dim(predict(pooled,grid,interval="confidence")),dim(intervals))
    expect_equal(unname(summary(pooled)$variance[,"Between"]),rep(0,length(coef(pooled))))
  }
})

test_that("beta-binomial and skew-normal fits agree with glmmTMB", {
  skip_if_not(suppressWarnings(requireNamespace("glmmTMB",quietly=TRUE)))
  for(family in c("beta_binomial","zero_inflated_binomial","zero_inflated_beta_binomial","skew_normal")) {
    d <- extension_data(family)
    ours <- dipme(y~time+(1|id),d,"id","time","w",trials="trials",family=family,backend="TMB")
    other_family <- switch(family,beta_binomial=glmmTMB::betabinomial(),
      zero_inflated_beta_binomial=glmmTMB::betabinomial(),zero_inflated_binomial=binomial(),
      skew_normal=glmmTMB::skewnormal())
    formula <- if(family=="skew_normal") y~time+(1|id) else cbind(y,trials-y)~time+(1|id)
    other <- glmmTMB::glmmTMB(formula,d,family=other_family,
      ziformula=if(grepl("zero",family)) ~1 else ~0)
    expect_lt(max(abs(as.numeric(fixef(ours,summary=FALSE))-as.numeric(glmmTMB::fixef(other)$cond))),.05)
    expect_lt(max(abs(as.numeric(ours$fit$Sigma)-as.numeric(glmmTMB::VarCorr(other)$cond$id))),.05)
  }
})

test_that("categorical subject slopes retain separate correlated category blocks", {
  skip_if_not_installed("brms"); skip_if_not_installed("rstan")
  set.seed(352); n <- 250L; visits <- 8L
  d <- data.frame(id=rep(seq_len(n),each=visits),time=rep(seq(-2,2,length.out=visits),n),w=1)
  u <- matrix(rnorm(n*4),n,4)
  u[,2] <- .3*u[,1]+sqrt(.91)*u[,2]; u[,4] <- .2*u[,3]+sqrt(.96)*u[,4]
  eta <- cbind(0,.3+.4*d$time+.8*u[d$id,1]+.6*u[d$id,2]*d$time,
    -.2-.3*d$time+.8*u[d$id,3]+.7*u[d$id,4]*d$time)
  p <- exp(eta)/rowSums(exp(eta))
  d$y <- factor(vapply(seq_len(nrow(d)),function(i) sample(1:3,1,prob=p[i,]),integer(1)),
    labels=c("reference","A","B"))
  fit <- dipme(y~time+(1+time|id),d,"id","time","w",family=brms::categorical(refcat="reference"),backend="TMB")
  expect_true(fit$fit$pdHess)
  expect_equal(fit$fit$Sigma[1:2,3:4],matrix(0,2,2),tolerance=1e-12)
  expect_equal(unname(dipmix:::.tmb_varcorr_components(fit,fit$fit$coefficients)$cov),fit$fit$Sigma,tolerance=1e-12)
  draws <- tmb_draws(fit,20,seed=4,include_ranef=TRUE)
  draws[,] <- matrix(attr(draws,"estimate"),20,ncol(draws),byrow=TRUE)
  adapter <- as_brmsfit(fit,draws=draws,include_ranef=TRUE)
  actual <- brms::posterior_epred(adapter,newdata=d[1:3,],re_formula=NULL)
  expect_equal(as.numeric(actual[1,,]),as.numeric(predict(fit,d[1:3,],re_formula=NULL)),tolerance=1e-9)
  expect_equal(nrow(conditional_contrast(fit,list(time=1),list(time=0),nsim=20)),3L)
  refit <- fit; refit$design$category_levels <- rev(refit$design$category_levels)
  expect_error(combine(fit,refit),"same backend")
})

test_that("zero trials contribute no response information and predict zero counts", {
  d <- extension_data("beta_binomial")
  d$trials[1L] <- 0; d$y[1L] <- 0
  fit <- dipme(y|trials(trials)~time+(1|id),d,"id","time","w",family="beta_binomial",backend="TMB")
  expect_equal(unname(predict(fit,d[1,,drop=FALSE],interval="confidence")),matrix(0,1,3))
  expect_error(dipmix:::trial_vector(-1,d[1,,drop=FALSE]),"non-negative")
})

test_that("ordinal intercepts and covariance are returned on the threshold scale", {
  d <- extension_data("cumulative")
  fit <- dipme(y~time+(1|id),d,"id","time","w",family="cumulative",backend="TMB")
  fixed <- fixef(fit)
  expect_identical(rownames(fixed),c("Intercept[1]","Intercept[2]","time"))
  expect_gt(fixed[2,"Estimate"],fixed[1,"Estimate"])
  expect_equal(diag(vcov(fit)),stats::setNames(fixed[,"Est.Error"]^2,rownames(fixed)))
  pooled <- combine(fit,fit)
  expect_equal(as.numeric(fixef(pooled)),as.numeric(fixed),tolerance=1e-10)
  template <- dipme(y~time+(1|id),data.frame(),"id","time","w",family="cumulative",backend="TMB")
  boot <- mix(template,list(d,d))
  expect_equal(as.numeric(fixef(boot)),as.numeric(fixed),tolerance=1e-10)
})

test_that("beta-binomial tail probabilities retain finite derivatives", {
  d <- data.frame(id=rep(1:3,each=3),time=rep(0:2,3),w=1,y=rep(0:2,3),n=4)
  for(family in c("beta_binomial","zero_inflated_beta_binomial")) for(eta in c(-40,40)) {
    s <- dipme(y~time+(1|id),d,"id","time","w",trials="n",family=family,backend="TMB",prepare=TRUE)$specification
    s$parameters$beta <- c(eta,0)
    objective <- dipmix:::make_tmb_object(s,random=NULL)
    expect_true(is.finite(objective$fn(objective$par)))
    expect_true(all(is.finite(objective$gr(objective$par))))
    expect_true(all(is.finite(objective$he(objective$par))))
  }
})
