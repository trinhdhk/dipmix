test_that("TMB observation densities agree with independent R densities", {
  # Fix every parameter and subject effect, then compare complete joint
  # densities. This checks constants, shape parameters, links and both weights.
  names <- c("gaussian", "poisson", "bernoulli", "student", "negbinomial",
             "Gamma", "beta", "lognormal", "weibull", "exponential",
             "zero_inflated_poisson", "zero_inflated_negbinomial", "hurdle_poisson",
             "hurdle_negbinomial", "hurdle_gamma", "hurdle_lognormal", "binomial")
  for (name in names) {
    counts <- grepl("poisson|negbinomial", name)
    y <- if (counts) c(0,1,2,4,0,3,2,1,0,2,4,1) else
      if (name == "bernoulli") rep(0:1,6) else if (name == "binomial") rep(0:3,3) else
        if (name == "beta") seq(.15,.8,length.out=12) else seq(.3,2.5,length.out=12)
    if (name %in% c("hurdle_gamma", "hurdle_lognormal")) y[c(1,5,9)] <- 0
    d <- data.frame(id=rep(1:3,each=4),time=rep(0:3,3),y=y,w=seq(1,3,length.out=12),n=5)
    spec <- dipme(y~time+(1|id),d,"id","time","w",family=dipmix_family(name),
                   trials=if(name=="binomial") "n" else NULL,backend="TMB",prepare=TRUE)
    s <- spec$specification
    s$parameters$beta <- c(.15,.08)
    s$parameters$log_sd <- log(.7)
    s$parameters$b <- matrix(c(-.2,.1,.3),1)
    s$parameters$log_sigma <- log(.6)
    s$parameters$log_shape <- log(2.4)
    s$parameters$log_nu <- log(4)
    s$parameters$extra_logit <- qlogis(.25)
    obj <- dipmix:::make_tmb_object(s,random=NULL,map=list())
    actual <- obj$fn(obj$par)
    eta <- .15 + .08*d$time + c(-.2,.1,.3)[d$id]
    mu <- spec$family$linkinv(eta)
    density <- switch(name,
      gaussian=dnorm(y,mu,.6,log=TRUE), poisson=dpois(y,mu,log=TRUE),
      bernoulli=dbinom(y,1,mu,log=TRUE), binomial=dbinom(y,5,mu,log=TRUE),
      student=dt((y-mu)/.6,df=5,log=TRUE)-log(.6),
      negbinomial=dnbinom(y,size=2.4,mu=mu,log=TRUE),
      Gamma=dgamma(y,shape=2.4,scale=mu/2.4,log=TRUE),
      beta=dbeta(y,mu*2.4,(1-mu)*2.4,log=TRUE),
      lognormal=dlnorm(y,mu,.6,log=TRUE),
      weibull=dweibull(y,2.4,mu/gamma(1+1/2.4),log=TRUE),
      exponential=dexp(y,1/mu,log=TRUE),
      zero_inflated_poisson=log(ifelse(y==0,.25+.75*dpois(0,mu),.75*dpois(y,mu))),
      zero_inflated_negbinomial=log(ifelse(y==0,.25+.75*dnbinom(0,mu=mu,size=2.4),.75*dnbinom(y,mu=mu,size=2.4))),
      hurdle_poisson=log(ifelse(y==0,.25,.75*dpois(y,mu)/(1-dpois(0,mu)))),
      hurdle_negbinomial=log(ifelse(y==0,.25,.75*dnbinom(y,mu=mu,size=2.4)/(1-dnbinom(0,mu=mu,size=2.4)))),
      hurdle_gamma=log(ifelse(y==0,.25,.75*dgamma(y,shape=2.4,scale=mu/2.4))),
      hurdle_lognormal=log(ifelse(y==0,.25,.75*dlnorm(y,mu,.6))))
    expected <- -sum(spec$weights$observation*density) -
      sum(spec$weights$subject_weight*dnorm(c(-.2,.1,.3),0,.7,log=TRUE))
    expect_equal(as.numeric(actual),expected,tolerance=1e-9,info=name)
  }
})

test_that("brms response families retain normalised double weights", {
  skip_if_not_installed("brms")
  d <- data.frame(id=rep(1:4,each=4),time=rep(0:3,4), y=seq(.2,2,length.out=16),
                  n=5,p=seq(.9,.5,length.out=16))
  continuous <- list(brms::student(),stats::Gamma(link="log"),brms::lognormal(),brms::weibull(),brms::exponential())
  for (family in continuous) {
    s <- dipme(y~time+(1|id),d,"id","time",probability="p",family=family,prepare=TRUE)
    expect_equal(as.numeric(s$specification$stan_data$weights),s$weights$observation)
    expect_equal(tolower(s$family$family),tolower(family$family))
  }
  d$y <- rep(0:3,4)
  for (family in list(brms::negbinomial(),brms::zero_inflated_poisson(),brms::hurdle_poisson()))
    expect_s3_class(dipme(y~time+(1|id),d,"id","time",probability="p",family=family,prepare=TRUE),"dipmix_spec")
  b <- dipme(y|trials(n)~time+(1|id),d,"id","time",probability="p",family=binomial(),prepare=TRUE)
  expect_equal(as.numeric(b$specification$stan_data$trials),rep(5,16))
  b <- dipme(y~time+(1|id),d,"id","time",probability="p",family=binomial(),trials="n",prepare=TRUE)
  expect_equal(as.numeric(b$specification$stan_data$trials),rep(5,16))
  d$y <- seq(.1,.9,length.out=16)
  expect_s3_class(dipme(y~time+(1|id),d,"id","time",probability="p",family=brms::Beta(),prepare=TRUE),"dipmix_spec")
  d$y <- factor(rep(c("low","middle","high","low"),4),ordered=TRUE)
  expect_s3_class(dipme(y~time+(1|id),d,"id","time",probability="p",family=brms::cumulative(),prepare=TRUE),"dipmix_spec")
  d$y <- factor(d$y,ordered=FALSE)
  cat <- dipme(y~time+(1|id),d,"id","time",probability="p",family=brms::categorical(),prepare=TRUE)
  expect_length(cat$specification$subject_blocks,2)
  expect_match(cat$specification$code,"std_normal_lpdf(z_2[1][i])",fixed=TRUE)
  # Auxiliary predictors can have their own subject effects, using the same
  # recruitment weights and a shared covariance within each Gaussian block.
  d$y <- seq(.2,2,length.out=16)
  s <- dipme(brms::bf(y~time+(1|id),sigma~time+(1|id)),d,"id","time",
               probability="p",family=brms::student(),prepare=TRUE)
  expect_length(s$specification$subject_blocks,2)
})

test_that("family links, trial counts and response ranges are checked", {
  d <- data.frame(id=rep(1:3,each=4),time=rep(0:3,3),y=rep(0:3,3),p=.8,n=5)
  f <- dipme(y|trials(n)~time+(1|id),d,"id","time",probability="p",family=binomial(),backend="TMB",prepare=TRUE)
  expect_equal(f$specification$data$trials,rep(5,12))
  expect_equal(dipmix_family("nbinom2")$family,"negbinomial")
  expect_equal(dipmix_family("gamma")$family,"Gamma")
  expect_error(dipmix_family("unknown"),"Unknown")
  expect_error(dipme(y~time+(1|id),d,"id","time",probability="p",family=dipmix_family("beta"),backend="TMB",prepare=TRUE),"between")
  expect_error(dipme(y~time+(1|id),d,"id","time",probability="p",family=dipmix_family("Gamma"),backend="TMB",prepare=TRUE),"positive")
  expect_error(dipme(y~time+(1|id),d,"id","time",probability="p",trials=rep(1.5,12),backend="TMB",prepare=TRUE),"integers")
  expect_error(dipme(y~time+(1|id),d,"id","time",probability="p",family=Gamma(),backend="TMB",prepare=TRUE),"supports links")
  for (link in c("logit","probit","cloglog","cauchit")) {
    d$y <- rep(0:1,6)
    f <- dipme(y~time+(1|id),d,"id","time",probability="p",family=dipmix_family("bernoulli",link),backend="TMB",prepare=TRUE)
    obj <- dipmix:::make_tmb_object(f$specification,random=NULL,map=list())
    actual <- obj$fn(obj$par)
    eta <- as.vector(f$specification$data$X %*% f$specification$parameters$beta)
    expected <- -sum(f$weights$observation*dbinom(d$y,1,f$family$linkinv(eta),log=TRUE)) -
      sum(f$weights$subject_weight*dnorm(0,0,exp(f$specification$parameters$log_sd),log=TRUE))
    expect_equal(as.numeric(actual),expected,tolerance=1e-9,info=link)
  }
})

test_that("category predictions retain distinct probabilities", {
  draws <- array(seq_len(24)/24, c(4,2,3),dimnames=list(NULL,NULL,c("a","b","c")))
  means <- dipmix:::summarise_prediction_draws(draws,"none",.95)
  expect_equal(dim(means),c(2L,3L))
  expect_equal(as.numeric(means),as.numeric(apply(draws,c(2,3),mean)))
  summary <- dipmix:::summarise_prediction_draws(draws,"confidence",.95)
  expect_equal(dim(summary),c(2L,3L,3L))
  expect_equal(as.numeric(summary[,,"fit"]),as.numeric(means))
})

test_that("sampled non-Gaussian brms fits support prediction", {
  skip_if(Sys.getenv("DIPMIX_TEST_STAN")!="true")
  skip_if_not_installed("brms")
  set.seed(50)
  d <- data.frame(id=rep(1:25,each=4),time=rep(0:3,25),p=.8)
  b <- rnorm(25,sd=.3)
  d$y <- rnbinom(100,mu=exp(.4+.15*d$time+b[d$id]),size=3)
  f <- dipme(y~time+(1|id),d,"id","time",probability="p",family=brms::negbinomial(),
               chains=2,cores=2,iter=400,warmup=200,seed=51,refresh=0)
  expect_true(all(predict(f)>0))
  expect_equal(dim(posterior_predict(f)),c(400L,100L))
  d$y <- factor(sample(c("a","b","c"),100,TRUE))
  f <- dipme(y~time+(1|id),d,"id","time",probability="p",family=brms::categorical(),
               chains=2,cores=2,iter=400,warmup=200,seed=52,refresh=0)
  p <- predict(f)
  expect_equal(dim(p),c(100L,3L))
  expect_equal(rowSums(p),rep(1,100),tolerance=1e-10)
  expect_equal(dim(predict(f,interval="confidence")),c(100L,3L,3L))
  expect_s3_class(conditional_effects(f, newdata = data.frame(time = 0:3), category = 1),"ggplot")
  expect_equal(conditional_effects(f, newdata = data.frame(time = 0:3),
    category = 1, plot = FALSE), conditional_effects(f, newdata = data.frame(time = 0:3), category = 1)$data)
})


test_that("extended TMB models fit and predict, and agree with glmmTMB", {
set.seed(420)
d <- data.frame(id=rep(1:100,each=4),time=rep(0:3,100),p=.8,n=5)
b <- rnorm(100,sd=.35)
eta <- .3+.15*d$time+b[d$id]
mu <- exp(eta)
ys <- list(student=.3+.15*d$time+b[d$id]+.5*rt(400,df=4),
           negbinomial=rnbinom(400,size=3,mu=mu),
           Gamma=rgamma(400,shape=4,scale=mu/4),
           beta=rbeta(400,plogis(eta)*9,(1-plogis(eta))*9),
           lognormal=rlnorm(400,eta,.35),
           weibull=rweibull(400,shape=2,scale=mu/gamma(1.5)),
           exponential=rexp(400,rate=1/mu),
           binomial=rbinom(400,5,plogis(eta)),
           zero_inflated_poisson=ifelse(runif(400)<.25,0,rpois(400,mu)),
           zero_inflated_negbinomial=ifelse(runif(400)<.25,0,rnbinom(400,size=3,mu=mu)))
# Generate positive count components by their conditional quantiles, then
# add the independent hurdle zeros. This avoids altering the count mean.
p0 <- ppois(0,mu)
positive_poisson <- qpois(p0 + (1-p0)*runif(400),mu)
p0 <- pnbinom(0,size=3,mu=mu)
positive_nb <- qnbinom(p0 + (1-p0)*runif(400),size=3,mu=mu)
ys$hurdle_poisson <- ifelse(runif(400)<.25,0,positive_poisson)
ys$hurdle_negbinomial <- ifelse(runif(400)<.25,0,positive_nb)
ys$hurdle_gamma <- ifelse(runif(400)<.25,0,rgamma(400,shape=4,scale=mu/4))
ys$hurdle_lognormal <- ifelse(runif(400)<.25,0,rlnorm(400,eta,.35))
for (name in names(ys)) {
 d$y <- ys[[name]]
 f <- dipme(y~time+(1|id),d,"id","time",probability="p",backend="TMB",
             family=dipmix_family(name),trials=if(name=="binomial") "n" else NULL)
 expect_equal(f$fit$opt$convergence, 0L, info=name)
 expect_true(f$fit$pdHess, info=name)
 # A common summary layout must remain valid when a family has no dispersion,
 # a positive shape, a Student-t degree of freedom, or a zero/hurdle probability.
 s <- summary(f)
 expect_equal(s$model$fixed, fixef(f), info=name)
 expect_equal(dim(ranef(f)$id), c(length(f$weights$labels),4L,1L), info=name)
 expect_true(all(is.finite(s$model$random$id)), info=name)
 expect_true(all(is.finite(s$model$dispersion)), info=name)
 expected_names <- switch(name,
   gaussian="sigma", student=c("sigma","nu"), negbinomial="shape",
   Gamma="shape", beta="phi", lognormal="sigma", weibull="shape",
   zero_inflated_poisson="zi", zero_inflated_negbinomial=c("shape","zi"),
   hurdle_poisson="hu", hurdle_negbinomial=c("shape","hu"),
   hurdle_gamma=c("shape","hu"), hurdle_lognormal=c("sigma","hu"), character())
 if (length(expected_names)) expect_equal(rownames(s$model$dispersion), expected_names, info=name) else
   expect_equal(nrow(s$model$dispersion), 0L, info=name)
 if (name == "poisson") {
   expect_equal(nrow(summary(combine(f,f))$model$dispersion),0L)
   expect_output(print(f), "Family: poisson")
 }
 pr <- predict(f,interval="confidence")
 expect_true(all(is.finite(pr)), info=name)
 expect_true(all(pr[,2] < pr[,1] & pr[,3] > pr[,1]), info=name)
 if (requireNamespace("brms",quietly=TRUE) && requireNamespace("rstan",quietly=TRUE)) {
   # Supply the same normal draws to brms, then compare its response means to
   # the independent TMB response formula in every implemented family.
   draws <- tmb_draws(f,nsim=100,seed=929)
   adapter <- as_brmsfit(f,draws=draws,seed=930)
   grid <- data.frame(time=c(0,1),n=c(5,5))
   actual <- brms::posterior_epred(adapter,newdata=grid,re_formula=NA)
   X <- dipmix:::.prediction_design(f,grid)$X
   values <- t(vapply(seq_len(nrow(draws)),function(i) {
     parameters <- stats::setNames(draws[i,],names(f$fit$coefficients))
     eta <- as.vector(X%*%parameters[seq_len(ncol(X))])
     dipmix:::.tmb_response(f,eta,rep(5,nrow(grid)),parameters)
   },numeric(nrow(grid))))
   expect_equal(unname(colMeans(actual)),unname(colMeans(values)),tolerance=1e-9,info=name)
   expect_equal(unname(cov(actual)),unname(cov(values)),tolerance=1e-9,info=name)
   # The fitted object's posterior-style methods must use the same family
   # transformation and the stored draw count, including binomial trial counts.
   draw_hessian(f,nsim=100,seed=929)
   stored <- posterior_epred(f,newdata=grid)
   expect_equal(unname(colMeans(stored)),unname(colMeans(values)),tolerance=1e-9,info=name)
   expect_equal(unname(cov(stored)),unname(cov(values)),tolerance=1e-9,info=name)
   future <- posterior_predict(f,newdata=grid)
   expect_equal(dim(future),c(100L,2L),info=name)
   expect_true(all(is.finite(future)),info=name)
 }
 if (name %in% c("negbinomial", "Gamma", "beta", "binomial") &&
     suppressWarnings(requireNamespace("glmmTMB",quietly=TRUE))) {
   comparison_family <- switch(name, negbinomial=glmmTMB::nbinom2(),
      Gamma=Gamma(link="log"), beta=glmmTMB::beta_family(), binomial=binomial())
   g <- if (name == "binomial")
      glmmTMB::glmmTMB(cbind(y,n-y)~time+(1|id),d,family=comparison_family) else
      glmmTMB::glmmTMB(y~time+(1|id),d,family=comparison_family)
   # The supplied inverse probabilities are 1.25, but both normalised weight
   # vectors are one. Non-uniform powers are checked independently above.
   expect_equal(unname(f$fit$coefficients[1:2]),unname(glmmTMB::fixef(g)$cond),
                 tolerance=2e-3,info=name)
   expect_equal(VarCorr(f),glmmTMB::VarCorr(g),tolerance=2e-3,info=name)
 }
 if (name == "zero_inflated_poisson" || name == "zero_inflated_negbinomial")
   expect_equal(predict(f),(1-f$fit$extra)*exp(predict(f,type="link")))
 if (name == "hurdle_poisson") {
   mean <- exp(predict(f,type="link"))
   expect_equal(predict(f),(1-f$fit$extra)*mean/(1-dpois(0,mean)))
 }
 if (name == "hurdle_negbinomial") {
   mean <- exp(predict(f,type="link"))
   expect_equal(predict(f),(1-f$fit$extra)*mean/(1-dnbinom(0,size=f$fit$shape,mu=mean)))
 }
 if (name == "hurdle_lognormal")
   expect_equal(predict(f),(1-f$fit$extra)*exp(predict(f,type="link")+f$fit$sigma^2/2))
 if (name == "lognormal") {
   expected <- exp(predict(f,type="link") + f$fit$sigma^2/2)
   expect_equal(predict(f),expected)
 }
 if (name == "binomial") {
   expect_equal(predict(f),5*plogis(predict(f,type="link")))
   expect_equal(predict(f,data.frame(time=0,n=10)),
                 10*plogis(predict(f,data.frame(time=0,n=10),type="link")))
 }
}

})

test_that("portable declarations retain dipmix's response parameterisation", {
  source <- structure(list(family = "student_t", link = "identity"), class = "family_spec")
  expect_identical(class(dipmix_family(source)), "family_spec")
  expect_identical(dipmix_family(source, link = "log")$link, "log")
  source$family <- "skew_normal"
  expect_error(dipmix_family(source), "response mean and SD")
  expect_identical(dipmix_family("skew_normal")$parameterisation, "mean_sd")
  expect_identical(class(dipmix_prior())[1L], "prior_spec")
})
