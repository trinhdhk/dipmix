test_that("TMB contrasts preserve paired uncertainty and fitted predictor types", {
  skip_if_not_installed("brms"); skip_if_not_installed("rstan")
  d <- simulate_dipmix(60, 4, seed = 23)
  d$arm <- factor(ifelse(d$id %% 2, "A", "B"))
  d$flag <- d$id %% 3 == 0
  f <- dipme(y ~ time*arm + flag + (1+time|id), d, "id", "time",
              probability = "probability", backend = "TMB")
  conditions <- data.frame(time = c(0, 1, 3), flag = TRUE, arm = "B")
  before <- .Random.seed
  result <- conditional_contrast(f, list(arm="A"), c(arm="B"), conditions,
                                nsim=1200, seed=91)
  expect_identical(.Random.seed, before)
  expect_s3_class(result, "dipmix_conditional_contrast")
  expect_false("arm" %in% names(result))
  a <- conditions; a$arm <- factor("A", levels=levels(d$arm))
  b <- conditions; b$arm <- factor("B", levels=levels(d$arm))
  L <- dipmix:::.prediction_design(f,a)$X - dipmix:::.prediction_design(f,b)$X
  theta <- tmb_draws(f, nsim=1200, seed=91)
  expected <- theta[,seq_len(ncol(L))] %*% t(L)
  expect_equal(unname(result$estimate__),unname(colMeans(expected)),tolerance=1e-10)
  expect_equal(unname(cov(attr(result,"draws"))),unname(cov(expected)),tolerance=1e-10)
  # The theoretical contrast variance includes the covariance of A with B.
  expect_equal(result$se__^2,unname(diag(L %*% vcov(f) %*% t(L))),tolerance=.06)
  raw <- conditional_contrast(f,list(arm="A"),list(arm="B"),conditions,
                             nsim=1200,seed=91,summary=FALSE)
  expect_equal(raw$.value,as.vector(t(attr(result,"draws"))))
  expect_equal(nrow(raw),3600L)
  expect_equal(summary(raw),result)
  robust <- summary(raw,robust=TRUE,prob=.8)
  expect_equal(robust$estimate__,apply(attr(raw,"draws"),2,median))
  expect_equal(robust$se__,apply(attr(raw,"draws"),2,mad))
  expect_output(print(result),"normal likelihood approximation")
  expect_s3_class(plot(raw),"ggplot")
  expect_equal(plot(result)$data$se__,result$se__)
  expect_s3_class(plot(conditional_contrast(f,list(flag=TRUE),list(flag=FALSE),
    nsim=50,seed=1)),"ggplot")
  zero <- conditional_contrast(f,list(arm="A"),list(arm="A"),conditions,nsim=20,seed=1)
  expect_equal(zero$se__,rep(0,3)); expect_equal(zero$estimate__,rep(0,3))
  conditional <- conditional_contrast(f,list(arm="A"),list(arm="B"),
    data.frame(time=c(0,1),id=d$id[1L]),re_formula=NULL,nsim=50,seed=1)
  expect_equal(nrow(conditional),2L)
  expect_s3_class(conditional_contrast(f,list(flag=TRUE),list(flag=FALSE),
    nsim=20,draws=10,seed=1,plot=TRUE),"dipmix_conditional_contrast")
  for (bad in list(list(),c("A"),list(arm=c("A","B")),list(arm=NA),list(arm=Inf),
                   setNames(list("A","B"),c("arm","arm"))))
    expect_error(conditional_contrast(f,bad,list(arm="B")),"groupA")
  expect_error(conditional_contrast(f,list(unknown=1),list(arm="A")),"Unknown")
  expect_error(conditional_contrast(f,list(id=1),list(id=2)),"common fitted subject")
  expect_error(conditional_contrast(f,list(arm="Q"),list(arm="B")),"incompatible")
  expect_error(conditional_contrast(f,list(time="bad"),list(time=1)),"incompatible")
  expect_error(conditional_contrast(f,list(arm="A"),list(arm="B"),data.frame(unknown=1)),"conditions")
  expect_error(conditional_contrast(f,list(arm="A"),list(arm="B"),data.frame(time=numeric())),"conditions")
  expect_error(conditional_contrast(f,list(arm="A"),list(arm="B"),robust=NA),"TRUE or FALSE")
  expect_error(conditional_contrast(f,list(arm="A"),list(arm="B"),nsim=1),"at least two")
  expect_error(conditional_contrast(f,list(arm="A"),list(arm="B"),ndraws=10),"named contrast")
  expect_error(conditional_contrast(f,list(arm="A"),list(arm="B"),re_formula=NULL),"fitted subject")
  expect_error(conditional_contrast(f,list(arm="A"),list(arm="B"),
    data.frame(id=-1),re_formula=NULL),"fitted subject")
  expect_error(plot(result,condition_variable="unknown"),"condition_variable")
  expect_error(summary(result,robust=NA),"TRUE or FALSE")
})

test_that("non-Gaussian contrasts distinguish response means from linear predictors", {
  skip_if_not_installed("brms"); skip_if_not_installed("rstan")
  d <- simulate_dipmix(65,4,seed=12)
  d$arm <- factor(ifelse(d$id%%2,"A","B"))
  set.seed(19); subject <- rnorm(65,sd=.6)
  d$y <- rpois(nrow(d),exp(.3+.15*d$time+.4*(d$arm=="A")+subject[d$id]))
  f <- dipme(y~time*arm+(1|id),d,"id","time",weights=rep(1,nrow(d)),
              family="poisson",backend="TMB")
  conditions <- data.frame(time=0:2)
  response <- conditional_contrast(f,list(arm="A"),list(arm="B"),conditions,nsim=100,seed=12)
  linear <- conditional_contrast(f,list(arm="A"),list(arm="B"),conditions,
    method="posterior_linpred",nsim=100,seed=12)
  theta <- tmb_draws(f,nsim=100,seed=12)
  a <- conditions; a$arm <- factor("A",levels=levels(d$arm))
  b <- conditions; b$arm <- factor("B",levels=levels(d$arm))
  eta_a <- theta[,1:4] %*% t(dipmix:::.prediction_design(f,a)$X)
  eta_b <- theta[,1:4] %*% t(dipmix:::.prediction_design(f,b)$X)
  expect_equal(response$estimate__,unname(colMeans(exp(eta_a)-exp(eta_b))),tolerance=1e-10)
  expect_equal(linear$estimate__,unname(colMeans(eta_a-eta_b)),tolerance=1e-10)
  # Exercise the ordinary Bayesian route using a brms object carrying known
  # normal draws. This checks prediction arithmetic without compiling Stan.
  bayes <- f; bayes$backend <- "brms"; bayes$fit <- as_brmsfit(f,draws=theta,seed=4)
  actual <- conditional_contrast(bayes,list(arm="A"),list(arm="B"),conditions)
  expect_equal(actual$estimate__,response$estimate__,tolerance=1e-10)
  expect_equal(actual$se__,response$se__,tolerance=1e-10)
  limited <- conditional_contrast(bayes,list(arm="A"),list(arm="B"),conditions,draws=10,seed=1)
  expect_equal(nrow(attr(limited,"draws")),10L)
})

test_that("combined fits retain the appropriate Rubin correction for contrasts", {
  skip_if_not_installed("brms"); skip_if_not_installed("rstan")
  d <- simulate_dipmix(50,4,seed=42)
  d$arm <- factor(ifelse(d$id%%2,"A","B"))
  main <- dipme(y~time*arm+(1|id),d,"id","time",weights=rep(1,nrow(d)),backend="TMB")
  d$y <- d$y + .2*(d$arm=="A")
  second <- dipme(y~time*arm+(1|id),d,"id","time",weights=rep(1,nrow(d)),backend="TMB")
  combined <- combine(main,second,reference=main)
  conditions <- data.frame(time=0:2)
  result <- conditional_contrast(combined,list(arm="A"),list(arm="B"),conditions,nsim=500,seed=12)
  theta <- tmb_draws(combined,nsim=500,seed=12)
  a <- conditions; a$arm <- factor("A",levels=levels(d$arm))
  b <- conditions; b$arm <- factor("B",levels=levels(d$arm))
  L <- dipmix:::.prediction_design(main,a)$X-dipmix:::.prediction_design(main,b)$X
  expect_equal(result$estimate__,unname(colMeans(theta[,1:4]%*%t(L))),tolerance=1e-10)
  make_bayes <- function(f) {
    fit <- f; fit$backend <- "brms"; fit$fit <- as_brmsfit(f,nsim=500,seed=12); fit
  }
  ba <- make_bayes(main); bb <- make_bayes(second)
  pooled <- combine(ba,bb,reference=ba)
  ca <- conditional_contrast(ba,list(arm="A"),list(arm="B"),conditions)
  cb <- conditional_contrast(bb,list(arm="A"),list(arm="B"),conditions)
  result <- conditional_contrast(pooled,list(arm="A"),list(arm="B"),conditions)
  W <- (ca$se__^2+cb$se__^2)/2
  B <- (cb$estimate__-ca$estimate__)^2
  expect_equal(result$estimate__,ca$estimate__,tolerance=1e-10)
  expect_equal(result$within__,W,tolerance=1e-10)
  expect_equal(result$between__,B,tolerance=1e-10)
  expect_equal(result$total__,W+1.5*B,tolerance=1e-10)
  expect_equal(result$se__^2,result$total__,tolerance=1e-10)
  expect_equal(result$upper__,result$estimate__+qt(.975,result$df__)*result$se__)
  expect_equal(plot(result)$data$se__,result$se__)
  expect_output(print(result),"Rubin-corrected")
  expect_error(summary(result,robust=TRUE),"Rubin")
  expect_error(conditional_contrast(pooled,list(arm="A"),list(arm="B"),robust=TRUE),"Rubin")
  unanchored <- conditional_contrast(combine(ba,bb),list(arm="A"),list(arm="B"),conditions)
  expect_equal(unanchored$estimate__,(ca$estimate__+cb$estimate__)/2,tolerance=1e-10)
})

test_that("categorical contrasts retain categories and pair the same draws", {
  skip_if_not_installed("brms")
  d <- simulate_dipmix(20,3,seed=1)
  f <- dipme(y~time+(1|id),d,"id","time",probability="probability",backend="TMB")
  f$backend <- "brms"; f$fit <- list()
  testthat::local_mocked_bindings(posterior_epred=function(object,newdata,...){
    value <- outer(c(.1,.2,.3,.4),newdata$time,`*`)
    array(c(value,-value),dim=c(4,nrow(newdata),2),dimnames=list(NULL,NULL,c("a","b")))
  },.package="brms")
  result <- conditional_contrast(f,list(time=1),list(time=0))
  expect_equal(result$category__,c("a","b"))
  expect_equal(result$estimate__,c(.25,-.25))
  expect_equal(attr(result,"draws"),structure(cbind(c(.1,.2,.3,.4),-c(.1,.2,.3,.4)),
    categories=c("a","b"),dimnames=list(NULL,c("a:1","b:1"))))
  expect_s3_class(plot(result),"ggplot")
  combined <- f; combined$fits <- list(f,f); combined$reference <- f
  class(combined) <- c("dipmix_combined","dipmix")
  pooled <- conditional_contrast(combined,list(time=1),list(time=0))
  expect_equal(pooled$category__,c("a","b"))
  expect_equal(pooled$se__,result$se__)
})

test_that("binomial contrasts use the specified trial counts in both profiles", {
  skip_if_not_installed("brms"); skip_if_not_installed("rstan")
  d <- simulate_dipmix(60,4,seed=18)
  d$arm <- factor(ifelse(d$id%%2,"A","B")); d$n <- 8
  set.seed(91); subject <- rnorm(60,sd=.7)
  d$y <- rbinom(nrow(d),d$n,plogis(-.4+.2*d$time+.3*(d$arm=="A")+subject[d$id]))
  f <- dipme(y~time*arm+(1|id),d,"id","time",weights=rep(1,nrow(d)),
    family="binomial",trials="n",backend="TMB")
  conditions <- data.frame(time=c(0,2),n=8)
  eight <- conditional_contrast(f,list(arm="A"),list(arm="B"),conditions,nsim=100,seed=1)
  four <- conditional_contrast(f,list(arm="A"),list(arm="B"),conditions,
    trials=4,nsim=100,seed=1)
  expect_equal(four$estimate__,eight$estimate__/2,tolerance=1e-10)
  expect_equal(four$se__,eight$se__/2,tolerance=1e-10)
  expect_error(conditional_contrast(f,list(arm="A"),list(arm="B"),conditions,
    trials=1:3),"one value per condition")
})
