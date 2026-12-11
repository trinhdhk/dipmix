test_that("TMB VarCorr matches glmmTMB attributes and printing exactly", {
  if (!suppressWarnings(requireNamespace("glmmTMB",quietly=TRUE))) skip("glmmTMB is not installed")
  d <- simulate_dipmix(70,4,seed=23)
  fit <- dipme(y~time+(1+time|id),d,"id","time",weights=rep(1,nrow(d)),backend="TMB")
  comparison <- glmmTMB::glmmTMB(y~time+(1+time|id),d)
  expect_equal(VarCorr(fit),glmmTMB::VarCorr(comparison),tolerance=3e-4)
  # Separate differences between numerical estimates from differences in the
  # returned object. Set the same covariance coordinates in both models, then
  # compare every attribute and the text produced by the glmmTMB print method.
  theta <- comparison$fit$par[names(comparison$fit$par)=="theta"]
  fit$fit$coefficients[names(fit$fit$coefficients)=="log_sd"] <- theta[1:2]
  fit$fit$coefficients[names(fit$fit$coefficients)=="corr"] <- theta[3]
  fit$fit$coefficients[names(fit$fit$coefficients)=="log_sigma"] <- log(attr(glmmTMB::VarCorr(comparison)$cond,"sc"))
  for (scale in list(NULL,2)) {
    actual <- if (is.null(scale)) VarCorr(fit) else VarCorr(fit,sigma=scale)
    expected <- if (is.null(scale)) glmmTMB::VarCorr(comparison) else glmmTMB::VarCorr(comparison,sigma=scale)
    expect_equal(actual,expected,tolerance=1e-13)
    expect_identical(class(actual),"VarCorr.glmmTMB")
    expect_identical(names(actual),c("cond","zi","disp"))
    expect_identical(capture.output(print(actual)),capture.output(print(expected)))
    expect_identical(capture.output(print(actual,comp=c("Variance","Std.Dev."),maxdim=1)),
                     capture.output(print(expected,comp=c("Variance","Std.Dev."),maxdim=1)))
  }
  expect_equal(nlme::VarCorr(fit),VarCorr(fit))
  expect_equal(glmmTMB::VarCorr(fit),VarCorr(fit))
  expect_warning(VarCorr(fit,unused=1),"ignored")
  expect_error(VarCorr(fit,sigma="one"),"finite non-negative")
  expect_error(VarCorr(fit,sigma=NULL),"finite non-negative")
  expect_error(VarCorr(fit,uncertainty=NA),"TRUE or FALSE")
  empty <- fit; empty$fit <- NULL
  expect_error(VarCorr(empty),"fitted model")
  # The delta method for a standard deviation has derivative exp(log_sd).
  table <- attr(VarCorr(fit,uncertainty=TRUE),"uncertainty")
  indices <- which(names(fit$fit$coefficients)=="log_sd")
  expected_se <- exp(fit$fit$coefficients[indices])*sqrt(diag(fit$fit$vcov)[indices])
  expect_equal(unname(table[1:2,"Est.Error"]),unname(expected_se),tolerance=1e-8)
})

test_that("TMB covariance coordinates agree with the RTMB report in four dimensions", {
  d <- data.frame(id=rep(1:5,each=5),time=rep(0:4,5),y=seq(.1,2,length.out=25),w=1)
  f <- dipme(y~time+(1+time+I(time^2)+I(time^3)|id),d,"id","time","w",backend="TMB",prepare=TRUE)
  s <- f$specification
  s$parameters$log_sd <- log(c(.4,.5,.6,.7))
  s$parameters$corr <- c(.2,-.3,.4,.1,-.2,.5)
  obj <- dipmix:::make_tmb_object(s,random=NULL,map=list())
  parts <- dipmix:::.tmb_varcorr_components(f,obj$par)
  expect_equal(unname(parts$cov),obj$report()$Sigma,tolerance=1e-12)
  expect_equal(diag(parts$cov),stats::setNames(c(.4,.5,.6,.7)^2,colnames(f$design$Z)))
})

test_that("TMB VarCorr has family-specific dispersion and explicit sigma behaviour", {
  skip_if_not_installed("glmmTMB")
  d <- data.frame(id=rep(1:4,each=4),time=rep(0:3,4),y=rep(0:1,8),w=1)
  f <- dipme(y~time+(1|id),d,"id","time","w",family=poisson(),backend="TMB")
  v <- VarCorr(f)
  expect_false(attr(v,"sc"))
  expect_false(attr(v$cond,"useSc"))
  expect_equal(attr(v$cond,"sc"),1)
  scaled <- VarCorr(f,sigma=2)
  expect_true(attr(scaled$cond,"useSc"))
  expect_equal(attr(scaled$cond,"sc"),2)
  expect_equal(v$cond$id,scaled$cond$id)
  for (code in c(0L,3L,4L,5L,6L,7L,8L,9L,11L,13L,14L,15L)) {
    f$design$family_code <- code
    parameters <- c(log(.7),log(.6),log(4))
    names(parameters) <- c("log_sd","log_sigma","log_shape")
    parts <- dipmix:::.tmb_varcorr_components(f,parameters)
    expected <- if (code %in% c(0L,3L,7L,15L)) .6 else
      if (code %in% c(5L,14L)) .5 else if(code %in% c(4L,6L,8L,11L,13L)) 4 else 1
    expect_equal(parts$dispersion,expected)
  }
})

test_that("combined TMB VarCorr retains the main fit and corrects derived uncertainty", {
  skip_if_not_installed("glmmTMB")
  d <- simulate_dipmix(60,4,seed=23)
  a <- dipme(y~time+(1+time|id),d,"id","time",weights=rep(1,nrow(d)),backend="TMB")
  d$y <- d$y*1.15
  b <- dipme(y~time+(1+time|id),d,"id","time",weights=rep(1,nrow(d)),backend="TMB")
  anchored <- combine(a,b,reference=a,variables="time")
  expect_equal(VarCorr(anchored),VarCorr(a))
  detailed <- VarCorr(anchored,uncertainty=TRUE)
  expect_equal(detailed$cond,VarCorr(a)$cond)
  first <- dipmix:::tmb_varcorr_moments(a)
  second <- dipmix:::tmb_varcorr_moments(b)
  between <- tcrossprod(second$estimate-first$estimate)
  total <- (first$covariance+second$covariance)/2+1.5*between
  expect_equal(attr(detailed,"rubin")$total,total)
  expect_equal(unname(attr(detailed,"uncertainty")[,"Est.Error"]),sqrt(pmax(0,diag(total))))
  expect_equal(attr(detailed,"uncertainty")[,"Estimate"],first$estimate)
  pooled <- combine(a,b)
  log_sd <- which(names(a$fit$coefficients)=="log_sd")
  expect_equal(unname(attr(VarCorr(pooled)$cond$id,"stddev")),
               exp((a$fit$coefficients[log_sd]+b$fit$coefficients[log_sd])/2),ignore_attr=TRUE)
  expect_equal(attr(VarCorr(pooled,uncertainty=TRUE),"rubin")$estimate,
                (first$estimate+second$estimate)/2)
  expect_equal(VarCorr(pooled,sigma=2)$cond$id,VarCorr(pooled)$cond$id)
  expect_equal(attr(VarCorr(pooled,sigma=2)$cond,"sc"),2)
  expect_warning(VarCorr(pooled,unused=1),"ignored")
  expect_error(VarCorr(pooled,uncertainty=NA),"TRUE or FALSE")
  expect_error(VarCorr(pooled,sigma=NULL),"finite non-negative")
  bad <- pooled; colnames(bad$fits[[2]]$design$Z)[2] <- "another_slope"
  expect_error(VarCorr(bad),"same complete")
})

test_that("combined Bayesian VarCorr corrects sd, covariance and correlation moments", {
  skip_if_not_installed("brms")
  # Supply small, known posterior samples through the shared VarCorr generic.
  # These exercise pooling and array dimensions without requiring a compiler.
  testthat::local_mocked_s3_method("VarCorr","dipmix_variance_test",function(x,...) x$draws)
  make_fit <- function(scale) {
    sd <- cbind(Intercept=c(.6,.8,1,1.2)*scale,time=c(.2,.3,.4,.5)*scale)
    cor <- array(c(rep(1,4),rep(.3,8),rep(1,4)),c(4,2,2),
                  dimnames=list(NULL,colnames(sd),colnames(sd)))
    cov <- cor
    for(i in 1:4) cov[i,,] <- cor[i,,]*outer(sd[i,],sd[i,])
    draws <- list(id=list(sd=sd,cor=cor,cov=cov),residual__=list(sd=matrix(sd[,1]/2,ncol=1)))
    structure(list(backend="brms",fit=structure(list(draws=draws),class="dipmix_variance_test")),class="dipmix")
  }
  a <- make_fit(1); b <- make_fit(1.2)
  combined <- structure(list(backend="brms",fits=list(a,b),reference=a),
                         class=c("dipmix_combined","dipmix"))
  expect_equal(VarCorr(a),brms::VarCorr(a$fit))
  expect_equal(VarCorr(a,sigma=2),brms::VarCorr(a$fit,sigma=2))
  v <- VarCorr(combined)
  expect_equal(dim(v$id$sd),c(2L,4L))
  expect_equal(dim(v$id$cor),c(2L,4L,2L))
  expect_equal(dim(v$id$cov),c(2L,4L,2L))
  Q0 <- colMeans(a$fit$draws$id$sd)
  Q1 <- colMeans(b$fit$draws$id$sd)
  W <- (stats::cov(a$fit$draws$id$sd)+stats::cov(b$fit$draws$id$sd))/2
  expected <- W+1.5*tcrossprod(Q1-Q0)
  expect_equal(unname(v$id$sd[,"Estimate"]),unname(Q0))
  expect_equal(unname(v$id$sd[,"Est.Error"]),unname(sqrt(diag(expected))))
  expect_equal(attr(v,"rubin")$id$sd$total,expected)
  raw <- VarCorr(combined,summary=FALSE)
  expect_equal(dim(raw$id$sd),c(8L,2L))
  expect_equal(dim(raw$id$cov),c(8L,2L,2L))
  expect_equal(attr(raw,"rubin")$id$sd$total,expected)
  expect_equal(colnames(VarCorr(combined,probs=c(.1,.9))$id$sd),c("Estimate","Est.Error","Q10","Q90"))
  combined$reference <- NULL
  expect_equal(unname(VarCorr(combined)$id$sd[,"Estimate"]),unname((Q0+Q1)/2))
  expect_error(VarCorr(combined,robust=TRUE),"robust = FALSE")
  expect_error(VarCorr(combined,summary=NA),"TRUE or FALSE")
  expect_error(VarCorr(combined,probs=c(.1,.8)),"symmetric")
  expect_error(VarCorr(combined,unused=1),"accepts")
  expect_error(VarCorr(combined,1,TRUE),"distinct named")
  expect_error(VarCorr(combined,summary=TRUE,summary=FALSE),"distinct named")
  bad <- combined; names(bad$fits[[2]]$fit$draws)[1] <- "other"
  expect_error(VarCorr(bad),"same subject-effect groups")
})
