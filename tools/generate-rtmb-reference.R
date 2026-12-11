# Save calculations from the original C++ likelihood for comparison with RTMB.
# Run from the package directory. The default compiles the archived source in
# a temporary directory; --installed uses an installed pre-RTMB dipmix library.
library(dipmix)
installed <- "--installed" %in% commandArgs(TRUE)
dll <- "dipmix"
if (!installed) {
  directory <- tempfile("dipmix-cpp-reference-")
  dir.create(directory)
  source <- file.path(directory, "dipmix_cpp_reference.cpp")
  file.copy("tools/reference/dipmix.cpp", source)
  TMB::compile(source, flags = "-O1")
  library_path <- TMB::dynlib(sub("\\.cpp$", "", source))
  dyn.load(library_path)
  dll <- "dipmix_cpp_reference"
}

# Retain the same parameter map for the old and new likelihoods. A joint
# comparison leaves every parameter free; the marginal comparison fixes unused
# family parameters and integrates only the subject effects.
#' Construct the archived C++ objective
#' @param s Prepared data and starting parameters.
#' @param random Subject effects to integrate, or NULL for the joint density.
#' @param mapped Fix unused family parameters when TRUE.
#' @return A TMB objective evaluated using the archived C++ source.
reference_object <- function(s, random = "b", mapped = TRUE) {
  map <- list()
  code <- s$data$family
  if (mapped) {
    if (!code %in% c(0L,3L,7L,15L)) map$log_sigma <- factor(NA)
    if (!code %in% c(4L,5L,6L,8L,11L,13L,14L)) map$log_shape <- factor(NA)
    if (code != 3L) map$log_nu <- factor(NA)
    if (code < 10L) map$extra_logit <- factor(NA)
  }
  TMB::MakeADFun(s$data,s$parameters,random=random,map=map,DLL=dll,silent=TRUE)
}

# Fixed parameter values test density constants, links, both weight vectors
# and the order of unrestricted correlation parameters without optimisation.
families <- c("gaussian","poisson","bernoulli","student","negbinomial","Gamma",
  "beta","lognormal","weibull","exponential","zero_inflated_poisson",
  "zero_inflated_negbinomial","hurdle_poisson","hurdle_negbinomial",
  "hurdle_gamma","hurdle_lognormal","binomial")
cases <- list()
for (family in families) {
  y <- if (grepl("poisson|negbinomial",family)) c(0,1,2,4,0,3,2,1,0,2,4,1) else
    if (family == "bernoulli") rep(0:1,6) else if (family == "binomial") rep(0:3,3) else
      if (family == "beta") seq(.15,.8,length.out=12) else seq(.3,2.5,length.out=12)
  if (family %in% c("hurdle_gamma","hurdle_lognormal")) y[c(1,5,9)] <- 0
  d <- data.frame(id=rep(1:3,each=4),time=rep(0:3,3),y=y,w=seq(1,3,length.out=12),n=5)
  f <- dipme(y~time+(1|id),d,"id","time","w",family=dipmix_family(family),
    trials=if(family=="binomial") "n" else NULL,backend="TMB",prepare=TRUE)
  s <- f$specification
  s$parameters$beta <- c(.15,.08); s$parameters$log_sd <- log(.7)
  s$parameters$b <- matrix(c(-.2,.1,.3),1)
  s$parameters$log_sigma <- log(.6); s$parameters$log_shape <- log(2.4)
  s$parameters$log_nu <- log(4); s$parameters$extra_logit <- qlogis(.25)
  cases[[family]] <- s
}
for (link in c("probit","cloglog","cauchit")) {
  s <- cases$bernoulli
  s$data$link <- match(link,c("identity","log","logit","probit","cloglog","inverse","sqrt","cauchit"))-1L
  cases[[sprintf("bernoulli_%s", as.character(link))]] <- s
}
d <- data.frame(id=rep(1:5,each=5),time=rep(0:4,5),y=seq(.1,2,length.out=25),w=seq(1,2,length.out=25))
s <- dipme(y~time+(1+time+I(time^2)+I(time^3)|id),d,"id","time","w",backend="TMB",prepare=TRUE)$specification
s$parameters$log_sd <- log(c(.4,.5,.6,.7))
s$parameters$corr <- c(.2,-.3,.4,.1,-.2,.5)
cases$four_dimensions <- s
evaluations <- lapply(cases,function(s) {
  joint <- reference_object(s,random=NULL,mapped=FALSE)
  marginal <- reference_object(s)
  value <- marginal$fn(marginal$par)
  list(specification=s,joint=joint$fn(joint$par),gradient=joint$gr(joint$par),
    hessian=joint$he(joint$par),marginal=value,marginal_gradient=marginal$gr(marginal$par),
    covariance=joint$report()$Sigma)
})

# Simulated responses cover every supported family. Non-uniform observation
# and subject weights make this a comparison of the double weighted fits.
set.seed(420)
d <- data.frame(id=rep(1:100,each=4),time=rep(0:3,100),w=seq(1,2,length.out=400),n=5)
b <- rnorm(100,sd=.35)
eta <- .3+.15*d$time+b[d$id]; mu <- exp(eta)
responses <- list(gaussian=.3+.15*d$time+b[d$id]+rnorm(400,sd=.5),
  poisson=rpois(400,mu),bernoulli=rbinom(400,1,plogis(.3+.15*d$time+3*b[d$id])),
  student=.3+.15*d$time+b[d$id]+.5*rt(400,df=4),
  negbinomial=rnbinom(400,size=3,mu=mu),Gamma=rgamma(400,shape=4,scale=mu/4),
  beta=rbeta(400,plogis(eta)*9,(1-plogis(eta))*9),lognormal=rlnorm(400,eta,.35),
  weibull=rweibull(400,shape=2,scale=mu/gamma(1.5)),exponential=rexp(400,rate=1/mu),
  binomial=rbinom(400,5,plogis(eta)),
  zero_inflated_poisson=ifelse(runif(400)<.25,0,rpois(400,mu)),
  zero_inflated_negbinomial=ifelse(runif(400)<.25,0,rnbinom(400,size=3,mu=mu)))
p0 <- ppois(0,mu); positive <- qpois(p0+(1-p0)*runif(400),mu)
responses$hurdle_poisson <- ifelse(runif(400)<.25,0,positive)
p0 <- pnbinom(0,size=3,mu=mu); positive <- qnbinom(p0+(1-p0)*runif(400),size=3,mu=mu)
responses$hurdle_negbinomial <- ifelse(runif(400)<.25,0,positive)
responses$hurdle_gamma <- ifelse(runif(400)<.25,0,rgamma(400,shape=4,scale=mu/4))
responses$hurdle_lognormal <- ifelse(runif(400)<.25,0,rlnorm(400,eta,.35))
fits <- lapply(names(responses),function(family) {
  d$y <- responses[[family]]
  s <- dipme(y~time+(1|id),d,"id","time","w",family=dipmix_family(family),
    trials=if(family=="binomial") "n" else NULL,backend="TMB",prepare=TRUE)$specification
  obj <- reference_object(s)
  opt <- nlminb(obj$par,obj$fn,obj$gr,control=list(iter.max=1000,eval.max=1500))
  report <- TMB::sdreport(obj,par.fixed=opt$par)
  obj$fn(opt$par)
  list(specification=s,coefficients=opt$par,objective=opt$objective,
    covariance=report$cov.fixed,modes=obj$report()$b,
    mode_se=matrix(summary(report,"random")[,"Std. Error"],nrow=nrow(s$parameters$b)),
    report=summary(report,"report"),pdHess=report$pdHess,convergence=opt$convergence)
})
names(fits) <- names(responses)
saveRDS(list(source_md5=unname(tools::md5sum("tools/reference/dipmix.cpp")),
  TMB=as.character(packageVersion("TMB")),evaluations=evaluations,fits=fits),
  "tests/testthat/fixtures/cpp-reference.rds",compress="xz")
cat("Saved C++ reference densities, derivatives and fits.\n")
