# Examine candidate densities and links without changing the fitted models.
# Run Rscript tools/explore-rtmb-families.R from the package directory.
# These small calculations establish differentiability at interior parameter
# values. They do not establish the accuracy of a fitted mixed model.

#' Compare automatic and numerical derivatives of a candidate likelihood
#' @param label Name of the density or inverse link being examined.
#' @param objective Function of a named list containing a numeric vector p.
#' @param start Interior values of the unconstrained parameters.
#' @return A data frame of density and derivative comparisons.
#' @keywords internal
examine_density <- function(label, objective, start) {
  model <- RTMB::MakeADFun(objective, list(p = start), silent = TRUE)
  # Evaluate the ordinary numeric expression independently of the derivative
  # calculation. Numerical differentiation provides a second local check.
  numeric_objective <- function(p) objective(list(p = p))
  gradient <- numDeriv::grad(numeric_objective, start)
  hessian <- numDeriv::hessian(numeric_objective, start)
  value_error <- abs(model$fn(model$par) - numeric_objective(start))
  gradient_error <- max(abs(model$gr(model$par) - gradient))
  hessian_error <- max(abs(model$he(model$par) - hessian))
  stopifnot(is.finite(model$fn(model$par)), value_error < 1e-8,
            gradient_error < 1e-5, hessian_error < 1e-4)
  data.frame(candidate = label, value_error = value_error,
             gradient_error = gradient_error, hessian_error = hessian_error)
}

# Dispersion and shape parameters are represented on log scales. Counts and
# trial numbers are observed constants; differentiation concerns parameters.
counts <- c(0, 1, 3, 6)
positive <- c(.2, .8, 1.5, 3)
examples <- list(
  beta_binomial = list(start = c(.2, log(4)), objective = function(x) {
    mu <- RTMB::plogis(x$p[1]); phi <- exp(x$p[2]); n <- 8
    # Base lbeta does not accept RTMB's differentiated numbers. Its equivalent
    # expression in lgamma retains derivatives with respect to both shapes.
    a <- mu * phi; b <- (1 - mu) * phi
    -sum(lchoose(n, counts) + lgamma(counts + a) + lgamma(n - counts + b) -
      lgamma(n + phi) - lgamma(a) - lgamma(b) + lgamma(phi))
  }),
  nbinom1 = list(start = c(.2, log(.7)), objective = function(x) {
    # The robust density uses log(mean) and log(variance - mean). Ordinary
    # dnbinom dispatch with a differentiated size is not supported here.
    -sum(RTMB::dnbinom_robust(counts, x$p[1], x$p[1] + x$p[2], log = TRUE))
  }),
  geometric = list(start = .2, objective = function(x) {
    -sum(RTMB::dnbinom_robust(counts, x$p[1], 2 * x$p[1], log = TRUE))
  }),
  inverse_gaussian = list(start = c(.2, log(2)), objective = function(x) {
    mu <- exp(x$p[1]); shape <- exp(x$p[2]); y <- positive
    -sum(.5 * (log(shape) - log(2 * pi) - 3 * log(y)) -
      shape * (y - mu)^2 / (2 * mu^2 * y))
  }),
  tweedie = list(start = c(.2, log(.7), .1), objective = function(x) {
    -sum(RTMB::dtweedie(c(0, positive), mu = exp(x$p[1]),
      phi = exp(x$p[2]), p = 1 + RTMB::plogis(x$p[3]), log = TRUE))
  }),
  skew_normal = list(start = c(.2, log(.7), .3), objective = function(x) {
    -sum(RTMB::dsn((positive - x$p[1]) / exp(x$p[2]),
      alpha = x$p[3], log = TRUE) - x$p[2])
  }),
  com_poisson_mode = list(start = c(.2, log(1.5)), objective = function(x) {
    -sum(RTMB::dcompois(counts, mode = exp(x$p[1]),
      nu = exp(x$p[2]), log = TRUE))
  }),
  poisson_softplus = list(start = .2, objective = function(x) {
    mu <- RTMB::logspace_add(0, x$p[1])
    -sum(RTMB::dpois(counts, mu, log = TRUE))
  }),
  poisson_squareplus = list(start = .2, objective = function(x) {
    mu <- (x$p[1] + sqrt(x$p[1]^2 + 4)) / 2
    -sum(RTMB::dpois(counts, mu, log = TRUE))
  }),
  bernoulli_softit = list(start = .2, objective = function(x) {
    positive <- RTMB::logspace_add(0, x$p[1])
    probability <- positive / (1 + positive)
    -sum(RTMB::dbinom(c(0, 1, 1, 1), 1, probability, log = TRUE))
  }),
  bernoulli_probit_approx = list(start = .2, objective = function(x) {
    # Match the logistic approximation used by Stan's Phi_approx function.
    eta <- x$p[1]
    logit_probability <- .07056 * eta^3 + 1.5976 * eta
    -sum(RTMB::dbinom_robust(c(0, 1, 1, 1), 1, logit_probability, log = TRUE))
  })
)
results <- do.call(rbind, lapply(names(examples), function(name) {
  example <- examples[[name]]
  examine_density(name, example$objective, example$start)
}))
print(results, row.names = FALSE, digits = 3)
cat("\nRTMB", as.character(utils::packageVersion("RTMB")), "\n")
