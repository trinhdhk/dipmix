// Double weighted joint density, integrated over subject effects by TMB.
// Each subject has one Gaussian vector b_i, with the same covariance Sigma.
// Retain TMB bounds checks, but report errors to R instead of ending R.
#include <R_ext/Error.h>
#define TMB_ABORT Rf_error("Invalid matrix operation in dipmix.")
#include <TMB.hpp>

// TMB supplies derivatives of this function and the Laplace integral.
template<class Type>
Type objective_function<Type>::operator() () {
  DATA_VECTOR(y);
  DATA_MATRIX(X);
  DATA_MATRIX(Z);
  DATA_IVECTOR(subject);
  DATA_VECTOR(obs_weight);
  DATA_VECTOR(subject_weight);
  DATA_INTEGER(family); // Family numbers are defined in R/family.R.
  DATA_INTEGER(link);
  DATA_VECTOR(trials);
  PARAMETER_VECTOR(beta);
  PARAMETER_VECTOR(log_sd);
  PARAMETER_VECTOR(corr);
  PARAMETER(log_sigma);
  PARAMETER(log_shape);
  PARAMETER(log_nu);
  PARAMETER(extra_logit);
  PARAMETER_MATRIX(b); // Rows are random coefficients; columns are subjects.

  // Exponentiation keeps standard deviations positive during estimation.
  vector<Type> sd = exp(log_sd);
  Type sigma = exp(log_sigma);
  Type shape = exp(log_shape);
  Type nu = Type(1) + exp(log_nu); // Student-t mean exists when nu > 1.
  Type extra = invlogit(extra_logit); // Zero inflation or hurdle probability.
  // TMB maps unrestricted correlation parameters to a positive definite matrix.
  density::UNSTRUCTURED_CORR_t<Type> correlation(corr);
  density::VECSCALE_t<density::UNSTRUCTURED_CORR_t<Type> >
    normal_b = density::VECSCALE(correlation, sd);
  Type nll = 0;

  // Weight the FULL Gaussian density, including its log determinant.
  // Both data vectors are divided by the mean subject weight in R, exactly
  // as in brms. The determinant has its correct normalised subject weight.
  // b is on the response scale: no change-of-variable term is needed here.
  // This is essential: weighting only the quadratic term changes Sigma.
  for (int i = 0; i < b.cols(); ++i)
    nll += subject_weight(i) * normal_b(b.col(i));

  // Construct the conditional linear predictor at every measurement.
  vector<Type> eta = X * beta;
  for (int j = 0; j < y.size(); ++j) {
    for (int k = 0; k < Z.cols(); ++k)
      eta(j) += Z(j,k) * b(k,subject(j));
    // Apply the chosen link to the conditional linear predictor. For
    // lognormal outcomes mu is the mean of log(y), not the mean of y.
    Type mu = eta(j);
    if (link == 1) mu = exp(eta(j));
    if (link == 2) mu = invlogit(eta(j));
    if (link == 3) mu = pnorm(eta(j));
    if (link == 4) mu = Type(1) - exp(-exp(eta(j)));
    if (link == 5) mu = Type(1) / eta(j);
    if (link == 6) mu = eta(j) * eta(j);
    if (link == 7) mu = Type(.5) + atan(eta(j)) / Type(M_PI);

    // Families sharing a positive component use that component's full density.
    // The shape parameter denotes negative binomial size, Gamma shape, beta
    // precision, or Weibull shape. Its interpretation is documented in R.
    int component = family;
    if (family == 10 || family == 12) component = 1;
    if (family == 11 || family == 13) component = 4;
    if (family == 14) component = 5;
    if (family == 15) component = 7;
    Type log_density = 0;
    Type log_zero = 0;
    if (component == 0) log_density = dnorm(y(j), mu, sigma, true);
    if (component == 1) {
      log_density = dpois(y(j), mu, true);
      log_zero = -mu;
    }
    if (component == 2) {
      if (link == 2) log_density = dbinom_robust(y(j), trials(j), eta(j), true);
      else log_density = dbinom(y(j), trials(j), mu, true);
    }
    if (component == 3)
      log_density = dt((y(j) - mu) / sigma, nu, true) - log(sigma);
    if (component == 4) {
      // Var(y | b) = mu + mu^2 / shape, as in brms::negbinomial().
      log_density = dnbinom_robust(y(j), log(mu), Type(2)*log(mu)-log_shape, true);
      log_zero = -shape * log(Type(1) + mu / shape);
    }
    if (component == 5 && y(j) > 0)
      log_density = dgamma(y(j), shape, mu / shape, true);
    if (component == 6)
      log_density = dbeta(y(j), mu*shape, (Type(1)-mu)*shape, true);
    if (component == 7 && y(j) > 0)
      log_density = dnorm(log(y(j)), mu, sigma, true) - log(y(j));
    if (component == 8) {
      // Parameterise Weibull by its mean, matching brms. The usual Weibull
      // scale is mu / Gamma(1 + 1/shape); it is not the response mean itself.
      Type scale = mu / exp(lgamma(Type(1) + Type(1)/shape));
      log_density = dweibull(y(j), shape, scale, true);
    }
    if (component == 9) log_density = dexp(y(j), Type(1)/mu, true);

    // Zero inflation mixes a point mass at zero with the count density.
    // Hurdle counts instead condition the positive density on y > 0.
    // Continuous positive densities already put zero probability at y = 0.
    if (family == 10 || family == 11) {
      if (y(j) == 0) log_density = logspace_add(log(extra), log(Type(1)-extra)+log_zero);
      else log_density += log(Type(1)-extra);
    }
    if (family >= 12) {
      if (y(j) == 0) log_density = log(extra);
      else {
        log_density += log(Type(1)-extra);
        if (family == 12 || family == 13)
          log_density -= log(Type(1) - exp(log_zero));
      }
    }
    // These are powers of densities, not inverse residual variances.
    nll -= obs_weight(j) * log_density;
  }
  // Report estimates in familiar statistical units, without extra priors.
  matrix<Type> Sigma = sd.matrix().asDiagonal() * correlation.cov() *
                       sd.matrix().asDiagonal();
  REPORT(b);
  REPORT(Sigma);
  REPORT(sigma);
  REPORT(shape);
  REPORT(nu);
  REPORT(extra);
  ADREPORT(beta);
  ADREPORT(sd);
  ADREPORT(Sigma);
  if (family == 0 || family == 3 || family == 7 || family == 15) ADREPORT(sigma);
  if (family == 4 || family == 5 || family == 6 || family == 8 ||
      family == 11 || family == 13 || family == 14) ADREPORT(shape);
  if (family == 3) ADREPORT(nu);
  if (family >= 10) ADREPORT(extra);
  return nll;
}
