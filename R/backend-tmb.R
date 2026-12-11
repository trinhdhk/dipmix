#' Form an R likelihood with fixed observation data
#'
#' Keeps observation values and model dimensions outside differentiation. The
#' returned function accepts the same parameter list as the former C++ model.
#' @param data Prepared responses, design matrices, indices and weights.
#' @return A function suitable for RTMB::MakeADFun.
#' @keywords internal
.make_rtmb_likelihood <- function(data) {
  q <- ncol(data$Z)
  correlation <- RTMB::unstructured(q)
  positions <- which(lower.tri(diag(q)), arr.ind = TRUE)
  # The fitted correlation coordinates follow TMB's row order. RTMB's helper
  # fills the lower triangle by column, so reorder only the helper's input.
  # Parameter names, fitted coordinates and all existing covariance methods
  # therefore continue to describe the same covariance matrix.
  row_order <- order(positions[, 1L], positions[, 2L])
  correlation_order <- match(seq_len(nrow(positions)), row_order)
  function(parameters) .rtmb_likelihood(parameters, data, correlation, correlation_order)
}

#' Evaluate the double weighted joint log density in R
#'
#' The observation contribution is \out{$\sum_{ij}v_{ij}\log f(y_{ij}|b_i)$}
#' and the subject contribution is \out{$\sum_i a_i\log g(b_i|\Sigma)$}.
#' Both weight vectors have already been divided by the mean subject weight.
#' @param parameters Regression, covariance, family and subject parameters.
#' @param data Prepared numeric model data.
#' @param correlation RTMB unstructured-correlation functions.
#' @param correlation_order Positions translating row-wise fitted coordinates
#'   to the column order used by the RTMB correlation helper.
#' @return The negative weighted joint log density, with reported quantities
#'   available to RTMB's reporting and standard-error methods.
#' @keywords internal
.rtmb_likelihood <- function(parameters, data, correlation, correlation_order) {
  beta <- parameters$beta
  b <- parameters$b
  sd <- exp(parameters$log_sd)
  sigma <- exp(parameters$log_sigma)
  shape <- exp(parameters$log_shape)
  nu <- 1 + exp(parameters$log_nu)
  extra <- RTMB::plogis(parameters$extra_logit)
  # Correlation normalisation ensures unit diagonal before restoring the
  # subject standard deviations. Exponentiation keeps each scale positive.
  R <- correlation$corr(parameters$corr[correlation_order])
  Sigma <- R * outer(sd, sd)
  # RTMB evaluates one multivariate normal density for each ROW of its input.
  # Transpose b so that each row is a subject, retaining all q coefficients.
  # Weight the complete density, including its covariance determinant. These
  # are powers of densities, not inverse variances or additional priors.
  subject_density <- RTMB::dmvnorm(t(b), Sigma = Sigma, log = TRUE)
  nll <- -sum(data$subject_weight * subject_density)

  # Subject indices in saved specifications start at zero. R indexing starts
  # at one. Keep dimensions when a model has only an intercept or one subject.
  eta <- as.vector(data$X %*% beta) +
    RTMB::rowSums(data$Z * t(b[, data$subject + 1L, drop = FALSE]))
  mu <- .rtmb_inverse_link(eta, data$link)
  family <- data$family
  # Mixture and hurdle models share the corresponding positive-component
  # density. Branches depend only on the fixed family and observed responses,
  # never on an estimated parameter, so differentiation follows one model.
  component <- if (family %in% c(10L, 12L)) 1L else
    if (family %in% c(11L, 13L)) 4L else
      if (family == 14L) 5L else if (family == 15L) 7L else family
  y <- data$y
  log_density <- eta * 0
  log_zero <- eta * 0
  if (component == 0L) log_density <- RTMB::dnorm(y, mu, sigma, log = TRUE)
  if (component == 1L) {
    log_density <- RTMB::dpois(y, mu, log = TRUE)
    log_zero <- -mu
  }
  if (component == 2L) log_density <- if (data$link == 2L)
    RTMB::dbinom_robust(y, data$trials, eta, log = TRUE) else
      RTMB::dbinom(y, data$trials, mu, log = TRUE)
  if (component == 3L)
    log_density <- RTMB::dt((y - mu)/sigma, nu, log = TRUE) - log(sigma)
  if (component == 4L) {
    # Negative binomial size is shape, with variance mu + mu^2/shape. Its log
    # mean is eta because this component uses a log link. Work on log scales
    # to avoid losing accuracy for very small means or large shape values.
    log_density <- RTMB::dnbinom_robust(y, eta, 2*eta - parameters$log_shape, log = TRUE)
    log_zero <- -shape * RTMB::logspace_add(0, eta - parameters$log_shape)
  }
  positive <- y > 0
  # Hurdle Gamma and lognormal data include zeros. Evaluate their continuous
  # densities only at positive responses; the zero probability is added below.
  # Starting with an AD vector also retains derivatives during replacement.
  if (component == 5L)
    log_density[positive] <- RTMB::dgamma(y[positive], shape, scale = mu[positive]/shape, log = TRUE)
  if (component == 6L)
    log_density <- RTMB::dbeta(y, mu*shape, (1-mu)*shape, log = TRUE)
  if (component == 7L)
    log_density[positive] <- RTMB::dnorm(log(y[positive]), mu[positive], sigma, log = TRUE) - log(y[positive])
  if (component == 8L) {
    # The Weibull scale is derived from its response mean, as in brms.
    scale <- mu / exp(lgamma(1 + 1/shape))
    log_density <- RTMB::dweibull(y, shape, scale, log = TRUE)
  }
  if (component == 9L) log_density <- RTMB::dexp(y, 1/mu, log = TRUE)
  if (family == 16L) {
    # brms defines mu and sigma as the response mean and standard deviation.
    # Convert them to the location and scale of the standard skew density.
    alpha <- parameters$alpha
    delta <- alpha/sqrt(1+alpha^2)
    omega <- sigma/sqrt(1-2/pi*delta^2)
    location <- mu-omega*delta*sqrt(2/pi)
    log_density <- RTMB::dsn((y-location)/omega, alpha, log=TRUE)-log(omega)
  }
  if (family %in% c(17L,19L)) {
    # Rising-factorial expressions keep the beta-binomial finite when a
    # linked probability rounds to zero or one. Work with log shapes so that
    # their small-parameter limits retain derivatives in either tail.
    log_a <- parameters$log_shape+.rtmb_log_probability(eta,data$link)
    log_b <- parameters$log_shape+.rtmb_log_probability(eta,data$link,TRUE)
    total <- .rtmb_log_rising(parameters$log_shape,data$trials)
    log_density <- lchoose(data$trials,y)+.rtmb_log_rising(log_a,y)+
      .rtmb_log_rising(log_b,data$trials-y)-total
    log_zero <- .rtmb_log_rising(log_b,data$trials)-total
  }
  if (family == 18L) {
    log_density <- if (data$link == 2L) RTMB::dbinom_robust(y,data$trials,eta,log=TRUE) else
      RTMB::dbinom(y,data$trials,mu,log=TRUE)
    log_zero <- data$trials*.rtmb_log_probability(eta,data$link,TRUE)
  }
  if (family %in% 20:23) {
    thresholds <- .ordinal_thresholds(parameters$threshold, family)
    probabilities <- .ordinal_log_probabilities(eta, thresholds, family, data$link)
    log_density <- probabilities[cbind(seq_along(y),as.integer(y))]
    RTMB::REPORT(thresholds)
    RTMB::ADREPORT(thresholds)
  }
  if (family == 24L) {
    category_eta <- .category_predictor(data$X,data$Z,beta,
      b[,data$subject+1L,drop=FALSE],data$category_p,data$category_q)
    probabilities <- .categorical_log_probabilities(category_eta,data$category_index,data$reference_index)
    log_density <- probabilities[cbind(seq_along(y),as.integer(y))]
  }

  # Stable log probabilities avoid rounding a large logit to probability one.
  # Zero inflation includes both a structural zero and the component's zero;
  # a hurdle instead conditions the positive count density on a nonzero value.
  if (family %in% c(10:15,18L,19L)) {
    log_extra <- -RTMB::logspace_add(0, -parameters$extra_logit)
    log_remaining <- -RTMB::logspace_add(0, parameters$extra_logit)
    zero <- y == 0
    if (family %in% c(10L, 11L,18L,19L)) {
      log_density[zero] <- RTMB::logspace_add(log_extra, log_remaining + log_zero[zero])
      log_density[!zero] <- log_density[!zero] + log_remaining
    } else {
      log_density[zero] <- log_extra
      log_density[!zero] <- log_density[!zero] + log_remaining
      if (family %in% c(12L, 13L))
        log_density[!zero] <- log_density[!zero] - log(-expm1(log_zero[!zero]))
    }
  }
  nll <- nll - sum(data$obs_weight * log_density)

  # Report the same statistical quantities and in the same order as before.
  # REPORT supplies fitted values; ADREPORT supplies delta-method uncertainty.
  # Family parameters absent from the selected density are not AD-reported.
  RTMB::REPORT(b)
  RTMB::REPORT(Sigma)
  RTMB::REPORT(sigma)
  RTMB::REPORT(shape)
  RTMB::REPORT(nu)
  RTMB::REPORT(extra)
  RTMB::ADREPORT(beta)
  RTMB::ADREPORT(sd)
  RTMB::ADREPORT(Sigma)
  if (family %in% c(0L, 3L, 7L, 15L,16L)) RTMB::ADREPORT(sigma)
  if (family %in% c(4L, 5L, 6L, 8L, 11L, 13L, 14L,17L,19L)) RTMB::ADREPORT(shape)
  if (family == 3L) RTMB::ADREPORT(nu)
  if (family %in% c(10:15,18L,19L)) RTMB::ADREPORT(extra)
  if (family == 16L) {
    RTMB::REPORT(alpha)
    RTMB::ADREPORT(alpha)
  }
  nll
}
