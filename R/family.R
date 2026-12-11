#' Choose a response family and link
#'
#' Provides family specifications without requiring brms to be installed for
#' TMB estimation. brms family objects and ordinary R family objects can also
#' be passed directly to [dipme()]. A family specifies the observation density;
#' subject effects remain Gaussian under every response family.
#' @param family Family name: gaussian, student, poisson, bernoulli, binomial,
#'   negbinomial, Gamma, beta, lognormal, weibull or exponential. TMB also
#'   supports zero_inflated_poisson, zero_inflated_negbinomial, hurdle_poisson,
#'   hurdle_negbinomial, hurdle_gamma, hurdle_lognormal, skew_normal,
#'   beta_binomial, zero_inflated_binomial, zero_inflated_beta_binomial,
#'   cumulative, sratio, cratio, acat and categorical. `ordinal` is an alias
#'   for cumulative. Ordinal responses use ordered factors or consecutive
#'   positive integers; categorical responses use factors or such integers.
#' @param link Optional link name. Defaults to identity for Gaussian, Student-t,
#'   skew normal and lognormal; logit for binary, binomial, beta, ordinal and
#'   categorical responses; and log otherwise. Probability links include logit,
#'   probit, cloglog, cauchit, probit_approx and softit. Categorical models use
#'   logit. Gaussian, Student-t and skew normal also accept softplus, squareplus
#'   and bounded location links. Scale, precision, skewness and extra-zero
#'   probabilities are constant parameters for TMB.
#' @details TMB ordinal models have flexible thresholds, discrimination one and
#'   common regression slopes. Thresholds replace the fixed intercept. Categorical
#'   models use the first response level as reference, or `refcat` from a brms
#'   family object. Each non-reference category has its own regression and
#'   subject-effect covariance, independent of the other category blocks.
#'   The skew-normal predictor describes the response mean, and sigma is the
#'   response standard deviation, matching brms. All binomial families retain
#'   trial counts and return expected counts on the response scale.
#' @return A family object accepted by either fitting method.
#' @export
#' @examples
#' dipmix_family("negbinomial")
#' dipmix_family("bernoulli", "probit")
dipmix_family <- function(family, link = NULL) {
  if (inherits(family, "family_spec")) {
    original_link <- spec_named_link(family)
    if (!is.null(family$categories))
      dipmix_abort("Declare the response categories in the observed outcome for dipmix.")
    if (identical(family$family, "skew_normal") &&
        !identical(family$parameterisation, "mean_sd"))
      dipmix_abort("dipmix uses the response mean and SD for the skew-normal family.")
    if (is.null(link)) link <- original_link
    family <- family$family
  }
  family <- canonical_family(family)
  known <- c("gaussian", "student", "poisson", "bernoulli", "binomial",
             "negbinomial", "Gamma", "beta", "lognormal", "weibull", "exponential",
             "zero_inflated_poisson", "zero_inflated_negbinomial", "hurdle_poisson",
             "hurdle_negbinomial", "hurdle_gamma", "hurdle_lognormal",
             "skew_normal", "beta_binomial", "zero_inflated_binomial",
             "zero_inflated_beta_binomial", "cumulative", "sratio", "cratio", "acat", "categorical")
  if (!family %in% known) dipmix_abort("Unknown dipmix family; use a brms family object for other brms families.")
  if (is.null(link)) link <- if (family %in% c("gaussian", "student", "lognormal", "hurdle_lognormal", "skew_normal"))
    "identity" else if (family %in% c("bernoulli", "binomial", "beta", "beta_binomial",
      "zero_inflated_binomial", "zero_inflated_beta_binomial", "cumulative", "sratio", "cratio", "acat", "categorical")) "logit" else "log"
  functions <- dipmix_link(link)
  specification <- c(list(family = family, link = link), functions[c("linkfun", "linkinv", "mu.eta", "valideta")])
  if (family == "skew_normal") specification$parameterisation <- "mean_sd"
  structure(specification, class = "family_spec")
}

#' Match common family names to the names used by brms
#' @param name A family name.
#' @return A single canonical name.
#' @keywords internal
canonical_family <- function(name) {
  if (!is.character(name) || length(name) != 1L || is.na(name)) dipmix_abort("Supply a family object or name.")
  aliases <- c(normal = "gaussian", student_t = "student", negbin2 = "negbinomial",
    cumulative_logit = "cumulative", gamma = "Gamma", Beta = "beta", nbinom2 = "negbinomial",
    ordinal = "cumulative", skewnormal = "skew_normal", betabinomial = "beta_binomial")
  if (name %in% names(aliases)) unname(aliases[name]) else name
}

#' Check a TMB family and its observation values
#' @param family A family object or name.
#' @param y Numeric responses.
#' @param trials Number of trials per binomial observation.
#' @return Family and link numbers and a family object.
#' @keywords internal
.tmb_family <- function(family, y, trials) {
  if (is.character(family)) family <- dipmix_family(family)
  if (inherits(family, "family_spec")) {
    spec_named_link(family)
    if (identical(family$family, "skew_normal") &&
        !identical(family$parameterisation, "mean_sd"))
      dipmix_abort("dipmix uses the response mean and SD for the skew-normal family. Declare it with dipmix_family().")
    if (!is.null(family$categories))
      dipmix_abort("Declare the response categories in the observed outcome for dipmix.")
  }
  name <- canonical_family(family$family)
  families <- c("gaussian", "poisson", "bernoulli", "student", "negbinomial",
                "Gamma", "beta", "lognormal", "weibull", "exponential",
                "zero_inflated_poisson", "zero_inflated_negbinomial", "hurdle_poisson",
                "hurdle_negbinomial", "hurdle_gamma", "hurdle_lognormal",
                "skew_normal", "beta_binomial", "zero_inflated_binomial",
                "zero_inflated_beta_binomial", "cumulative", "sratio", "cratio", "acat", "categorical")
  code <- match(if (name == "binomial") "bernoulli" else name, families) - 1L
  if (is.na(code)) dipmix_abort("TMB does not yet support family ", name, "; use backend = 'brms'.")
  links <- c("identity", "log", "logit", "probit", "cloglog", "inverse", "sqrt", "cauchit",
             "probit_approx", "softplus", "squareplus", "softit")
  link <- match(family$link, links) - 1L
  allowed <- if (code == 24L) "logit" else
    if (code %in% c(2L, 6L, 17:23)) c("logit", "probit", "cloglog", "cauchit", "probit_approx", "softit") else
    if (code %in% c(0L, 3L, 16L)) c("identity", "log", "inverse", "softplus", "squareplus",
      "logit", "probit", "cloglog", "cauchit", "probit_approx", "softit") else
    if (code %in% c(7L, 15L)) c("identity", "log", "inverse") else "log"
  # A positive mean must remain positive for every Gaussian subject effect.
  # The log link guarantees this throughout the subject-effect integral.
  if (is.na(link) || !family$link %in% allowed)
    dipmix_abort("TMB family ", name, " supports links: ", collapse_text(allowed, ", "), ".")
  category_levels <- NULL
  if (code %in% 20:24) {
    if (code != 24L && is.factor(y) && !is.ordered(y))
      dipmix_abort("Ordinal outcomes must be ordered factors or consecutive positive integers.")
    if (is.factor(y)) {
      category_levels <- levels(y)
      if (any(tabulate(as.integer(y), length(category_levels)) == 0))
        dipmix_abort("Every response category must be observed; retain the same levels in bootstrap data.")
      y <- as.integer(y)
    } else {
      if (!is.numeric(y) || any(!is.finite(y)) || any(y != floor(y)) || any(y < 1))
        dipmix_abort("Category outcomes must be factors or consecutive positive integers.")
      category_levels <- as.character(seq_len(max(y)))
      if (!identical(sort(unique(as.integer(y))), seq_along(category_levels)))
        dipmix_abort("Every response category must be observed and numbered consecutively from one.")
    }
    if (length(category_levels) < 2L) dipmix_abort("At least two response categories are needed.")
    if (!is.null(family$refcat) && (length(family$refcat) != 1L || is.na(family$refcat) ||
        !as.character(family$refcat) %in% category_levels)) dipmix_abort("refcat must name an observed category.")
    if (!is.null(family$threshold) && !family$threshold %in% "flexible")
      dipmix_abort("TMB ordinal models currently use flexible thresholds.")
  }
  if (!is.numeric(y) || any(!is.finite(y))) dipmix_abort("Response values must be finite numbers.")
  if (code %in% c(1L, 4L, 10L, 11L, 12L, 13L) && (any(y < 0) || any(y != floor(y))))
    dipmix_abort("Count outcomes must be non-negative integers.")
  if (code %in% c(2L,17:19) && (any(y < 0) || any(y != floor(y)) || any(y > trials)))
    dipmix_abort("Binomial outcomes must be integers from 0 to the number of trials.")
  if (name == "bernoulli" && any(trials != 1)) dipmix_abort("Bernoulli observations have one trial.")
  if (code == 6L && any(y <= 0 | y >= 1)) dipmix_abort("Beta outcomes must lie strictly between zero and one.")
  if (code %in% c(5L, 7L, 8L) && any(y <= 0)) dipmix_abort("This family requires strictly positive outcomes.")
  if (code %in% c(9L, 14L, 15L) && any(y < 0)) dipmix_abort("Outcomes for this family must be non-negative.")
  # Only functions for the mean link are needed by R prediction methods.
  if (is.null(family$linkinv)) {
    functions <- dipmix_link(family$link)
    family <- c(family, functions[c("linkfun", "linkinv", "mu.eta", "valideta")])
  }
  family$family <- name
  list(code = code, link = link, family = family, y = y, category_levels = category_levels)
}

#' Form ordinary R links corresponding to the differentiated likelihood
#' @param link Name of a supported link.
#' @return Link functions and their derivatives.
#' @keywords internal
dipmix_link <- function(link) {
  if (!link %in% c("probit_approx", "softplus", "squareplus", "softit"))
    return(stats::make.link(link))
  # Follow brms's R prediction convention: approximate probit uses the exact
  # normal CDF here, while its differentiated likelihood uses Stan's cubic
  # logistic approximation. The other inverse links agree in both calculations.
  inverse <- if(link=="probit_approx") stats::pnorm else function(eta) .rtmb_inverse_link(eta, match(link,
    c("identity","log","logit","probit","cloglog","inverse","sqrt","cauchit",
      "probit_approx","softplus","squareplus","softit")) - 1L)
  forward <- switch(link,
    softplus = function(mu) mu + log(-expm1(-mu)),
    squareplus = function(mu) mu - 1/mu,
    softit = function(mu) { z <- mu/(1-mu); z + log(-expm1(-z)) },
    probit_approx = stats::qnorm)
  derivative <- function(eta) {
    if (link == "softplus") return(stats::plogis(eta))
    if (link == "squareplus") return((1 + eta/sqrt(eta^2 + 4))/2)
    if (link == "softit") return(stats::plogis(eta)/(1 + inverse(eta)/(1-inverse(eta)))^2)
    stats::dnorm(eta)
  }
  list(linkfun = forward, linkinv = inverse, mu.eta = derivative,
       valideta = function(eta) all(is.finite(eta)))
}
