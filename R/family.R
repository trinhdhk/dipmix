#' Choose a response family and link
#'
#' Provides family specifications without requiring brms to be installed for
#' TMB estimation. brms family objects and ordinary R family objects can also
#' be passed directly to [dipme()]. A family specifies the observation density;
#' subject effects remain Gaussian under every response family.
#' @param family Family name: gaussian, student, poisson, bernoulli, binomial,
#'   negbinomial, Gamma, beta, lognormal, weibull or exponential. TMB also
#'   supports zero_inflated_poisson, zero_inflated_negbinomial, hurdle_poisson,
#'   hurdle_negbinomial, hurdle_gamma and hurdle_lognormal.
#' @param link Optional link name. Defaults to identity for Gaussian, Student-t
#'   and lognormal, logit for binary, binomial and beta, and log otherwise.
#' @return A family object accepted by either fitting method.
#' @export
#' @examples
#' dipmix_family("negbinomial")
#' dipmix_family("bernoulli", "probit")
dipmix_family <- function(family, link = NULL) {
  family <- canonical_family(family)
  known <- c("gaussian", "student", "poisson", "bernoulli", "binomial",
             "negbinomial", "Gamma", "beta", "lognormal", "weibull", "exponential",
             "zero_inflated_poisson", "zero_inflated_negbinomial", "hurdle_poisson",
             "hurdle_negbinomial", "hurdle_gamma", "hurdle_lognormal")
  if (!family %in% known) stop("Unknown dipmix family; use a brms family object for other brms families.")
  if (is.null(link)) link <- if (family %in% c("gaussian", "student", "lognormal", "hurdle_lognormal"))
    "identity" else if (family %in% c("bernoulli", "binomial", "beta")) "logit" else "log"
  functions <- stats::make.link(link)
  structure(c(list(family = family, link = link), functions[c("linkfun", "linkinv", "mu.eta", "valideta")]),
            class = "family")
}

#' Match common family names to the names used by brms
#' @param name A family name.
#' @return A single canonical name.
#' @keywords internal
canonical_family <- function(name) {
  if (!is.character(name) || length(name) != 1L || is.na(name)) stop("Supply a family object or name.")
  aliases <- c(normal = "gaussian", gamma = "Gamma", Beta = "beta", nbinom2 = "negbinomial")
  if (name %in% names(aliases)) unname(aliases[name]) else name
}

#' Check a TMB family and its observation values
#' @param family A family object or name.
#' @param y Numeric responses.
#' @param trials Number of trials per binomial observation.
#' @return Family and link numbers and a family object.
#' @keywords internal
tmb_family <- function(family, y, trials) {
  if (is.character(family)) family <- dipmix_family(family)
  name <- canonical_family(family$family)
  families <- c("gaussian", "poisson", "bernoulli", "student", "negbinomial",
                "Gamma", "beta", "lognormal", "weibull", "exponential",
                "zero_inflated_poisson", "zero_inflated_negbinomial", "hurdle_poisson",
                "hurdle_negbinomial", "hurdle_gamma", "hurdle_lognormal")
  code <- match(if (name == "binomial") "bernoulli" else name, families) - 1L
  if (is.na(code)) stop("TMB does not yet support family ", name, "; use backend = 'brms'.")
  links <- c("identity", "log", "logit", "probit", "cloglog", "inverse", "sqrt", "cauchit")
  link <- match(family$link, links) - 1L
  allowed <- if (code %in% c(2L, 6L)) c("logit", "probit", "cloglog", "cauchit") else
    if (code %in% c(0L, 3L, 7L, 15L)) c("identity", "log", "inverse") else "log"
  # A positive mean must remain positive for every Gaussian subject effect.
  # The log link guarantees this throughout the subject-effect integral.
  if (is.na(link) || !family$link %in% allowed)
    stop("TMB family ", name, " supports links: ", paste(allowed, collapse = ", "), ".")
  if (!is.numeric(y) || any(!is.finite(y))) stop("Response values must be finite numbers.")
  if (code %in% c(1L, 4L, 10L, 11L, 12L, 13L) && (any(y < 0) || any(y != floor(y))))
    stop("Count outcomes must be non-negative integers.")
  if (code == 2L && (any(y < 0) || any(y != floor(y)) || any(y > trials)))
    stop("Binomial outcomes must be integers from 0 to the number of trials.")
  if (name == "bernoulli" && any(trials != 1)) stop("Bernoulli observations have one trial.")
  if (code == 6L && any(y <= 0 | y >= 1)) stop("Beta outcomes must lie strictly between zero and one.")
  if (code %in% c(5L, 7L, 8L) && any(y <= 0)) stop("This family requires strictly positive outcomes.")
  if (code %in% c(9L, 14L, 15L) && any(y < 0)) stop("Outcomes for this family must be non-negative.")
  # Only functions for the mean link are needed by R prediction methods.
  if (is.null(family$linkinv)) family <- dipmix_family(name, family$link)
  list(code = code, link = link, family = family)
}
