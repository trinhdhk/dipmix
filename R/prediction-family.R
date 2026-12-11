#' Prepare prediction data and trial counts
#' @param object A fitted model.
#' @param newdata Optional prediction data.
#' @param trials Optional new trial counts.
#' @return Prediction data with trial counts recorded as an attribute.
#' @keywords internal
prediction_data <- function(object, newdata, trials = NULL) {
  original <- is.null(newdata)
  if (original) newdata <- object$data[order(object$weights$order), , drop = FALSE]
  counts <- if (!is.null(trials)) trial_vector(trials, newdata) else
    if (!is.null(object$trial_source)) trial_vector(object$trial_source, newdata) else
      if (original) object$trial_values[order(object$weights$order)] else rep(1, nrow(newdata))
  if (any(counts != floor(counts))) dipmix_abort("trials must be non-negative integers.")
  if (!original && is.null(trials) && is.null(object$trial_source) &&
      object$trial_argument && any(object$trial_values != 1))
    dipmix_abort("Supply trials for new binomial observations.")
  if (object$backend == "brms" && !is.null(trials) && !is.null(object$trial_source))
    newdata[[object$trial_source]] <- counts
  if (object$backend == "brms" && object$trial_argument) newdata$.dipmix_trials <- counts
  attr(newdata, "dipmix_trials") <- counts
  newdata
}

#' Compute a TMB response mean
#' @param object A fitted model.
#' @param eta Conditional linear predictor.
#' @param trials Binomial trial counts.
#' @param parameters Estimated parameters, or perturbed values for derivatives.
#' @return Expected outcomes at the specified subject effects.
#' @keywords internal
.tmb_response <- function(object, eta, trials, parameters) {
  code <- object$design$family_code
  mu <- object$family$linkinv(eta)
  get <- function(name, fallback) {
    position <- which(names(parameters) == name)
    if (length(position)) parameters[position] else fallback
  }
  sigma <- exp(get("log_sigma", log(object$fit$sigma)))
  shape <- exp(get("log_shape", log(object$fit$shape)))
  extra <- stats::plogis(get("extra_logit", stats::qlogis(object$fit$extra)))
  # Lognormal's location is E[log(y)], so E[y] also depends on sigma.
  if (code %in% c(7L, 15L)) mu <- exp(mu + sigma^2/2)
  if (code %in% c(2L,17:19)) mu <- trials * mu
  if (code %in% c(10L, 11L, 14L, 15L,18L,19L)) mu <- (1-extra)*mu
  if (code == 12L) mu <- (1-extra)*mu / (-expm1(-mu))
  if (code == 13L) mu <- (1-extra)*mu / (-expm1(-shape*log1p(mu/shape)))
  mu
}

#' Read the numbers of binomial trials
#' @param x A column name or a numeric vector.
#' @param data Observation data.
#' @return One non-negative integer per observation.
#' @keywords internal
trial_vector <- function(x,data) {
  if (is.character(x) && length(x)==1L) {
    if (!x %in% names(data)) dipmix_abort("trials column was not found.")
    x <- data[[x]]
  }
  if (!is.numeric(x) || length(x)!=nrow(data) || anyNA(x) ||
      any(!is.finite(x)) || any(x<0) || any(x!=floor(x)))
    dipmix_abort("trials must contain finite non-negative integers, one per row.")
  as.numeric(x)
}

#' Summarise scalar or category-specific posterior prediction draws
#' @param draws A draws by observations matrix, or a draws by observations by
#'   categories array from brms.
#' @param interval Whether confidence limits are specified.
#' @param level Interval probability.
#' @return Mean predictions, preserving category dimensions where present.
#' @keywords internal
summarise_prediction_draws <- function(draws, interval, level) {
  dimensions <- dim(draws)
  if (is.null(dimensions) || length(dimensions) < 2L) dipmix_abort("Prediction draws must include observations.")
  shape <- dimensions[-1L]
  # Flatten only while summarising draws. Restore the category dimensions so
  # probabilities from different categories are never averaged together.
  matrix_draws <- matrix(draws, nrow = dimensions[1L])
  mean <- colMeans(matrix_draws)
  labels <- dimnames(draws)[-1L]
  if (interval == "none") {
    if (length(shape) == 1L) return(mean)
    return(array(mean, shape, dimnames = labels))
  }
  limits <- apply(matrix_draws, 2L, stats::quantile, probs = c((1-level)/2, (1+level)/2))
  if (length(shape) == 1L) return(cbind(fit = mean, lower = limits[1L, ], upper = limits[2L, ]))
  array(c(mean, limits[1L, ], limits[2L, ]), c(shape, 3L),
        dimnames = c(if (is.null(labels)) rep(list(NULL), length(shape)) else labels,
                     list(c("fit", "lower", "upper"))))
}
