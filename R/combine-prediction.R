#' Predict from a combined model using Rubin's rules
#'
#' Predictions are computed separately for every fit before pooling. Positive
#' means are pooled on the log scale and probabilities on the logit scale;
#' category probabilities use the identity scale, with limits clipped to zero and one;
#' other means and linear predictors use the identity scale. Estimates and
#' intervals are then returned on the specified scale. Thus a pooled positive
#' estimate is the geometric mean of the component estimates. For Bayesian
#' fits, within-fit uncertainty is the posterior variance of the expected
#' response, with the delta method for a transformed pooling scale.
#'
#' If newdata is omitted and a reference is present, its original data supply
#' the prediction grid. Without a reference, predictions require identical
#' original predictor data or an explicit common grid.
#' TMB predictions with fitted subject effects do not include their uncertainty
#' and are therefore not offered for combined fits.
#' @param object A combined dipmix model.
#' @param newdata Common prediction data.
#' @param re_formula NA for zero subject effects; NULL for fitted effects in brms.
#' @param type Response means or linear predictors.
#' @param interval None or confidence.
#' @param level Interval probability.
#' @param trials Trial counts; see [predict.dipmix()].
#' @param simulate Return predictive draws as in [predict.dipmix()]. Combined
#'   TMB fits require their own stored draws from the corrected covariance.
#' @param ... Further Bayesian prediction arguments.
#' @return Pooled predictions with the same shape as single-fit predictions.
#'   The rubin attribute contains pooling-scale estimates, variances and degrees
#'   of freedom. Limits describe expected responses, not future observations.
#' @export
predict.dipmix_combined <- function(object, newdata = NULL, re_formula = NA,
                                    type = c("response", "link"),
                                    interval = c("none", "confidence"), level = .95,
                                    trials = NULL, simulate = FALSE, ...) {
  type <- match.arg(type)
  interval <- match.arg(interval)
  if (!is.logical(simulate) || length(simulate) != 1L || is.na(simulate)) dipmix_abort("simulate must be TRUE or FALSE.")
  if (simulate) return(if (type == "response")
    posterior_predict(object, newdata = newdata, re_formula = re_formula, trials = trials, ...) else
    posterior_linpred(object, newdata = newdata, re_formula = re_formula, trials = trials, ...))
  check_prediction(re_formula, level)
  original <- is.null(newdata)
  newdata <- combined_prediction_data(object, newdata)
  if (original && is.null(trials)) trials <- attr(newdata, "dipmix_trials")
  if (object$backend == "TMB") {
    if (length(list(...))) dipmix_abort("TMB predictions do not accept further arguments.")
    if (is.null(re_formula)) dipmix_abort("Combined TMB predictions require re_formula = NA.")
    moments <- lapply(object$fits, function(f) {
      d <- prediction_data(f, newdata, trials)
      tmb_prediction_moments(f, d, re_formula, type)
    })
    shape <- if (is.null(dim(moments[[1L]]$mean))) nrow(newdata) else dim(moments[[1L]]$mean)
    labels <- if (is.null(dim(moments[[1L]]$mean))) list(NULL) else dimnames(moments[[1L]]$mean)
  } else {
    draws <- lapply(object$fits, function(f) {
      if (type == "response") posterior_epred(f, newdata = newdata,
        re_formula = re_formula, trials = trials, ...) else
        posterior_linpred(f, newdata = newdata, re_formula = re_formula, trials = trials, ...)
    })
    shape <- dim(draws[[1L]])[-1L]
    labels <- dimnames(draws[[1L]])[-1L]
    check_draw_dimensions(draws)
    data <- prediction_data(object$fits[[1L]], newdata, trials)
    moments <- lapply(draws, bayesian_prediction_moments, object = object,
                      data = data, type = type)
  }
  reference <- NULL
  if (!is.null(object$reference)) {
    f <- object$reference
    if (object$backend == "TMB") {
      reference <- tmb_prediction_moments(f, prediction_data(f, newdata, trials), re_formula, type)$estimate
    } else {
      ref_draws <- if (type == "response") posterior_epred(f, newdata = newdata,
        re_formula = re_formula, trials = trials, ...) else
        posterior_linpred(f, newdata = newdata, re_formula = re_formula, trials = trials, ...)
      check_draw_dimensions(list(draws[[1L]], ref_draws))
      reference <- bayesian_prediction_moments(ref_draws, object, data, type)$estimate
    }
  }
  pooled <- rubin_pool(lapply(moments, `[[`, "estimate"),
                       lapply(moments, `[[`, "variance"), reference)
  table <- rubin_table(pooled, level)
  inverse <- moments[[1L]]$inverse
  fitted <- inverse(table[, "Estimate"])
  if (interval == "none") {
    result <- if (length(shape) == 1L) fitted else array(fitted, shape, dimnames = labels)
  } else {
    lower <- inverse(table[, "Lower"])
    upper <- inverse(table[, "Upper"])
    result <- if (length(shape) == 1L) cbind(fit = fitted, lower = lower, upper = upper) else
      array(c(fitted, lower, upper), c(shape, 3L), dimnames = c(labels, list(c("fit", "lower", "upper"))))
  }
  attr(result, "rubin") <- pooled
  result
}

#' Choose a common prediction grid for combined fits
#' @param object A combined fit.
#' @param newdata Optional common data.
#' @return Common prediction data.
#' @keywords internal
combined_prediction_data <- function(object, newdata) {
  if (!is.null(newdata)) return(newdata)
  # A reference fixes the point-estimate trajectory and therefore also supplies
  # the default prediction grid. Evaluate every repeat on that same grid, even
  # if its supplied dataset had a different row order.
  if (!is.null(object$reference)) return(prediction_data(object$reference, NULL))
  frames <- lapply(object$fits, function(f) prediction_data(f, NULL))
  # Responses and selection weight columns may differ across bootstrap repeats. Only
  # the columns used by the statistical model need agree for a common prediction.
  formula <- object$formula
  if (inherits(formula, "brmsformula")) {
    auxiliary <- unique(unlist(lapply(formula$pforms, all.vars)))
    formula <- formula$formula
  } else auxiliary <- character()
  response <- all.vars(formula[[2L]])[1L]
  predictors <- setdiff(unique(c(all.vars(formula), auxiliary, object$id, object$time,
                                object$trial_source)), response)
  relevant <- function(d) {
    d <- d[, intersect(predictors, names(d)), drop = FALSE]
    rownames(d) <- NULL
    attributes(d)$dipmix_trials <- NULL
    d
  }
  if (!all(vapply(frames, function(d) identical(relevant(d), relevant(frames[[1L]])) &&
      identical(attr(d, "dipmix_trials"), attr(frames[[1L]], "dipmix_trials")), logical(1))))
    dipmix_abort("Supply common newdata when the component data differ.")
  frames[[1L]]
}

#' Obtain Bayesian prediction moments on a suitable pooling scale
#' @param draws Posterior prediction draws.
#' @param object A combined model.
#' @param data Prepared prediction data.
#' @param type Response or link.
#' @return Estimate, marginal variance and inverse transformation.
#' @keywords internal
bayesian_prediction_moments <- function(draws, object, data, type) {
  values <- matrix(draws, nrow = dim(draws)[1L])
  mean <- colMeans(values)
  variance <- apply(values, 2L, stats::var)
  family <- object$family$family
  # Pool category probabilities arithmetically to retain a sum of one. These
  # marginal normal intervals are clipped to the probability range; they are
  # not a simultaneous confidence region for the category vector.
  if (type == "response" && family %in% c("categorical", "cumulative", "sratio", "cratio", "acat"))
    return(list(estimate = mean, variance = variance,
                inverse = function(x) pmin(1, pmax(0, x))))
  probability <- type == "response" && family %in%
    c("bernoulli", "binomial", "beta", "zero_one_inflated_beta", "categorical", "cumulative", "sratio", "cratio", "acat")
  positive <- type == "response" && (object$family$link == "log" || family %in%
    c("poisson", "negbinomial", "Gamma", "lognormal", "weibull", "exponential",
      "zero_inflated_poisson", "zero_inflated_negbinomial", "hurdle_poisson",
      "hurdle_negbinomial", "hurdle_gamma", "hurdle_lognormal", "inverse.gaussian"))
  maximum <- if (family == "binomial") attr(data, "dipmix_trials") else 1
  if (probability) {
    p <- mean / maximum
    if (any(p <= 0 | p >= 1)) dipmix_abort("Probability pooling requires means strictly between zero and one.")
    # Transform each fitted posterior mean; the delta method translates the
    # uncertainty of that mean to the logit scale without changing any draws.
    return(list(estimate = stats::qlogis(p), variance = variance / (maximum*p*(1-p))^2,
                inverse = function(x) maximum*stats::plogis(x)))
  }
  if (positive) {
    if (any(mean <= 0)) dipmix_abort("Log-scale pooling requires positive means.")
    return(list(estimate = log(mean), variance = variance / mean^2, inverse = exp))
  }
  list(estimate = mean, variance = variance, inverse = identity)
}

#' Plot a combined predicted trajectory
#' @param x A combined dipmix model.
#' @param newdata Prediction grid, defaulting to common fitted data.
#' @param ... Prediction and display arguments, including `group`,
#'   `re_formula`, `level` and `category`.
#' @return A ggplot object with Rubin-corrected limits.
#' @export
plot.dipmix_combined <- function(x, newdata = NULL, ...) {
  original <- is.null(newdata)
  grid <- combined_prediction_data(x, newdata)
  arguments <- list(...)
  if (original && is.null(arguments$trials)) arguments$trials <- attr(grid, "dipmix_trials")
  do.call(conditional_grid, c(list(object = x, newdata = grid), arguments))
}
