#' Combine posterior draws with equal contributions from each fit
#'
#' The values are an equal-weight posterior mixture, not artificially stretched
#' samples. The rubin attribute records the corrected moments. Use
#' [posterior_summary()] or [base::summary()] for Rubin-corrected standard errors and
#' intervals; a standard deviation calculated directly from these draws describes
#' the mixture instead. If fits contain different numbers of draws, evenly spaced
#' draws are retained from each fit up to the smallest available count.
#'
#' Combined TMB fits instead return stored normal draws from the corrected
#' parameter covariance, using brms names and scales. Their approximation
#' attribute records the corrected moments on the original fitted coordinates.
#' @param object A combined Bayesian fit or TMB fit with stored normal draws.
#' @param variables Parameter names; defaults to those selected in combine for
#'   Bayesian fits. TMB defaults to all stored draws, using brms parameter names.
#' @param ... Unused.
#' @return A posterior draws matrix with Rubin moments attached.
#' @export
posterior_draws.dipmix_combined <- function(object, variables = if (object$backend == "TMB") NULL else object$variables, ...) {
  if (object$backend == "TMB") return(posterior_draws.dipmix(object, variables = variables, ...))
  require_bayesian(object)
  if (length(list(...))) dipmix_abort("Use variables to select combined parameters.")
  if (!length(variables) || anyDuplicated(variables) || !all(variables %in% object$variables))
    dipmix_abort("variables must name distinct combined parameters.")
  draws <- lapply(object$fits, function(f) as.matrix(posterior_draws(f))[, variables, drop = FALSE])
  result <- posterior::as_draws_matrix(mix_posterior_draws(draws))
  moments <- lapply(draws, function(d) list(estimate = colMeans(d), covariance = stats::cov(d)))
  attr(result, "rubin") <- rubin_pool(lapply(moments, `[[`, "estimate"),
                                     lapply(moments, `[[`, "covariance"), if (is.null(object$reference)) NULL else
                                       object$pool$estimate[variables])
  result
}

#' Summarise a combined posterior with Rubin's rules
#'
#' For combined TMB fits, summarises stored draws from the corrected normal
#' likelihood approximation. Those summaries use simulated quantiles; the
#' usual model summary retains the analytic estimates and approximate t limits.
#' @param x A combined Bayesian fit or TMB fit with stored normal draws.
#' @param variables Parameter names, defaulting to those selected in combine
#'   for Bayesian fits. TMB uses brms names and defaults to all stored draws.
#' @param probs Lower and upper interval probabilities, symmetric about 0.5.
#' @param ... Unused for Bayesian combined fits. Robust summaries and posterior
#'   quantiles cannot be substituted for Rubin moments. For TMB, passed to
#'   brms::posterior_summary for the stored corrected normal draws.
#' @return Matrix of means, Rubin-corrected Est.Error and t interval limits.
#'   Degrees of freedom are attached as an attribute.
#' @exportS3Method brms::posterior_summary
#' @export
posterior_summary.dipmix_combined <- function(x, variables = if (x$backend == "TMB") NULL else x$variables, probs = c(.025, .975), ...) {
  if (x$backend == "TMB") return(posterior_summary.dipmix(x, variable = variables, probs = probs, ...))
  require_bayesian(x)
  if (length(list(...))) dipmix_abort("Combined posterior summaries use means, variances and t intervals.")
  if (!length(variables) || anyDuplicated(variables) || !all(variables %in% x$variables))
    dipmix_abort("variables must name distinct combined parameters.")
  if (length(probs) != 2L || any(!is.finite(probs)) || probs[1L] <= 0 ||
      probs[2L] >= 1 || probs[1L] >= .5 || abs(sum(probs)-1) > 1e-8)
    dipmix_abort("probs must give two symmetric interval probabilities between zero and one.")
  tab <- rubin_table(x$pool, diff(probs))[variables, , drop = FALSE]
  result <- tab[, c("Estimate", "Est.Error", "Lower", "Upper"), drop = FALSE]
  colnames(result)[3:4] <- sprintf("Q%s", label_text(format(100*probs, trim = TRUE)))
  attr(result, "df") <- tab[, "df"]
  result
}

#' Draw expected responses from combined Bayesian fits
#'
#' Combined TMB models evaluate their stored corrected normal draws directly,
#' instead of mixing component draws. Approximation information is attached.
#' @param object A combined Bayesian model or TMB fit with stored normal draws.
#' @param newdata Common prediction grid.
#' @param re_formula Subject effect choice.
#' @param trials Trial counts.
#' @param ... Arguments to the individual brms methods.
#' @return Equal-weight mixture draws. The rubin attribute contains marginal
#'   moment corrections on the response scale; use predict for transformed intervals.
#' @exportS3Method brms::posterior_epred
#' @export
posterior_epred.dipmix_combined <- function(object, newdata = NULL, re_formula = NA, trials = NULL, ...) {
  combined_posterior_prediction(object, "epred", newdata, re_formula, trials, ...)
}

#' Draw future responses from combined Bayesian fits
#'
#' Combined TMB models use their stored corrected normal parameter draws and
#' add response-family variation, rather than mixing component predictions.
#' @param object A combined Bayesian model or TMB fit with stored normal draws.
#' @param newdata Common prediction grid.
#' @param re_formula Subject effect choice.
#' @param trials Trial counts.
#' @param ... Arguments to the individual brms methods.
#' @return Equal-weight posterior predictive mixture draws, including outcome
#'   variation. These are not Rubin confidence draws for the expected response.
#' @exportS3Method brms::posterior_predict
#' @export
posterior_predict.dipmix_combined <- function(object, newdata = NULL, re_formula = NA, trials = NULL, ...) {
  combined_posterior_prediction(object, "predict", newdata, re_formula, trials, ...)
}

#' Draw linear predictors from combined Bayesian fits
#'
#' Combined TMB models evaluate their stored corrected normal draws directly.
#' @param object A combined Bayesian model or TMB fit with stored normal draws.
#' @param transform Whether to apply the inverse link.
#' @param newdata Common prediction grid.
#' @param re_formula Subject effect choice.
#' @param trials Trial counts.
#' @param ... Arguments to the individual brms methods.
#' @return Equal-weight mixture draws with marginal Rubin moments attached.
#' @exportS3Method brms::posterior_linpred
#' @export
posterior_linpred.dipmix_combined <- function(object, transform = FALSE, newdata = NULL,
                                             re_formula = NA, trials = NULL, ...) {
  combined_posterior_prediction(object, "linpred", newdata, re_formula, trials, transform = transform, ...)
}

#' Obtain a mixture of posterior predictions
#' @param object A combined Bayesian model.
#' @param method Prediction method name.
#' @param newdata Common prediction data.
#' @param re_formula Subject effect choice.
#' @param trials Trial counts.
#' @param ... Individual prediction arguments.
#' @return Mixed draws, with marginal Rubin moments for expected predictions.
#' @keywords internal
combined_posterior_prediction <- function(object, method, newdata, re_formula, trials, ...) {
  if (object$backend == "TMB") return(tmb_draw_prediction(object,
    switch(method, epred = "posterior_epred", predict = "posterior_predict", linpred = "posterior_linpred"),
    newdata, re_formula, trials, ...))
  require_bayesian(object)
  check_prediction(re_formula, .95)
  original <- is.null(newdata)
  newdata <- combined_prediction_data(object, newdata)
  if (original && is.null(trials)) trials <- attr(newdata, "dipmix_trials")
  fun <- switch(method, epred = posterior_epred, predict = posterior_predict, linpred = posterior_linpred)
  draws <- lapply(object$fits, function(f) fun(f, newdata = newdata,
                    re_formula = re_formula, trials = trials, ...))
  result <- mix_posterior_draws(draws)
  if (method != "predict") {
    # Only expected predictions receive Rubin moment summaries. Predictive draws
    # already contain future observation variation; that is a different target.
    matrices <- lapply(draws, function(d) matrix(d, nrow = dim(d)[1L]))
    attr(result, "rubin") <- rubin_pool(lapply(matrices, colMeans),
      lapply(matrices, function(d) apply(d, 2L, stats::var)), if (is.null(object$reference)) NULL else {
        ref <- fun(object$reference, newdata = newdata, re_formula = re_formula, trials = trials, ...)
        check_draw_dimensions(list(draws[[1L]], ref))
        colMeans(matrix(ref, nrow = dim(ref)[1L]))
      })
  }
  result
}

#' Check that posterior predictions describe the same quantities
#' @param draws List of draw matrices or arrays.
#' @return Invisibly NULL, or an error for different dimensions or category names.
#' @keywords internal
check_draw_dimensions <- function(draws) {
  target <- dim(draws[[1L]])[-1L]
  labels <- dimnames(draws[[1L]])[-1L]
  if (!length(target) || !all(vapply(draws, function(d)
    identical(dim(d)[-1L], target) && identical(dimnames(d)[-1L], labels) && dim(d)[1L] >= 2L,
    logical(1)))) dipmix_abort("Posterior draws must describe the same observations and categories, with at least two draws per fit.")
  invisible(NULL)
}

#' Mix equal numbers of draws while preserving observation and category dimensions
#' @param draws List of posterior draw matrices or arrays.
#' @return Matrix or array with equal contributions from every fit.
#' @keywords internal
mix_posterior_draws <- function(draws) {
  check_draw_dimensions(draws)
  counts <- vapply(draws, function(d) dim(d)[1L], integer(1))
  n <- min(counts)
  selected <- lapply(draws, function(d) {
    # Deterministic spacing avoids changing the user's random-number state and
    # spreads retained draws over the entire available sequence in each fit.
    index <- round(seq(1, dim(d)[1L], length.out = n))
    matrix(d, nrow = dim(d)[1L])[index, , drop = FALSE]
  })
  result <- do.call(rbind, selected)
  dimensions <- dim(draws[[1L]])[-1L]
  labels <- dimnames(draws[[1L]])[-1L]
  array(result, c(n*length(draws), dimensions),
        dimnames = c(list(NULL), if (is.null(labels)) rep(list(NULL), length(dimensions)) else labels))
}
