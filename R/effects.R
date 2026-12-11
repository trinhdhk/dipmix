#' @name fixef
#' @rdname fixef.dipmix
#' @aliases fixef
#' @importFrom nlme fixef
#' @export fixef
NULL

#' Extract fixed effects from a double weighted model
#'
#' Bayesian fits use [brms::fixef()]. TMB summaries have the same columns:
#' `Estimate`, `Est.Error` and two interval limits named by their probabilities.
#' TMB estimates maximise the weighted marginal likelihood; their errors and
#' limits use its Hessian and a normal approximation. They are not posterior
#' summaries. TMB coefficient names follow the R design matrix, including
#' `(Intercept)`.
#'
#' Combined fits retain the main fit's estimates when supplied and use the
#' Rubin bootstrap variance \out{$T=W+(1+1/B)\,V_B$}, with approximate t limits.
#' For Bayesian combined fits, `summary = FALSE` returns an equal-weight mixture
#' of component draws with corrected moments in its `rubin` attribute. For TMB,
#' it returns a named estimate vector, with that attribute for combined fits.
#' No posterior samples are generated for TMB.
#' @param object A fitted dipmix model, including a combined bootstrap fit.
#' @param summary Whether to return estimates, errors and intervals.
#' @param robust Bayesian median and median absolute deviation summaries. Only
#'   FALSE is supported for TMB and combined fits.
#' @param probs Two increasing interval probabilities strictly between zero and
#'   one. Combined fits require symmetric probabilities.
#' @param pars Optional coefficient names, in the requested order for TMB.
#' @param ... Further brms arguments. Unused for TMB and combined fits.
#' @return A coefficient by summary matrix. Without a summary, a posterior
#'   draws matrix for brms or a named estimate vector for TMB.
#' @examples
#' d <- simulate_dipmix(40, 4, seed = 12)
#' fit <- dipme(y ~ time + (1 + time | id), d, "id", "time",
#'               weights = rep(1, nrow(d)), backend = "TMB")
#' fixef(fit)
#' fixef(fit, summary = FALSE)
#' @export
fixef.dipmix <- function(object, summary = TRUE, robust = FALSE,
                         probs = c(.025, .975), pars = NULL, ...) {
  if (object$backend == "brms")
    return(brms::fixef(object$fit, summary = summary, robust = robust,
                       probs = probs, pars = pars, ...))
  check_effect_arguments(summary, robust, probs, list(...))
  p <- ncol(object$design$X)
  estimate <- stats::setNames(object$fit$coefficients[seq_len(p)], colnames(object$design$X))
  index <- effect_indices(names(estimate), pars)
  if (!summary) return(estimate[index])
  effect_table(estimate[index], sqrt(diag(object$fit$vcov)[seq_len(p)])[index], probs)
}

#' @rdname fixef.dipmix
#' @export
fixef.dipmix_combined <- function(object, summary = TRUE, robust = FALSE,
                                  probs = c(.025, .975), pars = NULL, ...) {
  check_effect_arguments(summary, robust, probs, list(...), combined = TRUE)
  if (object$backend == "brms") {
    values <- lapply(object$fits, function(f) fixef(f, summary = FALSE, pars = pars))
    check_draw_dimensions(values)
    estimates <- lapply(values, colMeans)
    covariances <- lapply(values, stats::cov)
    reference <- if (is.null(object$reference)) NULL else
      colMeans(fixef(object$reference, summary = FALSE, pars = pars))
  } else {
    # Recover all fixed effects even when combine() selected other parameters.
    # The component fits retain their full Hessian covariance matrices.
    estimates <- lapply(object$fits, fixef, summary = FALSE, pars = pars)
    if (!all(vapply(estimates, function(x) identical(names(x), names(estimates[[1L]])), logical(1))))
      stop("Fixed effects must have the same coefficient names and order.")
    covariances <- lapply(object$fits, function(f) {
      index <- match(names(estimates[[1L]]), colnames(f$design$X))
      result <- f$fit$vcov[index, index, drop = FALSE]
      dimnames(result) <- list(names(estimates[[1L]]), names(estimates[[1L]]))
      result
    })
    reference <- if (is.null(object$reference)) NULL else
      fixef(object$reference, summary = FALSE, pars = pars)
  }
  pool <- rubin_pool(estimates, covariances, reference)
  if (summary) result <- effect_pool_table(pool, probs) else
    result <- if (object$backend == "brms") mix_posterior_draws(values) else pool$estimate
  attr(result, "rubin") <- pool
  result
}

#' @name ranef
#' @rdname ranef.dipmix
#' @aliases ranef
#' @importFrom nlme ranef
#' @export ranef
NULL

#' Extract subject effects from a double weighted model
#'
#' Bayesian fits use [brms::ranef()]. TMB returns the same summary arrangement:
#' a list named by the grouping variable, containing subject by summary by
#' coefficient arrays. Estimates are conditional modes of \out{$b_i$}.
#' Standard errors use [TMB::sdreport()], including uncertainty from estimating
#' fixed effects and covariance parameters. Normal limits approximate subject
#' effect uncertainty; they do not describe variation across new subjects.
#'
#' With `summary = FALSE`, TMB returns subject by coefficient matrices of modes;
#' brms returns draw by subject by coefficient arrays. Combined fits align
#' subjects by their labels, require the same subjects and coefficients, and
#' correct each marginal variance by the Rubin bootstrap adaptation. Their
#' `rubin` attribute records the corrected marginal moments. It does not contain
#' the joint covariance between different subjects. Limits are approximate t
#' limits. Raw Bayesian mixtures keep their original spread.
#' @param object A fitted dipmix model, including a combined bootstrap fit.
#' @param summary Whether to return estimates, errors and intervals.
#' @param robust See [fixef.dipmix()].
#' @param probs See [fixef.dipmix()].
#' @param pars Optional subject coefficient names.
#' @param groups Optional grouping variable names.
#' @param ... Further brms arguments. Unused for TMB and combined fits.
#' @return A named list of arrays, or matrices of modes for unsummarised TMB fits.
#' @examples
#' d <- simulate_dipmix(40, 4, seed = 12)
#' fit <- dipme(y ~ time + (1 + time | id), d, "id", "time",
#'               weights = rep(1, nrow(d)), backend = "TMB")
#' ranef(fit)
#' ranef(fit, summary = FALSE)
#' @export
ranef.dipmix <- function(object, summary = TRUE, robust = FALSE,
                         probs = c(.025, .975), pars = NULL, groups = NULL, ...) {
  if (object$backend == "brms")
    return(brms::ranef(object$fit, summary = summary, robust = robust,
                       probs = probs, pars = pars, groups = groups, ...))
  check_effect_arguments(summary, robust, probs, list(...))
  if (!is.null(groups) && !object$id %in% groups) return(list())
  labels <- colnames(object$design$Z)
  index <- effect_indices(labels, pars)
  estimate <- t(object$fit$modes)
  dimnames(estimate) <- list(object$weights$labels, labels)
  estimate <- estimate[, index, drop = FALSE]
  if (!summary) return(stats::setNames(list(estimate), object$id))
  se <- object$fit$mode_se
  if (is.null(se)) {
    # Older saved fits did not store subject errors. Evaluate their existing
    # estimates again without optimisation, using the same weighted objective.
    obj <- make_tmb_object(object$specification)
    obj$fn(object$fit$coefficients)
    report <- TMB::sdreport(obj, par.fixed = object$fit$coefficients)
    se <- matrix(base::summary(report, "random")[, "Std. Error"], nrow = length(labels))
  }
  se <- t(se)[, index, drop = FALSE]
  result <- effect_array(estimate, se, probs)
  stats::setNames(list(result), object$id)
}

#' @rdname ranef.dipmix
#' @export
ranef.dipmix_combined <- function(object, summary = TRUE, robust = FALSE,
                                  probs = c(.025, .975), pars = NULL, groups = NULL, ...) {
  check_effect_arguments(summary, robust, probs, list(...), combined = TRUE)
  values <- lapply(object$fits, ranef, summary = TRUE, pars = pars, groups = groups)
  reference <- if (is.null(object$reference)) NULL else
    ranef(object$reference, summary = TRUE, pars = pars, groups = groups)
  template <- if (is.null(reference)) values[[1L]] else reference
  if (!all(vapply(values, function(x) setequal(names(x), names(template)), logical(1))))
    stop("Subject effects must describe the same groups.")
  result <- corrected <- template
  for (group in names(template)) {
    labels <- dimnames(template[[group]])[[1L]]
    coefficients <- dimnames(template[[group]])[[3L]]
    # Align by subject and coefficient names before calculating between-repeat
    # variation; position alone is unsafe when a bootstrap dataset is reordered.
    aligned <- lapply(values, function(x) {
      a <- x[[group]]
      if (!setequal(dimnames(a)[[1L]], labels) || !setequal(dimnames(a)[[3L]], coefficients))
        stop("Subject effects require the same subject and coefficient labels.")
      a[labels, , coefficients, drop = FALSE]
    })
    names <- as.vector(outer(labels, coefficients, paste, sep = ":"))
    estimates <- lapply(aligned, function(a) stats::setNames(as.vector(a[, "Estimate", , drop = FALSE]), names))
    variances <- lapply(aligned, function(a) stats::setNames(as.vector(a[, "Est.Error", , drop = FALSE])^2, names))
    centre <- if (is.null(reference)) NULL else stats::setNames(
      as.vector(reference[[group]][, "Estimate", , drop = FALSE]), names)
    pool <- rubin_pool(estimates, variances, centre)
    corrected[[group]] <- pool
    table <- effect_pool_table(pool, probs)
    if (summary) {
      # R stores subjects fastest, followed by coefficients. Restore the brms
      # arrangement with the summary dimension between these two dimensions.
      result[[group]] <- aperm(array(table, c(length(labels), length(coefficients), 4L),
        dimnames = list(labels, coefficients, colnames(table))), c(1L, 3L, 2L))
    } else if (object$backend == "TMB") {
      result[[group]] <- matrix(pool$estimate, length(labels), length(coefficients),
                                dimnames = list(labels, coefficients))
    } else {
      draws <- lapply(object$fits, function(f) {
        a <- ranef(f, summary = FALSE, pars = pars, groups = groups)[[group]]
        a[, labels, coefficients, drop = FALSE]
      })
      result[[group]] <- mix_posterior_draws(draws)
    }
  }
  attr(result, "rubin") <- corrected
  result
}

#' Check effect summary choices
#' @param summary Whether to summarise effects.
#' @param robust Whether to use robust summaries.
#' @param probs Interval probabilities.
#' @param arguments Extra arguments.
#' @param combined Whether symmetric t intervals are needed.
#' @return Invisibly NULL, or an informative error.
#' @keywords internal
check_effect_arguments <- function(summary, robust, probs, arguments, combined = FALSE) {
  if (!is.logical(summary) || length(summary) != 1L || is.na(summary))
    stop("summary must be TRUE or FALSE.")
  if (!identical(robust, FALSE)) stop("TMB and combined effects require robust = FALSE.")
  if (!is.numeric(probs) || length(probs) != 2L || any(!is.finite(probs)) ||
      probs[1L] <= 0 || probs[2L] >= 1 || probs[1L] >= probs[2L])
    stop("probs must give two increasing probabilities between zero and one.")
  if (combined && (probs[1L] >= .5 || abs(sum(probs)-1) > 1e-8))
    stop("Combined effects require symmetric probabilities.")
  if (length(arguments)) stop("No further TMB or combined effect arguments are supported.")
  invisible(NULL)
}

#' Select effect coefficients by name
#' @param labels Available coefficient names.
#' @param pars Optional requested names.
#' @return Selected integer positions.
#' @keywords internal
effect_indices <- function(labels, pars) {
  if (is.null(pars)) return(seq_along(labels))
  if (!is.character(pars) || !length(pars) || anyNA(pars) || anyDuplicated(pars) ||
      !all(pars %in% labels)) stop("pars must name distinct fitted coefficients.")
  match(pars, labels)
}

#' Arrange normal approximation summaries of effects
#' @param estimate Named estimates.
#' @param se Standard errors.
#' @param probs Interval probabilities.
#' @return A four-column summary matrix.
#' @keywords internal
effect_table <- function(estimate, se, probs) {
  result <- cbind(Estimate = estimate, Est.Error = se,
    estimate + stats::qnorm(probs[1L])*se, estimate + stats::qnorm(probs[2L])*se)
  colnames(result)[3:4] <- paste0("Q", format(100*probs, trim = TRUE))
  result
}

#' Arrange Rubin-corrected summaries of effects
#' @param pool Corrected moments.
#' @param probs Symmetric interval probabilities.
#' @return A four-column summary matrix.
#' @keywords internal
effect_pool_table <- function(pool, probs) {
  result <- rubin_table(pool, diff(probs))[, c("Estimate", "Est.Error", "Lower", "Upper"), drop = FALSE]
  colnames(result)[3:4] <- paste0("Q", format(100*probs, trim = TRUE))
  result
}

#' Arrange subject effect summaries as brms arrays
#' @param estimate Subject by coefficient estimates.
#' @param se Subject by coefficient standard errors.
#' @param probs Interval probabilities.
#' @return A subject by summary by coefficient array.
#' @keywords internal
effect_array <- function(estimate, se, probs) {
  table <- effect_table(as.vector(estimate), as.vector(se), probs)
  aperm(array(table, c(dim(estimate), 4L),
    dimnames = c(dimnames(estimate), list(colnames(table)))), c(1L, 3L, 2L))
}

#' Extract the covariance of fixed effects
#'
#' For TMB, returns the inverse marginal likelihood Hessian restricted to fixed
#' regression coefficients. `full = TRUE` includes log scales and unrestricted
#' correlation coordinates, named as in combined-fit pooling. Bayesian fits use
#' [brms::vcov.brmsfit()]. For combined fits, [vcov.dipmix_combined()] returns the
#' corrected covariance of the parameters selected when combining.
#' @param object A fitted dipmix model.
#' @param full For TMB, include all estimated parameter coordinates.
#' @param ... Further brms arguments. Unused for TMB.
#' @return A named covariance matrix.
#' @export
vcov.dipmix <- function(object, full = FALSE, ...) {
  if (object$backend == "brms") {
    if (!identical(full, FALSE)) stop("full is supported only for TMB covariance matrices.")
    return(stats::vcov(object$fit, ...))
  }
  if (!is.logical(full) || length(full) != 1L || is.na(full)) stop("full must be TRUE or FALSE.")
  if (length(list(...))) stop("No further TMB covariance arguments are supported.")
  index <- if (full) seq_along(object$fit$coefficients) else seq_len(ncol(object$design$X))
  labels <- tmb_parameter_names(object)[index]
  result <- object$fit$vcov[index, index, drop = FALSE]
  dimnames(result) <- list(labels, labels)
  result
}

#' Count measurements in a double weighted model
#' @param object A fitted dipmix model.
#' @param ... Unused.
#' @return The number of measurement rows. This is not a weighted effective
#'   sample size. Combined fits use the main fit, or the first component fit.
#' @export
nobs.dipmix <- function(object, ...) nrow(object$data)

#' @rdname nobs.dipmix
#' @export
nobs.dipmix_combined <- function(object, ...) {
  first <- if (is.null(object$reference)) object$fits[[1L]] else object$reference
  stats::nobs(first)
}
