#' @name VarCorr
#' @rdname VarCorr.dipmix
#' @aliases VarCorr
#' @importFrom nlme VarCorr
#' @export VarCorr
NULL

#' Variances and correlations from double weighted models
#'
#' Bayesian fits return [brms::VarCorr()] results. TMB fits return precisely the
#' glmmTMB arrangement: `cond`, `zi` and `disp` components, named covariance
#' matrices, `stddev`, `correlation` and `blockCode` attributes, and class
#' `VarCorr.glmmTMB`. glmmTMB must be installed to use its printing method.
#' Only the conditional component has subject effects in a TMB dipmix model.
#'
#' For combined TMB fits, covariance parameters are combined on their fitted
#' scales (log standard deviations and unrestricted correlation coordinates).
#' With a reference fit, its covariance matrix is retained. Without a reference,
#' the covariance matrix is evaluated at the mean fitted coordinates. This
#' remains positive definite. Use `uncertainty = TRUE` to attach a table
#' of standard deviations, correlations, covariances and dispersion with
#' corrected standard errors, without changing the usual printed table.
#' The `rubin` attribute then records \out{$T=W+(1+1/m)B$} on these derived
#' quantities. Within-fit covariances use the delta method.
#' Without a reference, this table centres on mean derived quantities; these
#' may differ from quantities evaluated at mean fitted coordinates.
#'
#' Combined Bayesian summaries apply the Rubin adaptation to each derived
#' quantity's posterior moments, retaining the reference posterior means when
#' present. `summary = FALSE` returns an equal-weight mixture of the original
#' draws, with corrected moments in the `rubin` attribute. Its sample standard
#' deviation describes the mixture rather than the corrected standard error.
#' Combined intervals are approximate symmetric t intervals, rather than
#' posterior quantiles; they can extend outside a parameter's possible range.
#'
#' @param x A fitted `dipmix` or `dipmix_combined` object.
#' @param sigma Optional displayed residual scale. As in glmmTMB, explicitly
#'   supplying it enables the residual row, including for non-Gaussian models;
#'   it does not multiply the subject-effect covariance matrix. Defaults to the
#'   fitted dispersion for TMB. brms handles this argument itself.
#' @param uncertainty For TMB, attach a delta-method uncertainty table for one
#'   fit, or a Rubin-corrected table for combined fits. Defaults to FALSE to
#'   retain the exact glmmTMB structure. Bayesian summaries already report
#'   uncertainty.
#' @param ... Bayesian arguments `summary`, `robust` and `probs` as in brms.
#'   Supply these by name for combined fits, with `robust = FALSE` and two
#'   symmetric probabilities.
#'   Further TMB arguments are ignored with a warning, as in glmmTMB.
#' @return For TMB, a `VarCorr.glmmTMB` object. Optional `uncertainty` and
#'   `rubin` attributes contain the derived-quantity table and corrected moments.
#'   For brms, a list of standard-deviation matrices and correlation and
#'   covariance arrays, with the same dimensions as [brms::VarCorr()].
#' @examples
#' d <- simulate_dipmix(40, 4, seed = 12)
#' fit <- dipme(y ~ time + (1 + time | id), d, "id", "time",
#'               weights = rep(1, nrow(d)), backend = "TMB")
#' if (requireNamespace("glmmTMB", quietly = TRUE)) {
#'   VarCorr(fit)
#'   attr(VarCorr(combine(fit, fit), uncertainty = TRUE), "uncertainty")
#' }
#' @export
VarCorr.dipmix <- function(x, sigma = 1, ..., uncertainty = FALSE) {
  if (is.null(x$fit)) dipmix_abort("VarCorr requires a fitted model.")
  if (!is.logical(uncertainty) || length(uncertainty) != 1L || is.na(uncertainty))
    dipmix_abort("uncertainty must be TRUE or FALSE.")
  if (x$backend == "brms") {
    if (missing(sigma)) return(knit_extraction(brms::VarCorr(x$fit, ...), "Random effect variances and correlations"))
    return(knit_extraction(brms::VarCorr(x$fit, sigma = sigma, ...), "Random effect variances and correlations"))
  }
  if (!missing(sigma) && (!is.numeric(sigma) || length(sigma) != 1L || !is.finite(sigma) || sigma < 0))
    dipmix_abort("sigma must be a finite non-negative number.", hint = "Supply one residual scale in the response units, or omit sigma to use the fitted scale.")
  if (length(list(...))) dipmix_warn("Further TMB VarCorr arguments are ignored.",
    hint="Remove the extra arguments; use sigma to choose the displayed residual scale and uncertainty = TRUE for standard errors.",call. = FALSE)
  scale <- if (missing(sigma)) NULL else sigma
  result <- tmb_varcorr(x, x$fit$coefficients, scale)
  if (uncertainty) {
    moments <- tmb_varcorr_moments(x, scale)
    se <- sqrt(pmax(0, diag(moments$covariance)))
    attr(result, "uncertainty") <- cbind(Estimate = moments$estimate, Est.Error = se,
      Lower = moments$estimate - stats::qnorm(.975)*se,
      Upper = moments$estimate + stats::qnorm(.975)*se)
  }
  knit_extraction(result, "Random effect variances and correlations")
}

#' @rdname VarCorr.dipmix
#' @export
VarCorr.dipmix_combined <- function(x, sigma = 1, ..., uncertainty = FALSE) {
  if (!is.logical(uncertainty) || length(uncertainty) != 1L || is.na(uncertainty))
    dipmix_abort("uncertainty must be TRUE or FALSE.")
  if (x$backend == "brms") return(knit_extraction(combined_bayes_varcorr(x, list(...)), "Random effect variances and correlations"))
  if (!missing(sigma) && (!is.numeric(sigma) || length(sigma) != 1L || !is.finite(sigma) || sigma < 0))
    dipmix_abort("sigma must be a finite non-negative number.", hint = "Supply one residual scale in the response units, or omit sigma to use the fitted scale.")
  if (length(list(...))) dipmix_warn("Further TMB VarCorr arguments are ignored.",
    hint="Remove the extra arguments; use sigma to choose the displayed residual scale and uncertainty = TRUE for standard errors.",call. = FALSE)
  scale <- if (missing(sigma)) NULL else sigma
  first <- if (is.null(x$reference)) x$fits[[1L]] else x$reference
  if (!all(vapply(x$fits, function(f)
      identical(tmb_parameter_names(f), tmb_parameter_names(first)), logical(1))))
    dipmix_abort("Variance estimates require the same complete TMB parameter coordinates.")
  # Use all covariance coordinates even if combine selected only fixed effects.
  # The stored component fits still contain the complete estimated model.
  if (is.null(x$reference)) {
    coordinates <- Reduce(`+`, lapply(x$fits, function(f) f$fit$coefficients)) / length(x$fits)
  } else coordinates <- x$reference$fit$coefficients
  result <- tmb_varcorr(first, coordinates, scale)
  if (uncertainty) {
    moments <- lapply(x$fits, tmb_varcorr_moments, sigma = scale)
    reference <- if (is.null(x$reference)) NULL else
      tmb_varcorr_values(x$reference, x$reference$fit$coefficients, scale)
    # Pool the derived quantities themselves, just as prediction pooling does.
    # Their centre without a reference is the mean of derived estimates, which
    # can differ from the covariance evaluated at mean fitted coordinates.
    pool <- rubin_pool(lapply(moments, `[[`, "estimate"),
                       lapply(moments, `[[`, "covariance"), reference)
    attr(result, "uncertainty") <- rubin_table(pool, .95)
    attr(result, "rubin") <- pool
  }
  knit_extraction(result, "Random effect variances and correlations")
}

#' Recover TMB covariance and dispersion at given fitted coordinates
#' @param object A TMB dipmix fit.
#' @param parameters Fitted parameter vector, retaining its original names.
#' @return Subject covariance, standard deviations, correlations and dispersion.
#' @keywords internal
.tmb_varcorr_components <- function(object, parameters) {
  labels <- colnames(object$design$Z)
  sd <- exp(parameters[names(parameters) == "log_sd"])
  theta <- parameters[names(parameters) == "corr"]
  # TMB fills a unit-diagonal lower triangular matrix row by row. Normalise
  # its cross-product to unit variances, then restore the fitted standard
  # deviations. This is the same transformation as UNSTRUCTURED_CORR_t.
  L <- diag(length(sd))
  # R fills matrices by column, so explicitly order lower-triangle positions
  # by row before assigning TMB's unrestricted coordinates.
  positions <- which(lower.tri(L), arr.ind = TRUE)
  positions <- positions[order(positions[,1], positions[,2]), , drop = FALSE]
  if (object$design$family_code == 24L) {
    block <- (seq_along(sd)-1L) %/% object$design$category$q
    positions <- positions[block[positions[,1L]] == block[positions[,2L]], , drop=FALSE]
  }
  if (length(theta)) L[positions] <- theta
  correlation <- stats::cov2cor(tcrossprod(L))
  covariance <- outer(sd, sd) * correlation
  names(sd) <- labels
  dimnames(covariance) <- dimnames(correlation) <- list(labels, labels)
  code <- object$design$family_code
  log_sigma <- parameters[names(parameters) == "log_sigma"]
  log_shape <- parameters[names(parameters) == "log_shape"]
  # Match glmmTMB's dispersion conventions where response families coincide:
  # Gamma uses inverse square-root shape; negative binomial and beta use shape.
  dispersion <- if (code %in% c(0L,3L,7L,15L,16L)) exp(log_sigma) else
    if (code %in% c(5L,14L)) exp(-log_shape/2) else
    if (code %in% c(4L,6L,8L,11L,13L,17L,19L)) exp(log_shape) else 1
  list(sd = sd, cor = correlation, cov = covariance, dispersion = unname(dispersion))
}

#' Arrange a TMB covariance exactly as glmmTMB
#' @param object A TMB dipmix fit.
#' @param parameters Fitted parameter vector.
#' @param sigma Optional displayed scale; NULL selects the fitted dispersion.
#' @return A VarCorr.glmmTMB object with no additional attributes.
#' @keywords internal
tmb_varcorr <- function(object, parameters, sigma = NULL) {
  if (!requireNamespace("glmmTMB", quietly = TRUE))
    dipmix_abort("Install glmmTMB to use its VarCorr structure and printing method.")
  if (!is.null(sigma) && (!is.numeric(sigma) || length(sigma) != 1L || !is.finite(sigma) || sigma < 0))
    dipmix_abort("sigma must be a finite non-negative number.", hint = "Supply one residual scale in the response units, or omit sigma to use the fitted scale.")
  values <- .tmb_varcorr_components(object, parameters)
  matrix <- structure(values$cov, stddev = values$sd, correlation = values$cor,
                      blockCode = c(us = 1), class = c("vcmat_us", "matrix", "array"))
  scale <- if (is.null(sigma)) values$dispersion else sigma
  conditional <- structure(stats::setNames(list(matrix), object$id), sc = scale,
                           useSc = !is.null(sigma) || object$design$family_code == 0L)
  structure(list(cond = conditional, zi = NULL, disp = NULL),
            sc = !object$design$family_code %in% c(1L,2L,9L,10L,12L),
            class = "VarCorr.glmmTMB")
}

#' Name the derived TMB variance quantities
#' @param object A TMB dipmix fit.
#' @param parameters Fitted parameter vector.
#' @param sigma Optional displayed dispersion.
#' @return A named vector of standard deviations, correlations and covariances.
#' @keywords internal
tmb_varcorr_values <- function(object, parameters, sigma = NULL) {
  values <- .tmb_varcorr_components(object, parameters)
  pairs <- as.vector(outer(names(values$sd), names(values$sd), function(a, b) sprintf("%s,%s", a, b)))
  stats::setNames(c(values$sd, values$cor, values$cov,
                    if (is.null(sigma)) values$dispersion else sigma),
    c(sprintf_text("sd:%s:%s", object$id, names(values$sd), .minimum = 1L),
      sprintf_text("cor:%s:%s", object$id, pairs, .minimum = 1L), sprintf_text("cov:%s:%s", object$id, pairs, .minimum = 1L), "dispersion"))
}

#' Calculate delta-method uncertainty of TMB variance quantities
#' @param object A TMB dipmix fit.
#' @param sigma Optional displayed scale.
#' @return Derived estimates and their within-fit covariance matrix.
#' @keywords internal
tmb_varcorr_moments <- function(object, sigma = NULL) {
  parameters <- object$fit$coefficients
  estimate <- tmb_varcorr_values(object, parameters, sigma)
  derivative <- matrix(0, length(estimate), length(parameters))
  # Differentiate on the estimated coordinates, including correlations between
  # log scales. The full fitted covariance is needed for covariance elements.
  for (k in seq_along(parameters)) {
    step <- 1e-5 * max(1, abs(parameters[k]))
    upper <- lower <- parameters
    upper[k] <- upper[k] + step
    lower[k] <- lower[k] - step
    derivative[, k] <- (tmb_varcorr_values(object, upper, sigma) -
                          tmb_varcorr_values(object, lower, sigma)) / (2*step)
  }
  covariance <- derivative %*% object$fit$vcov %*% t(derivative)
  dimnames(covariance) <- list(names(estimate), names(estimate))
  list(estimate = estimate, covariance = covariance)
}

#' Combine Bayesian variance summaries with the Rubin adaptation
#' @param object A combined Bayesian dipmix fit.
#' @param arguments Named brms summary choices.
#' @return A brms-shaped summary or raw posterior mixture, with Rubin moments.
#' @keywords internal
combined_bayes_varcorr <- function(object, arguments) {
  if (length(arguments) && (is.null(names(arguments)) || any(!nzchar(names(arguments))) ||
                            anyDuplicated(names(arguments))))
    dipmix_abort("Supply distinct named Bayesian VarCorr arguments.")
  if (length(setdiff(names(arguments), c("summary", "robust", "probs"))))
    dipmix_abort("Combined Bayesian VarCorr accepts summary, robust and probs only.")
  summarise <- if (is.null(arguments$summary)) TRUE else arguments$summary
  if (!is.logical(summarise) || length(summarise) != 1L || is.na(summarise))
    dipmix_abort("summary must be TRUE or FALSE.")
  if (!is.null(arguments$robust) && !identical(arguments$robust, FALSE))
    dipmix_abort("Combined variance summaries require robust = FALSE.")
  probs <- if (is.null(arguments$probs)) c(.025,.975) else arguments$probs
  if (length(probs) != 2L || any(!is.finite(probs)) || probs[1] <= 0 ||
      probs[1] >= .5 || abs(sum(probs)-1) > 1e-8)
    dipmix_abort("probs must give two symmetric probabilities between zero and one.")
  draws <- lapply(object$fits, function(f) brms::VarCorr(f$fit, summary = FALSE))
  reference <- if (is.null(object$reference)) NULL else brms::VarCorr(object$reference$fit, summary = FALSE)
  if (!all(vapply(draws, function(d) identical(names(d), names(draws[[1L]])), logical(1))) ||
      (!is.null(reference) && !identical(names(reference), names(draws[[1L]]))))
    dipmix_abort("Variance draws must describe the same subject-effect groups.")
  result <- corrected <- draws[[1L]]
  for (group in names(result)) for (quantity in names(result[[group]])) {
    values <- lapply(draws, function(d) d[[group]][[quantity]])
    check_draw_dimensions(c(values, if (is.null(reference)) NULL else list(reference[[group]][[quantity]])))
    dimensions <- dim(values[[1L]])[-1L]
    labels <- dimnames(values[[1L]])[-1L]
    # Label the moment coordinates as well as the returned arrays. This makes
    # it possible to inspect each corrected covariance by coefficient name.
    first_names <- if (is.null(labels[[1L]])) as.character(seq_len(dimensions[1L])) else labels[[1L]]
    parameter_names <- if (length(dimensions) == 1L) first_names else {
      second_names <- if (is.null(labels[[2L]])) as.character(seq_len(dimensions[2L])) else labels[[2L]]
      as.vector(outer(first_names, second_names, function(a, b) sprintf("%s,%s", a, b)))
    }
    flattened <- lapply(values, function(d) {
      matrix(d, nrow = dim(d)[1L], dimnames = list(NULL, parameter_names))
    })
    centre <- if (is.null(reference)) NULL else {
      d <- reference[[group]][[quantity]]
      stats::setNames(colMeans(matrix(d, nrow = dim(d)[1L])), parameter_names)
    }
    # Calculate moments from every available draw. Equal-count mixing is only
    # for returning raw samples and never discards information from the correction.
    pool <- rubin_pool(lapply(flattened, colMeans), lapply(flattened, stats::cov),
                       centre)
    corrected[[group]][[quantity]] <- pool
    if (!summarise) result[[group]][[quantity]] <- mix_posterior_draws(values) else {
      table <- rubin_table(pool, diff(probs))[, c("Estimate", "Est.Error", "Lower", "Upper"), drop = FALSE]
      colnames(table)[3:4] <- sprintf("Q%s", label_text(format(100*probs, trim = TRUE)))
      # brms places the four summary columns after the first coefficient
      # dimension: q by 4 for sd, and q by 4 by q for cor and cov.
      result[[group]][[quantity]] <- if (length(dimensions) == 1L)
        matrix(table, dimensions[1L], 4L, dimnames = list(labels[[1L]], colnames(table))) else
        aperm(array(table, c(dimensions, 4L),
                    dimnames = c(labels, list(colnames(table)))), c(1L,3L,2L))
    }
  }
  attr(result, "rubin") <- corrected
  result
}
