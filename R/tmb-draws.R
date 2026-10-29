#' Draw parameters from a TMB likelihood approximation
#'
#' Draws the estimated parameters jointly from
#' \out{$$\theta^{(s)}\sim N(\widehat\theta,H^{-1}),$$}
#' where \out{$H$} is the Hessian of the negative marginal weighted log
#' likelihood. Scales remain on log scales and correlations on their fitted
#' unrestricted coordinates. These are approximate likelihood draws, not MCMC
#' or posterior samples. No outcomes or new subjects are simulated.
#'
#' With `include_ranef = TRUE`, uses TMB's joint precision for the model
#' parameters and fitted subject effects, including estimated-parameter
#' uncertainty. This requires a full joint covariance matrix and can need
#' substantial memory when there are many subjects.
#'
#' For combined bootstrap fits, recombines the complete parameter moments using
#' the Rubin adaptation, even when `combine()` selected fewer parameters. Draws
#' use its total covariance and retain the main estimate when present. This is
#' a joint normal approximation: it does not reproduce the marginal t limits
#' returned by `predict()` or the summarised extractors.
#' @param object A TMB dipmix fit or combined bootstrap fit.
#' @param nsim Positive integer number of draws.
#' @param seed Optional non-negative integer seed. When supplied, restores the
#'   previous random-number state after drawing.
#' @param include_ranef Whether to include fitted subject effects.
#' @return A matrix with draws in rows and fitted coordinates in columns.
#'   Attributes `estimate`, `covariance` and `approximation` describe the normal
#'   approximation; combined fits also carry the corrected `rubin` moments.
#' @examples
#' d <- simulate_dipmix(40, 4, seed = 12)
#' fit <- dip(y ~ time + (1 | id), d, "id", "time",
#'               weights = rep(1, nrow(d)), backend = "TMB")
#' draws <- tmb_draws(fit, nsim = 1000, seed = 42)
#' colMeans(draws)
#' @export
tmb_draws <- function(object, nsim = 4000, seed = NULL, include_ranef = FALSE) {
  if (!inherits(object, "dipmix") || object$backend != "TMB")
    stop("tmb_draws requires a fitted TMB dipmix model.")
  if (!is.numeric(nsim) || length(nsim) != 1L || !is.finite(nsim) ||
      nsim < 1 || nsim != floor(nsim) || nsim > .Machine$integer.max)
    stop("nsim must be a positive integer.")
  if (!is.logical(include_ranef) || length(include_ranef) != 1L || is.na(include_ranef))
    stop("include_ranef must be TRUE or FALSE.")
  moments <- tmb_sampling_moments(object, include_ranef)
  covariance <- (moments$covariance + t(moments$covariance))/2
  if (any(!is.finite(covariance))) stop("The sampling covariance must be finite.")
  root <- tryCatch(chol(covariance), error = function(e)
    stop("The sampling covariance must be positive definite.", call. = FALSE))
  result <- with_dipmix_seed(seed, {
    # Rows of independent standard normals multiplied by the upper Cholesky
    # factor have covariance H inverse. Add the fitted centre column by column.
    z <- matrix(stats::rnorm(nsim*length(moments$estimate)), nsim)
    sweep(z %*% root, 2L, moments$estimate, `+`)
  })
  colnames(result) <- names(moments$estimate)
  attr(result, "estimate") <- moments$estimate
  attr(result, "covariance") <- covariance
  attr(result, "approximation") <- "joint normal likelihood approximation"
  if (!is.null(moments$pool)) attr(result, "rubin") <- moments$pool
  result
}

#' Simulate TMB parameter draws
#'
#' This function draws from the inverse-Hessian normal approximation and stores
#' the resulting fitted parameter coordinates for subsequent calculations.
#' For dipmix, it simulates fitted parameter coordinates, not response datasets.
#' The returned draws are also stored in `object$samples$draws`. Models created
#' by dipmix retain this store by reference, so `draw_hessian(fit, nsim = 4000)`
#' enables draw-based methods on `fit` without reassignment. Repeated simulation
#' replaces the stored draws and clears previously converted brms draws.
#' For older saved objects without a store, use [add_tmb_draws()] and reassign
#' its returned model. Copies of a fitted object share its draw store; use
#' [add_tmb_draws()] to give a copy a separate store.
#' @param object A TMB dipmix fit or combined bootstrap fit.
#' @param nsim Number of draws; defaults to one.
#' @param seed Optional seed; see [tmb_draws()].
#' @param include_ranef Include fitted subject effects in the joint draws.
#' @param ... Unused.
#' @return The parameter draw matrix described in [tmb_draws()].
#' @export
draw_hessian <- function(object, nsim = 1, seed = NULL, include_ranef = FALSE, ...) {
  if (length(list(...))) stop("No further TMB simulation arguments are supported.")
  draws <- tmb_draws(object, nsim, seed, include_ranef)
  if (!is.environment(object$samples))
    stop("This saved fit has no draw store; use fit <- add_tmb_draws(fit, nsim = ...).")
  store_tmb_draws(object, draws, include_ranef)
  draws
}

#' @rdname draw_hessian
#' @export
draw_H <- draw_hessian

#' Add stored normal draws to a TMB fit
#'
#' Returns the fitted model with a separate draw store. This also accommodates
#' saved fits made before draw storage was introduced. In contrast, [draw_hessian()]
#' replaces draws in an existing store by reference and returns the draw matrix.
#' Neither method refits the model or changes its likelihood estimates.
#' @param object TMB dipmix model, including a combined bootstrap model.
#' @param nsim Number of normal draws, at least two for draw-based methods.
#' @param seed Optional simulation seed.
#' @param include_ranef Include joint draws of fitted subject effects.
#' @return The model with draws in `samples$draws`. Use `fit <- add_tmb_draws(fit)`.
#' @export
add_tmb_draws <- function(object, nsim = 4000, seed = NULL, include_ranef = FALSE) {
  draws <- tmb_draws(object, nsim, seed, include_ranef)
  if (nrow(draws) < 2L) stop("Store at least two TMB draws for draw-based methods.")
  object$samples <- new.env(parent = emptyenv())
  store_tmb_draws(object, draws, include_ranef)
  object
}

#' Store TMB draws and discard earlier brms conversions
#' @param object TMB fit with a draw store.
#' @param draws Normal parameter draw matrix.
#' @param include_ranef Whether the matrix contains subject effects.
#' @return Invisibly the stored draw matrix.
#' @keywords internal
store_tmb_draws <- function(object, draws, include_ranef) {
  object$samples$draws <- draws
  object$samples$include_ranef <- include_ranef
  object$samples$fixed <- NULL
  object$samples$joint <- NULL
  invisible(draws)
}

#' Obtain a brms representation of stored TMB draws
#' @param object TMB fit with stored draws.
#' @param include_ranef Require joint subject-effect draws.
#' @return A brms model using exactly the stored normal draws.
#' @keywords internal
stored_tmb_brmsfit <- function(object, include_ranef = FALSE) {
  if (!is.environment(object$samples) || is.null(object$samples$draws))
    stop("Store TMB draws first: draw_hessian(fit, nsim = 4000) or fit <- add_tmb_draws(fit).")
  if (nrow(object$samples$draws) < 2L) stop("Store at least two TMB draws for draw-based methods.")
  if (include_ranef && !isTRUE(object$samples$include_ranef))
    stop("Subject predictions require draw_hessian(fit, nsim = 4000, include_ranef = TRUE).")
  name <- if (include_ranef) "joint" else "fixed"
  if (is.null(object$samples[[name]])) {
    draws <- object$samples$draws
    if (!include_ranef && isTRUE(object$samples$include_ranef)) {
      # Keep the same rows when omitting subject effects. Merely selecting the
      # model coordinates retains their covariance with one another.
      metadata <- attributes(draws)
      first <- if (inherits(object, "dipmix_combined")) {
        if (is.null(object$reference)) object$fits[[1L]] else object$reference
      } else object
      draws <- draws[, tmb_parameter_names(first), drop = FALSE]
      for (attribute in c("estimate", "covariance", "approximation", "rubin"))
        attr(draws, attribute) <- metadata[[attribute]]
    }
    # The CSV reader may permute draw rows. A separate, reproducible conversion
    # seed keeps fixed and joint representations aligned and preserves the
    # caller's random state for the subsequent observation simulation.
    object$samples[[name]] <- as_brmsfit(object, draws = draws,
                                       include_ranef = include_ranef, seed = 0)
    # Exclude the mutable store from the adapter's source copy, avoiding a
    # circular fitted object when storing the converted brms model itself.
    object$samples[[name]]$dipmix_source$samples <- NULL
  }
  object$samples[[name]]
}

#' Predict using stored TMB normal draws
#' @param object TMB fit, possibly combined.
#' @param method Name of the brms prediction method.
#' @param newdata Prediction rows, or NULL for original rows.
#' @param re_formula Subject effects included in predictions.
#' @param trials Binomial trial counts.
#' @param ... Arguments to the brms prediction method.
#' @return Draws of predictions, with approximation information attached.
#' @keywords internal
tmb_draw_prediction <- function(object, method, newdata, re_formula, trials, ...) {
  include <- !(length(re_formula) == 1L && is.atomic(re_formula) && is.na(re_formula))
  model <- stored_tmb_brmsfit(object, include)
  first <- if (inherits(object, "dipmix_combined")) {
    if (is.null(object$reference)) object$fits[[1L]] else object$reference
  } else object
  if (inherits(object, "dipmix_combined") && is.null(newdata)) {
    newdata <- combined_prediction_data(object, NULL)
    if (is.null(trials)) trials <- attr(newdata, "dipmix_trials")
  }
  data <- prediction_data(first, newdata, trials)
  # TMB binomial additions may have been supplied outside the formula. Map
  # their prepared counts to the column used in the converted brms formula.
  trial_column <- model$dipmix_approximation$trial_source
  if (!is.null(trial_column)) data[[trial_column]] <- attr(data, "dipmix_trials")
  result <- do.call(getExportedValue("brms", method),
    c(list(object = model, newdata = data, re_formula = re_formula), list(...)))
  attr(result, "dipmix_approximation") <- model$dipmix_approximation
  result
}

#' Obtain a normal approximation for complete TMB parameters
#' @param object A TMB dipmix model, possibly combined.
#' @param include_ranef Include subject effects.
#' @return Named estimate and covariance, and Rubin moments for combined fits.
#' @keywords internal
tmb_sampling_moments <- function(object, include_ranef) {
  if (!inherits(object, "dipmix_combined")) {
    if (is.null(object$fit) || !isTRUE(object$fit$pdHess))
      stop("Sampling requires a fitted model with a positive definite Hessian.")
    moments <- fit_pooling_moments(object)
    if (!include_ranef) return(moments)
    # Recover the joint precision at the existing maximum, without refitting.
    # TMB stores it in the original parameter order, with subject coordinates
    # among the model coordinates. Move fixed coordinates first for reporting.
    obj <- make_tmb_object(object$specification)
    obj$fn(object$fit$coefficients)
    report <- TMB::sdreport(obj, par.fixed = object$fit$coefficients, getJointPrecision = TRUE)
    random <- obj$env$random
    fixed <- setdiff(seq_len(nrow(report$jointPrecision)), random)
    order <- c(fixed, random)
    covariance <- as.matrix(solve(report$jointPrecision))[order, order, drop = FALSE]
    estimate <- c(moments$estimate,
      stats::setNames(as.vector(object$fit$modes), tmb_subject_draw_names(object)))
    dimnames(covariance) <- list(names(estimate), names(estimate))
    return(list(estimate = estimate, covariance = covariance))
  }
  first <- if (is.null(object$reference)) object$fits[[1L]] else object$reference
  reference <- if (is.null(object$reference)) NULL else tmb_sampling_moments(first, include_ranef)
  moments <- lapply(object$fits, tmb_sampling_moments, include_ranef = include_ranef)
  labels <- if (is.null(reference)) names(moments[[1L]]$estimate) else names(reference$estimate)
  # Names align subjects as well as regression and covariance parameters. Each
  # repeat must describe the same quantities before between-repeat pooling.
  moments <- lapply(moments, function(x) {
    if (!setequal(names(x$estimate), labels)) stop("Sampling requires the same complete parameter and subject labels.")
    list(estimate = x$estimate[labels], covariance = x$covariance[labels, labels, drop = FALSE])
  })
  pool <- rubin_pool(lapply(moments, `[[`, "estimate"),
    lapply(moments, `[[`, "covariance"), if (is.null(reference)) NULL else reference$estimate[labels])
  list(estimate = pool$estimate, covariance = pool$total, pool = pool)
}

#' Name subject coordinates in TMB matrix order
#' @param object A TMB dipmix fit.
#' @return Names with coefficients varying fastest within each subject.
#' @keywords internal
tmb_subject_draw_names <- function(object) {
  as.vector(outer(colnames(object$design$Z), object$weights$labels,
    function(coefficient, subject) paste("b", subject, coefficient, sep = ":")))
}

#' Evaluate a calculation with an optional reproducible seed
#' @param seed Optional non-negative integer seed.
#' @param code Calculation evaluated after setting the seed.
#' @return The value of the calculation, restoring the previous state if seeded.
#' @keywords internal
with_dipmix_seed <- function(seed, code) {
  if (is.null(seed)) return(force(code))
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) || seed < 0 ||
      seed != floor(seed) || seed > .Machine$integer.max) stop("seed must be a non-negative integer.")
  exists <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  previous <- if (exists) get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit({
    if (exists) assign(".Random.seed", previous, envir = .GlobalEnv) else
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(seed)
  force(code)
}
