#' Combine parametric bootstrap fits using a Rubin variance adaptation
#'
#' Combines estimates from fits of the same model. The pooled covariance is
#' \out{$T=W+(1+1/m)B$}, where \out{$W$} is the mean within-fit covariance,
#' \out{$B$} describes variation between fits and \out{$m$} counts valid repeats.
#' A reference supplies the reported estimates and the centre for \out{$B$}.
#' Without a reference, both use the bootstrap mean.
#' @param x A dipmix fit, or a list of dipmix fits.
#' @param ... Further fits when x is a fit; unused when x is a list.
#' @param reference Optional original dipmix fit. When supplied, its estimates
#'   are retained and between-bootstrap deviations are centred on that fit,
#'   reproducing fit_region in the supplied helper. Without reference, estimates
#'   and between-bootstrap deviations use the bootstrap mean. The reference
#'   is not counted as a bootstrap repeat and its covariance is not included in W.
#' @param variables Optional parameter names to retain. TMB names use fixed
#'   effect names followed by log scales and unconstrained correlation parameters.
#'   Bayesian defaults exclude subject-specific effects, centred intercepts
#'   and sampling diagnostics.
#' @param on_bad_hessian For TMB, `"omit"` warns and removes fits whose Hessian
#'   is not positive definite; `"error"` stops. Defaults to `"omit"`. An invalid
#'   reference is also removed, so bootstrap means then supply the point estimates.
#'   At least two valid bootstrap fits must remain. Omitted fits are recorded in
#'   `omitted`; they do not contribute to either variance component or repeat count.
#' @return A dipmix_combined object retaining all component fits and their
#'   within-fit, between-fit and total covariances in `within`, `between` and
#'   `total` (also retained in `pool`). Its `variance` table gives the marginal
#'   within-replicate variance, between-replicate variance, finite-repeat
#'   contribution and total variance for each selected parameter. These use
#'   the fitted parameter scales, including log scales for TMB scale parameters.
#' @references Rubin (1987), Multiple Imputation for Nonresponse in Surveys
#'   (origin of the adapted algebra, rather than the sampling procedure here).
#' @examples
#' d <- simulate_dipmix(40, 4, seed = 12)
#' a <- dipme(y ~ time + (1 | id), d, "id", "time", weights = rep(1, nrow(d)), backend = "TMB")
#' d$y <- d$y + 0.1
#' b <- dipme(y ~ time + (1 | id), d, "id", "time", weights = rep(1, nrow(d)), backend = "TMB")
#' pooled <- combine(a, b)
#' summary(pooled)
#' predict(pooled, data.frame(time = 0:3), interval = "confidence")
#' @export
combine <- function(x, ...) UseMethod("combine")

#' @rdname combine
#' @usage \method{combine}{list}(x, ...)
#' @export
combine.list <- function(x, ...) {
  # Use the first object's class while passing the full list to the method.
  # Empty and nested lists go through the standard input checks.
  if (length(x) && !"list" %in% .class2(x[[1L]])) UseMethod("combine", x[[1L]])
  combine.default(x, ...)
}

#' @rdname combine
#' @export
combine.dipmix <- function(x, ..., variables = NULL, reference = NULL,
                           on_bad_hessian=c("omit","error")) {
  if (inherits(x, "dipmix")) {
    return(combine_fits(c(list(x), list(...)), variables = variables,
      reference = reference, on_bad_hessian = on_bad_hessian))
  }
  combine_fits(x, ..., variables = variables, reference = reference,
    on_bad_hessian = on_bad_hessian)
}

#' @export
combine.default <- function(x, ...) {
  if (!missing(x) && is.list(x)) return(combine_fits(x, ...))
  dipmix_abort("Supply at least two original fitted dipmix objects.")
}

combine_fits <- function(x, ..., variables = NULL, reference = NULL,
                          on_bad_hessian = c("omit", "error")) {
  on_bad_hessian <- match.arg(on_bad_hessian)
  if (length(list(...))) dipmix_abort("Supply all fits in the list.")
  if (length(x) < 2L || !all(vapply(x, function(f) inherits(f, "dipmix") &&
      !inherits(f, "dipmix_combined") && !is.null(f$fit), logical(1))))
    dipmix_abort("Supply at least two fitted dipmix models; combined models cannot be combined again.")
  if (!is.null(reference) && (!inherits(reference, "dipmix") ||
      inherits(reference, "dipmix_combined") || is.null(reference$fit)))
    dipmix_abort("reference must be an original fitted dipmix model.")
  checked <- if (is.null(reference)) x else c(list(reference), x)
  first <- checked[[1L]]
  # Compare statistical model descriptions, without comparing formula environments
  # or weights. Those may change between bootstrap repeats of the same analysis.
  signature <- function(f) list(backend = f$backend, formula = collapse_text(deparse(f$formula), ""),
                               family = f$family$family, links = f$family[grepl("^link($|_)", names(f$family))],
                               id = f$id, time = f$time,
                               categories = f$design$category_levels,
                               reference = f$design$category$reference)
  if (!all(vapply(checked, function(f) identical(signature(f), signature(first)), logical(1))))
    dipmix_abort("Fits must have the same backend, formula, family, link, subject and time columns.")
  # Check covariance validity before asking for pooling moments. An omitted
  # repeat must disappear from the fits themselves, so every later summary,
  # prediction and draw method uses the same valid repeats and repeat count.
  labels <- if(is.null(names(x))) as.character(seq_along(x)) else names(x)
  moments <- lapply(seq_along(x),function(k) fit_pooling_moments(x[[k]],variables,
    on_bad_hessian,label=sprintf_text("Bootstrap fit %s (%s)", k, labels[k], .minimum = 1L)))
  keep <- !vapply(moments,is.null,logical(1))
  omitted <- data.frame(role=rep("bootstrap",sum(!keep)),index=which(!keep),
    name=labels[!keep],reason=rep("Non-positive-definite Hessian",sum(!keep)))
  x <- x[keep];moments <- moments[keep]
  if(length(x)<2L) dipmix_abort("At least two TMB fits with a positive definite Hessian must remain for pooling.",
    hint="Inspect the omitted fits, improve their models or supply additional valid bootstrap fits, then combine again.")
  reference_moments <- if(is.null(reference)) NULL else fit_pooling_moments(reference,variables,
    on_bad_hessian,label="The reference fit")
  if(!is.null(reference) && is.null(reference_moments)) {
    reference <- NULL
    omitted <- rbind(omitted,data.frame(role="reference",index=NA_integer_,name="reference",
      reason="Non-positive-definite Hessian"))
  }
  first <- if(is.null(reference)) x[[1L]] else reference
  parameter_names <- names(moments[[1L]]$estimate)
  if (!all(vapply(moments, function(a) identical(names(a$estimate), parameter_names), logical(1))))
    dipmix_abort("Fits must estimate the same parameters in the same order.")
  if (!is.null(reference_moments) && !identical(names(reference_moments$estimate), parameter_names))
    dipmix_abort("reference must estimate the same parameters in the same order.")
  pooled <- rubin_pool(lapply(moments, `[[`, "estimate"), lapply(moments, `[[`, "covariance"),
                       if (is.null(reference_moments)) NULL else reference_moments$estimate)
  # Retain the first fit's prediction metadata, but never treat it as the pooled
  # fit. Every method below uses all component fits for estimates and uncertainty.
  result <- first
  result$fit <- NULL
  result$fits <- x
  result["priors"] <- list(if (first$backend == "brms") lapply(x, dipmix_saved_priors) else NULL)
  result$reference <- reference
  result$omitted <- omitted
  result$pool <- pooled
  # Report the complete covariance matrices as well as their diagonal variances.
  # The finite-repeat contribution is B/m, so users can distinguish variation
  # between repeats from the extra allowance for a limited number of repeats.
  result$within <- pooled$within
  result$between <- pooled$between
  result$total <- pooled$total
  result$variance <- rubin_variance_table(pooled)
  result$variables <- parameter_names
  result$pooling <- "parametric_bootstrap_rubin"
  # A combined model needs its own draws from the corrected covariance, rather
  # than inheriting the first fit's stored within-replicate draws.
  if (result$backend == "TMB") result$samples <- new.env(parent = emptyenv())
  class(result) <- c("dipmix_combined", "dipmix")
  result
}

#' Extract estimates and covariances from one fitted model
#' @param object A dipmix fit.
#' @param variables Parameter names or NULL.
#' @param on_bad_hessian Omit with a warning, or stop, when a TMB Hessian is invalid.
#' @param label Name identifying the fit in a message.
#' @return An estimate vector and covariance, or NULL for an omitted TMB fit.
#' @keywords internal
fit_pooling_moments <- function(object, variables = NULL,
                                on_bad_hessian=c("omit","error"),label="The TMB fit") {
  on_bad_hessian <- match.arg(on_bad_hessian)
  if (object$backend == "brms") {
    draws <- as.matrix(posterior_draws(object))
    if (is.null(variables)) variables <- colnames(draws)[
      !grepl("^(r_|z_|Intercept($|_)|lp__|lprior$|log_lik)", colnames(draws))]
    if (!length(variables) || anyDuplicated(variables) || !all(variables %in% colnames(draws)))
      dipmix_abort("variables must name distinct fitted parameters.")
    draws <- draws[, variables, drop = FALSE]
    if (nrow(draws) < 2L) dipmix_abort("Each Bayesian fit needs at least two posterior draws.")
    return(list(estimate = colMeans(draws), covariance = stats::cov(draws)))
  }
  if (!isTRUE(object$fit$pdHess)) {
    message <- sprintf("%s does not have a positive definite Hessian.", label_text(label))
    if(on_bad_hessian=="error") dipmix_abort(message,
      hint="Inspect the fit and simplify or rescale poorly identified effects, or use on_bad_hessian = 'omit' when pooling.",
      class=c("dipmix_hessian_error","dipmix_error"))
    dipmix_warn(message,hint="This fit is omitted. If it is the reference, bootstrap means will supply the point estimates. Inspect its convergence and subject-effect structure.")
    return(NULL)
  }
  estimate <- object$fit$coefficients
  # TMB repeats names for vector parameters. Give every coordinate a unique
  # name so that pooling checks the same fixed effects and covariance dimensions.
  names(estimate) <- tmb_parameter_names(object)
  if (is.null(variables)) variables <- names(estimate)
  if (!length(variables) || anyDuplicated(variables) || !all(variables %in% names(estimate)))
    dipmix_abort("variables must name distinct fitted parameters.")
  index <- match(variables, names(estimate))
  covariance <- object$fit$vcov[index, index, drop = FALSE]
  dimnames(covariance) <- list(variables, variables)
  list(estimate = estimate[index], covariance = covariance)
}

#' Name TMB parameter coordinates for pooling
#' @param object A TMB dipmix fit.
#' @return Unique names for all estimated parameters, on their fitted scales.
#' @keywords internal
tmb_parameter_names <- function(object) {
  n <- names(object$fit$coefficients)
  n[n == "beta"] <- colnames(object$design$X)
  n[n == "log_sd"] <- sprintf("log_sd:%s", label_text(colnames(object$design$Z)))
  # Correlations are estimated through unconstrained Cholesky coordinates;
  # these are deliberately not labelled as correlations on the [-1,1] scale.
  n[n == "corr"] <- sprintf("corr_unconstrained:%s", label_text(seq_len(sum(n == "corr"))))
  make.unique(n)
}

#' Calculate Rubin's variance and marginal degrees of freedom
#' @param estimates List of equal-length estimate vectors.
#' @param covariances List of covariance matrices, or variance vectors for marginal predictions.
#' @param reference Optional estimate vector for the original reference fit.
#' @return Pooled estimates, within and between variances, total variance and degrees of freedom.
#' @keywords internal
rubin_pool <- function(estimates, covariances, reference = NULL) {
  m <- length(estimates)
  Q <- do.call(rbind, estimates)
  if (m < 2L || any(!is.finite(Q)) ||
      any(vapply(covariances, function(u) any(!is.finite(u)), logical(1))))
    dipmix_abort("Pooling requires at least two fits with finite estimates and covariances.")
  bootstrap_mean <- colMeans(Q)
  if (!is.null(reference) && (length(reference) != ncol(Q) || any(!is.finite(reference))))
    dipmix_abort("Reference estimates must be finite and have the same length as bootstrap estimates.")
  # Reference centring follows the supplied helper literally; it is a second
  # moment about the point fit, rather than the usual sample covariance about
  # the replicate mean. Keep this choice explicit rather than silently substituting.
  centre <- if (is.null(reference)) bootstrap_mean else reference
  deviations <- sweep(Q, 2L, centre)
  marginal <- is.null(dim(covariances[[1L]]))
  # First average the uncertainty within fits. Then estimate variation between
  # bootstrap repeats, using m-1 rather than m. In the specified adaptation,
  # B/m adds the simulation variance of the finite-repeat average. More MCMC
  # draws within each fit do not increase the number of bootstrap repeats.
  W <- Reduce(`+`, covariances) / m
  B <- if (marginal) colSums(deviations^2) / (m-1) else crossprod(deviations) / (m-1)
  T <- W + (1 + 1/m) * B
  w <- if (marginal) W else diag(W)
  b <- if (marginal) B else diag(B)
  if (any(w < -1e-10)) dipmix_abort("Within-fit variances must be non-negative.")
  w <- pmax(w, 0)
  added <- (1 + 1/m) * b
  lambda <- ifelse(w + added > 0, added / (w + added), 0)
  df <- rep(Inf, length(w))
  changed <- added > 0
  df[changed] <- (m-1) / lambda[changed]^2
  # The default degrees of freedom treat W as fixed and the between-repeat
  # variance as an approximately scaled chi-squared quantity: this is a marginal
  # Satterthwaite approximation, not an exact bootstrap confidence interval.
  names(df) <- names(centre)
  list(estimate = centre, within = W, between = B, total = T, df = df, m = m)
}

#' Form marginal Rubin intervals
#' @param pool Pooled moments.
#' @param level Interval probability.
#' @return Matrix of estimates, corrected standard errors, degrees of freedom and limits.
#' @keywords internal
rubin_table <- function(pool, level = .95) {
  check_prediction(NA, level)
  variance <- if (is.null(dim(pool$total))) pool$total else diag(pool$total)
  se <- sqrt(pmax(variance, 0))
  half <- stats::qt((1 + level)/2, df = pool$df) * se
  cbind(Estimate = pool$estimate, Est.Error = se, df = pool$df,
        Lower = pool$estimate - half, Upper = pool$estimate + half)
}

#' Report within- and between-replicate variance contributions
#'
#' For each parameter, reports the diagonal of \out{$W$}, the diagonal of
#' \out{$B$}, the finite-repeat contribution \out{$B/m$}, and the diagonal of
#' \out{$$T=W+B+B/m.$$} Off-diagonal covariances remain in the pooled matrices.
#' Between-replicate variation uses the stored centring choice: the main fit
#' when supplied, otherwise the replicate mean. The main fit is not a repeat.
#' @param pool Rubin moments containing within, between, total and m.
#' @return A parameter by variance-component matrix on the pooling scales.
#' @keywords internal
rubin_variance_table <- function(pool) {
  # Pooling may store full covariance matrices or marginal variance vectors.
  # Take diagonals only for matrices, preserving the parameter labels in either
  # case. No variances are recalculated from rounded standard errors.
  within <- if (is.null(dim(pool$within))) pool$within else diag(pool$within)
  between <- if (is.null(dim(pool$between))) pool$between else diag(pool$between)
  total <- if (is.null(dim(pool$total))) pool$total else diag(pool$total)
  result <- cbind(Within = within, Between = between,
                  Finite.repeat = between/pool$m, Total = total)
  rownames(result) <- names(pool$estimate)
  result
}

#' Summarise a combined model with Rubin-corrected uncertainty
#'
#' TMB summaries print fixed effects, subject standard deviations and
#' correlations, and family parameters with corrected errors and approximate
#' t limits. The `model` component contains these statistical-scale tables.
#' The `coefficients` component retains the selected parameters on their fitted
#' coordinates, including log scales and unrestricted correlation coordinates.
#' The `variance` table reports within-replicate and between-replicate variances,
#' the finite-repeat contribution and total variance on those same coordinates.
#' @param object A combined dipmix model.
#' @param level Interval probability.
#' @param ... Unused.
#' @return A summary containing the pooled parameter table and variance components.
#' @export
summary.dipmix_combined <- function(object, level = .95, ...) {
  if (length(list(...))) dipmix_abort("No further combined summary arguments are supported.")
  check_prediction(NA, level)
  model <- NULL
  first <- if (is.null(object$reference)) object$fits[[1L]] else object$reference
  if (object$backend == "TMB") {
    probs <- c((1-level)/2, (1+level)/2)
    # Summarise standard deviations and correlations on their statistical
    # scales. Retain the full fitted-coordinate table below for inspection.
    moments <- lapply(object$fits, tmb_varcorr_moments)
    reference <- if (is.null(object$reference)) NULL else
      tmb_varcorr_values(object$reference, object$reference$fit$coefficients)
    pool <- rubin_pool(lapply(moments, `[[`, "estimate"),
                       lapply(moments, `[[`, "covariance"), reference)
    random <- tmb_group_summary(first, pool, probs)
    auxiliary <- lapply(object$fits, tmb_family_moments)
    if (length(auxiliary[[1L]]$estimate)) {
      reference <- if (is.null(object$reference)) NULL else tmb_family_moments(object$reference)$estimate
      family_pool <- rubin_pool(lapply(auxiliary, `[[`, "estimate"),
        lapply(auxiliary, `[[`, "variance"), reference)
      dispersion <- effect_pool_table(family_pool, probs)
    } else dispersion <- effect_table(numeric(), numeric(), probs)
    model <- list(fixed = fixef(object, probs = probs),
                  random = stats::setNames(list(random), first$id), dispersion = dispersion,
                  family = first$family$family, link = first$family$link)
  }
  structure(list(coefficients = rubin_table(object$pool, level),
                 variance = rubin_variance_table(object$pool),
                 within = object$pool$within, between = object$pool$between,
                 total = object$pool$total, m = length(object$fits),
                 backend = object$backend, formula = object$formula, model = model,
                 priors = if (object$backend == "brms") lapply(object$fits, dipmix_saved_priors) else NULL,
                 bootstrap = object$bootstrap,
                 subjects = length(first$weights$labels), observations = nrow(first$data),
                 centring = if (is.null(object$reference)) "bootstrap mean" else "main fit"),
            class = "summary.dipmix_combined")
}

#' Print a combined model
#' @param x A combined dipmix model.
#' @param digits Number of digits for printed estimates.
#' @param ... Arguments to its summary method.
#' @return Invisibly, x.
#' @export
print.dipmix_combined <- function(x, digits = 3, ...) {
  print(summary(x, ...), digits = digits)
  invisible(x)
}

#' Print a combined model summary
#' @param x A combined model summary.
#' @param digits Number of digits for printed estimates.
#' @param ... Arguments to print the parameter table.
#' @return Invisibly, x.
#' @export
print.summary.dipmix_combined <- function(x, digits = 3, ...) {
  cat("Combined parametric bootstrap double weighted model (", x$backend, "); ", x$m, " fits\n", sep = "")
  print(x$formula)
  cat("Point estimates and between-repeat centring:", x$centring, "\n")
  if (!is.null(x$bootstrap$failed) && nrow(x$bootstrap$failed))
    cat(nrow(x$bootstrap$failed),"failed bootstrap fits omitted;",x$m,"successful fits used.\n")
  if (x$backend == "TMB") {
    cat(x$subjects, "subjects;", x$observations, "measurements in the point fit\n")
    print_tmb_sections(x$model, x$subjects, digits, ...)
  } else print(x$coefficients, digits = digits, ...)
  cat("\nVariance components (fitted parameter scales):\n")
  # Calculate from the covariance matrices for summaries saved before this
  # table was introduced, so old bootstrap objects can still be printed.
  variance <- x$variance
  if (is.null(variance)) variance <- rubin_variance_table(list(within = x$within,
    between = x$between, total = x$total, m = x$m,
    estimate = stats::setNames(x$coefficients[, "Estimate"], rownames(x$coefficients))))
  print(variance, digits = digits, ...)
  cat("Total = Within + Between + Finite.repeat; Finite.repeat = Between /", x$m, ".\n")
  cat("Standard errors use the Rubin bootstrap adaptation; t intervals are approximate.\n")
  invisible(x)
}

#' Extract pooled estimates
#' @param object A combined dipmix model.
#' @param ... Unused.
#' @return Named parameter estimates on the pooling scale.
#' @export
coef.dipmix_combined <- function(object, ...) knit_extraction(object$pool$estimate, "Coefficients")

#' Extract the Rubin-corrected covariance
#' @param object A combined dipmix model.
#' @param ... Unused.
#' @return The total parameter covariance matrix.
#' @export
vcov.dipmix_combined <- function(object, ...) knit_extraction(object$pool$total, "Covariance of estimates or predictions")

#' Obtain Rubin-corrected parameter intervals
#' @param object A combined dipmix model.
#' @param parm Parameter names or positions; defaults to all.
#' @param level Interval probability.
#' @param ... Unused.
#' @return A matrix with lower and upper limits on the pooling scale.
#' @export
confint.dipmix_combined <- function(object, parm, level = .95, ...) {
  tab <- rubin_table(object$pool, level)[, c("Lower", "Upper"), drop = FALSE]
  if (missing(parm)) tab else tab[parm, , drop = FALSE]
}
