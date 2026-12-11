#' Summarise a double weighted fit
#'
#' Reports regression coefficients, subject effects and family parameters.
#' TMB intervals use approximate standard errors from the fitted likelihood.
#' Bayesian summaries include sampling diagnostics. Effective sample sizes for
#' the weights measure how concentrated the weights are.
#' @param object A fitted dipmix model.
#' @param prob Interval probability, as in the brms summary; defaults to 0.95.
#' @param probs Optional two interval probabilities, as in [fixef.dipmix()].
#'   Supply this instead of `prob`. brms summaries require symmetric limits.
#' @param ... Further arguments to the brms summary. Unused for TMB.
#' @param priors Prior tables are available through `object$priors` and are
#'   omitted from the printed summary.
#' @return A `summary.dipmix` object with statistical tables, weight information
#'   and convergence results. [print.summary.dipmix()] prints labelled sections.
#' @export
summary.dipmix <- function(object, prob = .95, probs = NULL, ..., priors = FALSE) {
  if (inherits(object, "dipmix_template")) dipmix_abort("Fit the template with mix() before calculating model summaries.")
  if (!is.null(probs) && !missing(prob)) dipmix_abort("Supply prob or probs, not both.")
  if (is.null(probs)) {
    check_prediction(NA, prob)
    probs <- c((1-prob)/2, (1+prob)/2)
  }
  check_effect_arguments(TRUE, FALSE, probs, list())
  if (object$backend == "brms" && abs(sum(probs)-1) > 1e-8)
    dipmix_abort("brms summaries require symmetric probabilities.")
  result <- if (object$backend == "brms") summary(object$fit, prob = diff(probs), priors = FALSE, ...) else {
    fixed <- fixef(object, probs = probs, ...)
    # Give both the brms-style interval table and the familiar glmmTMB Wald
    # table. Neither contains sampling diagnostics: TMB estimates a likelihood.
    z <- fixed[, "Estimate"] / fixed[, "Est.Error"]
    wald <- cbind(Estimate = fixed[, "Estimate"], `Std. Error` = fixed[, "Est.Error"],
                  `z value` = z, `Pr(>|z|)` = 2*stats::pnorm(-abs(z)))
    moments <- tmb_varcorr_moments(object)
    group <- tmb_group_summary(object, moments, probs)
    # ADREPORT supplies delta-method errors for family parameters in their
    # statistical units, avoiding log-scale and unconstrained-coordinate rows.
    auxiliary <- tmb_family_moments(object)
    dispersion <- effect_table(auxiliary$estimate, sqrt(auxiliary$variance), probs)
    list(fixed = fixed, coefficients = list(cond = wald, zi = NULL, disp = NULL),
         random = stats::setNames(list(group), object$id), dispersion = dispersion,
         covariance = object$fit$Sigma, convergence = object$fit$opt$convergence,
         positive_definite = object$fit$pdHess, gradient = object$fit$gradient,
         family = object$family$family, link = object$family$link)
  }
  structure(list(model = result, backend = object$backend,
                 formula = object$formula, priors = dipmix_saved_priors(object),
                 normalisation = object$weights$normalisation,
                 mean_subject_weight = mean(object$weights$subject_raw),
                 ess = object$weights$ess, subjects = length(object$weights$labels),
                 observations = nrow(object$data)), class = "summary.dipmix")
}

#' Print a double weighted fit
#' @param x A fitted dipmix model.
#' @param digits Number of digits for printed estimates.
#' @param ... Further summary arguments.
#' @return Invisibly, the fitted object.
#' @export
print.dipmix <- function(x, digits = 3, ...) {
  print(summary(x, ...), digits = digits)
  invisible(x)
}

#' Print the summary of a double weighted fit
#' @param x A dipmix summary.
#' @param digits Number of digits for printed estimates.
#' @param ... Further print arguments, passed to brms summaries or TMB tables.
#' @return Invisibly, the summary.
#' @export
print.summary.dipmix <- function(x, digits = 3, ...) {
  cat("Double inverse probability weighted mixed model (", x$backend, ")\n", sep = "")
  print(x$formula)
  cat(x$subjects, "subjects;", x$observations, "measurements\n")
  mean_weight <- if (is.null(x$mean_subject_weight)) x$normalisation else x$mean_subject_weight
  cat("Mean subject weight:", format(mean_weight), "\n")
  cat("Effective sample sizes:", collapse_text(sprintf_text("%s %s", names(x$ess), round(x$ess, 1)), "; "), "\n")
  if (x$backend == "brms") print(x$model, digits = digits, ...) else {
    cat("Estimation: maximum weighted likelihood (RTMB; Laplace approximation)\n")
    print_tmb_sections(x$model, x$subjects, digits, ...)
    cat("\nOptimisation convergence:", x$model$convergence,
        "; positive definite Hessian:", x$model$positive_definite,
        "; largest absolute gradient:", format(x$model$gradient, digits = digits), "\n")
    cat("Limits use a normal approximation.\n")
  }
  cat("Intervals condition on the supplied selection weights.\n")
  invisible(x)
}

#' Print an unfitted specification
#' @param x A prepared dipmix specification.
#' @param ... Unused.
#' @return Invisibly, the specification.
#' @export
print.dipmix_spec <- function(x, ...) {
  cat("Prepared double weighted model (", x$backend, ")\n", sep = "")
  print(x$formula)
  cat("Mean subject weight:", mean(x$weights$subject_raw), "\n")
  invisible(x)
}

#' Predict a trajectory from a double weighted model
#'
#' With `re_formula = NA`, sets subject effects to zero. For non-linear links
#' this is the response at zero subject effects, rather than the response averaged
#' over their distribution. With `re_formula = NULL`, uses fitted subject effects.
#' TMB confidence limits use the estimated parameter covariance and the delta method;
#' they are available only with `re_formula = NA`.
#' @param object A fitted dipmix model.
#' @param newdata A data frame; defaults to the fitted data in original row order.
#' @param re_formula NA for zero subject effects, NULL for fitted subject effects.
#' @param type `"response"` for the expected outcome or `"link"` for the predictor.
#' @param interval `"none"` or `"confidence"`.
#' @param level Interval probability, between zero and one.
#' @param trials Trial counts for new binomial observations. A column name or
#'   numeric vector. Fitting with a trial column reuses that column in newdata.
#' @param simulate If TRUE, return [posterior_predict()] draws of future
#'   observations instead of expected-response summaries. TMB requires stored
#'   normal draws. With `type = "link"`, returns [posterior_linpred()] draws.
#' @param ... Further arguments to the brms prediction method.
#' @return With `simulate = TRUE`, a draws by observation matrix or array.
#'   Otherwise a numeric vector, or a matrix with fitted values and interval limits.
#'   For brms category probabilities, returns an observation by category matrix,
#'   or an observation by category by summary array when intervals are specified.
#' @export
predict.dipmix <- function(object, newdata = NULL, re_formula = NA,
                           type = c("response", "link"),
                           interval = c("none", "confidence"), level = .95, trials = NULL,
                           simulate = FALSE, ...) {
  if (inherits(object, "dipmix_template")) dipmix_abort("Fit the template with mix() before calculating predictions.")
  type <- match.arg(type)
  interval <- match.arg(interval)
  if (!is.logical(simulate) || length(simulate) != 1L || is.na(simulate)) dipmix_abort("simulate must be TRUE or FALSE.")
  if (simulate) return(if (type == "response")
    posterior_predict(object, newdata = newdata, re_formula = re_formula, trials = trials, ...) else
    posterior_linpred(object, newdata = newdata, re_formula = re_formula, trials = trials, ...))
  check_prediction(re_formula, level)
  newdata <- prediction_data(object, newdata, trials)
  if (object$backend == "brms") {
    draws <- if (type == "response")
      brms::posterior_epred(object$fit, newdata = newdata, re_formula = re_formula, ...) else
      brms::posterior_linpred(object$fit, newdata = newdata, re_formula = re_formula, ...)
    return(summarise_prediction_draws(draws, interval, level))
  }
  if (length(list(...))) dipmix_abort("TMB predictions do not accept further arguments.")
  moments <- tmb_prediction_moments(object, newdata, re_formula, type, interval != "none")
  if (interval == "none") return(moments$mean)
  se <- sqrt(moments$variance)
  z <- stats::qnorm((1 + level) / 2)
  result <- cbind(fit = as.vector(moments$mean), lower = moments$inverse(moments$estimate - z*se),
        upper = moments$inverse(moments$estimate + z*se))
  if (!is.null(dim(moments$mean))) result <- array(result,
    c(dim(moments$mean),3L),dimnames=c(dimnames(moments$mean),list(c("fit","lower","upper"))))
  result
}

#' Check prediction choices
#' @param re_formula Subject effect choice.
#' @param level Interval probability.
#' @return Invisibly, NULL.
#' @keywords internal
check_prediction <- function(re_formula, level) {
  if (!(is.null(re_formula) || (length(re_formula) == 1L && is.na(re_formula))))
    dipmix_abort("re_formula must be NULL or NA.")
  if (length(level) != 1L || !is.numeric(level) || !is.finite(level) || level <= 0 || level >= 1)
    dipmix_abort("level must lie strictly between zero and one.")
  invisible(NULL)
}

#' Recreate prediction matrices using fitted factor levels and transformations
#' @param object A dipmix model.
#' @param newdata Prediction data.
#' @return Fixed and subject design matrices.
#' @keywords internal
.prediction_design <- function(object, newdata) {
  d <- object$design
  fixed <- stats::model.frame(d$fixed_terms, newdata, xlev = d$fixed_levels,
                             na.action = stats::na.fail)
  random <- stats::model.frame(d$random_terms, newdata, xlev = d$random_levels,
                              na.action = stats::na.fail)
  X <- stats::model.matrix(d$fixed_terms, fixed, contrasts.arg = d$fixed_contrasts)
  Z <- stats::model.matrix(d$random_terms, random, contrasts.arg = d$random_contrasts)
  if (d$family_code %in% 20:23) X <- X[,colnames(X) != "(Intercept)",drop=FALSE]
  if (d$family_code == 24L) {
    X <- .category_design(X,d$category$nonreference)
    Z <- .category_design(Z,d$category$nonreference)
  }
  if (!identical(colnames(X), colnames(d$X)) || !identical(colnames(Z), colnames(d$Z)))
    dipmix_abort("Prediction coefficients do not agree with the fitted model.")
  list(X = X, Z = Z)
}

#' Draw model parameters from a weighted posterior
#'
#' TMB fits use stored inverse-Hessian normal draws, transformed to brms
#' parameter names and scales. These are likelihood approximations, not MCMC
#' samples; see [add_tmb_draws()].
#' @param object A Bayesian dipmix model or TMB fit with stored normal draws.
#' @param variables Optional brms parameter names for stored TMB draws.
#' @param ... Arguments to posterior::as_draws_matrix.
#' @return A posterior draws matrix with brms parameter names.
#' @export
posterior_draws <- function(object, ...) UseMethod("posterior_draws")

#' @rdname posterior_draws
#' @export
posterior_draws.dipmix <- function(object, variables = NULL, ...) {
  if (object$backend == "TMB") {
    model <- stored_tmb_brmsfit(object, isTRUE(object$samples$include_ranef))
    result <- posterior::as_draws_matrix(model$fit, ...)
    if (!is.null(variables)) result <- posterior::subset_draws(result, variable = variables)
    attr(result, "dipmix_approximation") <- model$dipmix_approximation
    return(result)
  }
  require_bayesian(object)
  result <- posterior::as_draws_matrix(object$fit, ...)
  if (!is.null(variables)) result <- posterior::subset_draws(result, variable = variables)
  result
}

#' Draw expected responses from a weighted posterior
#'
#' TMB uses stored normal likelihood draws through [as_brmsfit()].
#' These are not posterior samples. See [add_tmb_draws()].
#' @param object A Bayesian dipmix model or TMB fit with stored normal draws.
#' @param newdata Prediction data; defaults to data in original row order.
#' @param re_formula NA for zero subject effects, NULL for fitted subject effects.
#' @param trials Trial counts for new binomial observations; see [predict.dipmix()].
#' @param ... Further arguments to brms::posterior_epred.
#' @return A matrix with draws in rows and observations in columns.
#' @export
posterior_epred <- function(object, ...) UseMethod("posterior_epred")

#' @rdname posterior_epred
#' @exportS3Method brms::posterior_epred
#' @export
posterior_epred.dipmix <- function(object, newdata = NULL, re_formula = NA, trials = NULL, ...) {
  if (object$backend == "TMB") return(tmb_draw_prediction(object, "posterior_epred", newdata, re_formula, trials, ...))
  require_bayesian(object)
  check_prediction(re_formula, .95)
  newdata <- prediction_data(object, newdata, trials)
  brms::posterior_epred(object$fit, newdata = newdata, re_formula = re_formula, ...)
}

#' Draw future outcomes from a weighted posterior
#'
#' TMB uses stored normal likelihood draws and adds observation variation
#' from the fitted family. These are not Bayesian posterior predictive samples.
#' @param object A Bayesian dipmix model or TMB fit with stored normal draws.
#' @param newdata Prediction data; defaults to data in original row order.
#' @param re_formula NA for zero subject effects, NULL for fitted subject effects.
#' @param trials Trial counts for new binomial observations; see [predict.dipmix()].
#' @param ... Further arguments to brms::posterior_predict.
#' @return A draws by observations matrix, including outcome variation.
#' @export
posterior_predict <- function(object, ...) UseMethod("posterior_predict")

#' @rdname posterior_predict
#' @exportS3Method brms::posterior_predict
#' @export
posterior_predict.dipmix <- function(object, newdata = NULL, re_formula = NA, trials = NULL, ...) {
  if (object$backend == "TMB") return(tmb_draw_prediction(object, "posterior_predict", newdata, re_formula, trials, ...))
  require_bayesian(object)
  check_prediction(re_formula, .95)
  newdata <- prediction_data(object, newdata, trials)
  brms::posterior_predict(object$fit, newdata = newdata, re_formula = re_formula, ...)
}

#' Summarise parameters in a weighted posterior
#'
#' TMB summaries describe stored normal likelihood draws, using brms parameter
#' names and scales. The usual [base::summary()] retains likelihood estimates
#' and Hessian errors without Monte Carlo variation.
#' @param x A Bayesian dipmix model or TMB fit with stored normal draws.
#' @param ... Further arguments to brms::posterior_summary.
#' @return A matrix of posterior means, standard deviations and quantiles.
#' @export
posterior_summary <- function(x, ...) UseMethod("posterior_summary")

#' @rdname posterior_summary
#' @exportS3Method brms::posterior_summary
#' @export
posterior_summary.dipmix <- function(x, ...) {
  if (x$backend == "TMB") {
    model <- stored_tmb_brmsfit(x, isTRUE(x$samples$include_ranef))
    result <- brms::posterior_summary(model, ...)
    attr(result, "dipmix_approximation") <- model$dipmix_approximation
    return(result)
  }
  require_bayesian(x)
  brms::posterior_summary(x$fit, ...)
}

#' Draw linear predictors from a weighted posterior
#'
#' TMB evaluates stored normal likelihood draws, without observation noise.
#' @param object A Bayesian dipmix model or TMB fit with stored normal draws.
#' @param transform Whether to apply the inverse link to each draw.
#' @param newdata Prediction data; defaults to data in original row order.
#' @param re_formula NA for zero subject effects, NULL for fitted subject effects.
#' @param trials Trial counts for new binomial observations; see [predict.dipmix()].
#' @param ... Further arguments to brms::posterior_linpred.
#' @return A matrix with draws in rows and observations in columns.
#' @export
posterior_linpred <- function(object, transform = FALSE, ...) UseMethod("posterior_linpred")

#' @rdname posterior_linpred
#' @exportS3Method brms::posterior_linpred
#' @export
posterior_linpred.dipmix <- function(object, transform = FALSE, newdata = NULL,
                                    re_formula = NA, trials = NULL, ...) {
  if (object$backend == "TMB") return(tmb_draw_prediction(object, "posterior_linpred", newdata, re_formula, trials,
                                                        transform = transform, ...))
  require_bayesian(object)
  check_prediction(re_formula, .95)
  newdata <- prediction_data(object, newdata, trials)
  brms::posterior_linpred(object$fit, transform = transform, newdata = newdata,
                         re_formula = re_formula, ...)
}

#' Check that posterior draws exist
#' @param object A dipmix model.
#' @return Invisibly, NULL, or an error for likelihood fits.
#' @keywords internal
require_bayesian <- function(object) {
  if (object$backend != "brms") dipmix_abort("Posterior methods require a Bayesian brms fit.")
  invisible(NULL)
}

# Plot the expected response and its interval at supplied covariate values.
conditional_grid <- function(object, newdata, x = object$time, group = NULL,
                              re_formula = NA, level = .95, category = NULL,
                              ..., plot = TRUE) {
  if (!is.logical(plot) || length(plot) != 1L || is.na(plot)) {
    dipmix_abort("plot must be TRUE or FALSE.")
  }
  if (plot && !requireNamespace("ggplot2", quietly = TRUE)) dipmix_abort("Install ggplot2 to plot trajectories.")
  if (!all(c(x, group) %in% names(newdata))) dipmix_abort("x and group must name prediction columns.")
  pr <- stats::predict(object, newdata, re_formula = re_formula,
                       interval = "confidence", level = level, ...)
  if (length(dim(pr)) == 3L) {
    if (is.null(category)) dipmix_abort("Choose a category to plot its predicted probability.")
    if (is.character(category)) category <- match(category, dimnames(pr)[[2L]])
    if (length(category) != 1L || is.na(category) || category < 1 || category > dim(pr)[2L])
      dipmix_abort("Choose an observed response category by name or position.")
    pr <- matrix(pr[, category, ], nrow = nrow(newdata), dimnames = list(NULL, c("fit", "lower", "upper")))
  }
  d <- cbind(newdata, as.data.frame(pr))
  # Use a single curve when no grouping covariate is given. Sorting is handled
  # by geom_line; the original grid is retained in the returned plot data.
  d$.dipmix_x <- d[[x]]
  d$.dipmix_curve <- if (is.null(group)) factor("Trajectory") else factor(d[[group]])
  if (!plot) return(d)
  ggplot2::ggplot(d, ggplot2::aes(x = .data$.dipmix_x, y = .data$fit,
                                colour = .data$.dipmix_curve, fill = .data$.dipmix_curve)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
                        alpha = .15, colour = NA) +
    ggplot2::geom_line() + ggplot2::labs(x = x, y = "Expected response",
                                       colour = group, fill = group) +
    ggplot2::theme_minimal()
}

#' Obtain prediction means and delta method variances
#' @param object A TMB dipmix fit.
#' @param newdata Prepared prediction data.
#' @param re_formula Subject effect choice.
#' @param type Response or link predictions.
#' @param uncertainty Whether to calculate variances.
#' @return Means, estimates and variances on the interval scale, and its inverse.
#' @keywords internal
tmb_prediction_moments <- function(object, newdata, re_formula, type, uncertainty = TRUE) {
  m <- .prediction_design(object, newdata)
  if (object$design$family_code %in% 20:24)
    return(.category_prediction_moments(object,newdata,m,re_formula,type,uncertainty))
  p <- ncol(m$X)
  eta <- as.vector(m$X %*% object$fit$coefficients[seq_len(p)])
  if (is.null(re_formula)) {
    index <- match(as.character(newdata[[object$id]]), object$weights$labels)
    if (length(index) != nrow(newdata) || anyNA(index)) dipmix_abort("Conditional predictions require known subjects.")
    eta <- eta + rowSums(m$Z * t(object$fit$modes[, index, drop = FALSE]))
  }
  trial_counts <- attr(newdata, "dipmix_trials")
  p <- ncol(m$X)
  # Predict the response mean, including lognormal and mixture adjustments.
  # For intervals use all estimated parameters: the lognormal mean depends
  # on sigma and zero-inflated means also depend on the mixing probability.
  response <- function(parameters) {
    predictor <- eta + as.vector(m$X %*% (parameters[seq_len(p)] - object$fit$coefficients[seq_len(p)]))
    if (type == "link") predictor else .tmb_response(object, predictor, trial_counts, parameters)
  }
  mean <- response(object$fit$coefficients)
  if (!uncertainty) return(list(mean = mean))
  if (is.null(re_formula)) dipmix_abort("TMB confidence intervals require re_formula = NA.")
  code <- object$design$family_code
  # Work on a scale that keeps interval limits inside the response mean range.
  bounded <- type == "response" && code %in% c(2L, 6L,17:19)
  positive <- type == "response" && (code %in% c(1L, 4L, 5L, 7:15) || object$family$link == "log")
  transform <- if (bounded) function(x) {
    maximum <- if (code %in% c(2L,17:19)) trial_counts else rep(1,length(x))
    result <- stats::qlogis(x/pmax(maximum,1))
    result[maximum==0] <- 0
    result
  } else
    if (positive) log else identity
  inverse <- if (bounded) function(x) stats::plogis(x) * if (code %in% c(2L,17:19)) trial_counts else 1 else
    if (positive) exp else identity
  # Central differences give the derivative of each transformed mean. TMB's
  # covariance includes associations between fixed effects and dispersions.
  parameters <- object$fit$coefficients
  derivative <- matrix(0, nrow(m$X), length(parameters))
  for (k in seq_along(parameters)) {
    h <- 1e-5 * max(1, abs(parameters[k]))
    upper <- lower <- parameters
    upper[k] <- upper[k] + h
    lower[k] <- lower[k] - h
    derivative[, k] <- (transform(response(upper)) - transform(response(lower))) / (2*h)
  }
  variance <- pmax(0, rowSums((derivative %*% object$fit$vcov) * derivative))
  list(mean = mean, estimate = transform(mean), variance = variance, inverse = inverse)
}

#' Arrange subject covariance summaries on statistical scales
#' @param object A TMB dipmix fit supplying coefficient labels.
#' @param moments Derived covariance moments, or a Rubin pool of these moments.
#' @param probs Interval probabilities.
#' @return A standard-deviation and correlation summary matrix.
#' @keywords internal
tmb_group_summary <- function(object, moments, probs) {
  q <- ncol(object$design$Z)
  # Each covariance block has q standard deviations followed by q squared
  # correlations in column order. Retain only the distinct off-diagonal pairs.
  pairs <- which(upper.tri(matrix(0, q, q)), arr.ind = TRUE)
  index <- c(seq_len(q), q + (pairs[,2L]-1L)*q + pairs[,1L])
  if (is.null(moments$total)) {
    result <- effect_table(moments$estimate[index], sqrt(diag(moments$covariance))[index], probs)
  } else {
    selected <- list(estimate = moments$estimate[index],
                     total = diag(moments$total)[index], df = moments$df[index])
    result <- effect_pool_table(selected, probs)
  }
  labels <- sub("^\\(Intercept\\)$", "Intercept", colnames(object$design$Z))
  rownames(result) <- c(sprintf("sd(%s)", label_text(labels)),
    if (nrow(pairs)) sprintf_text("cor(%s,%s)", labels[pairs[,1L]], labels[pairs[,2L]], .minimum = 1L))
  result
}

#' Obtain family parameter estimates and marginal variances
#' @param object A TMB dipmix fit.
#' @return Named estimates and delta-method variances on statistical scales.
#' @keywords internal
tmb_family_moments <- function(object) {
  table <- object$fit$report
  table <- table[rownames(table) %in% c("sigma", "shape", "nu", "extra", "alpha"), , drop = FALSE]
  labels <- rownames(table)
  # Use the usual response-family names rather than the shared likelihood names.
  labels[labels == "extra"] <- if (object$design$family_code %in% c(10L,11L,18L,19L)) "zi" else "hu"
  if (object$design$family_code %in% c(6L,17L,19L)) labels[labels == "shape"] <- "phi"
  list(estimate = stats::setNames(table[, "Estimate"], labels),
       variance = stats::setNames(table[, "Std. Error"]^2, labels))
}

#' Print statistical sections of a TMB summary
#' @param model Fixed, subject and family parameter summary tables.
#' @param subjects Number of subjects.
#' @param digits Printed digits.
#' @param ... Further table printing arguments.
#' @return Invisibly NULL.
#' @keywords internal
print_tmb_sections <- function(model, subjects, digits, ...) {
  cat("Family:", model$family, "\nLink:", model$link, "\n")
  cat("\nGroup-Level Effects:\n")
  for (group in names(model$random)) {
    cat("~", group, " (", subjects, " subjects)\n", sep = "")
    print(model$random[[group]], digits = digits, ...)
  }
  cat("\nRegression Coefficients:\n")
  # Corrected moments remain available in the summary object. Printing the
  # table alone keeps the model summary readable rather than listing matrices.
  fixed <- model$fixed
  attr(fixed, "rubin") <- NULL
  print(fixed, digits = digits, ...)
  if (nrow(model$dispersion)) {
    cat("\nFamily Specific Parameters:\n")
    print(model$dispersion, digits = digits, ...)
  }
  invisible(NULL)
}
