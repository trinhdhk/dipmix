#' Use TMB normal draws in a brms model
#'
#' Creates an empty brms model and supplies transformed TMB normal draws for
#' brms prediction and plotting. Stan is neither compiled nor run. The weighted
#' likelihood and its covariance have already been estimated by TMB; brms does
#' not refit the model or introduce priors into these draws.
#'
#' Regression coefficients, positive scales, bounded mixture probabilities and
#' covariance parameters are mapped to the corresponding brms quantities. The
#' fixed and subject design matrices are checked before conversion. Subject
#' draws are included only when `include_ranef = TRUE`. Their labels follow the
#' grouping levels used by brms. Binomial trial counts are retained.
#'
#' This is an approximate likelihood calculation, not a Bayesian fit. Its print
#' and summary methods retain the TMB report, without MCMC diagnostics. The CSV
#' representation used by rstan records the normal density on TMB's fitted
#' coordinates as `lp__`; this is not a posterior or weighted model log density.
#' Do not use this object for Bayes factors, MCMC diagnostics or refitting.
#' @param object A TMB dipmix fit or combined bootstrap fit.
#' @param nsim Number of normal draws; defaults to 4000.
#' @param seed Optional seed; see [tmb_draws()].
#' @param include_ranef Include joint draws of fitted subject effects.
#' @param draws Optional matrix from [tmb_draws()] for this model. Supplying it
#'   avoids drawing again. It must contain the complete fitted coordinates, and
#'   subject coordinates when `include_ranef = TRUE`.
#'   With no explicit `nsim`, `seed` or `draws`, reuses stored draws when
#'   available; [draw_hessian()] replaces those draws.
#' @return A `dipmix_brms_approximation` object inheriting from `brmsfit`, with
#'   normal approximation information in `dipmix_approximation`.
#' @seealso [conditional_effects.dipmix()], [brms::brm()], [tmb_draws()]
#' @export
as_brmsfit <- function(object, nsim = 4000, seed = NULL, include_ranef = FALSE, draws = NULL) {
  if (!requireNamespace("brms", quietly = TRUE) || !requireNamespace("rstan", quietly = TRUE))
    stop("Install brms and rstan to use TMB draws in brms; a Stan compiler is not needed.")
  if (!inherits(object, "dipmix") || object$backend != "TMB")
    stop("as_brmsfit requires a fitted TMB dipmix model.")
  if (!is.logical(include_ranef) || length(include_ranef) != 1L || is.na(include_ranef))
    stop("include_ranef must be TRUE or FALSE.")
  if (is.null(draws) && missing(nsim) && is.null(seed) && is.environment(object$samples) &&
      !is.null(object$samples$draws) && (!include_ranef || isTRUE(object$samples$include_ranef)))
    return(stored_tmb_brmsfit(object, include_ranef))
  first <- if (inherits(object, "dipmix_combined")) {
    if (is.null(object$reference)) object$fits[[1L]] else object$reference
  } else object
  with_dipmix_seed(seed, {
    if (is.null(draws)) draws <- tmb_draws(object, nsim, include_ranef = include_ranef)
    expected <- c(tmb_parameter_names(first), if (include_ranef) tmb_subject_draw_names(first))
    if (!is.matrix(draws) || !is.numeric(draws) || nrow(draws) < 2L ||
        any(!is.finite(draws)) || anyDuplicated(colnames(draws)) ||
        !setequal(colnames(draws), expected))
      stop("draws must contain at least two finite draws of the complete named TMB coordinates.")
    approximation <- list(estimate = attr(draws, "estimate"), covariance = attr(draws, "covariance"))
    pool <- attr(draws, "rubin")
    if (is.null(approximation$estimate) || is.null(approximation$covariance)) {
      approximation <- tmb_sampling_moments(object, include_ranef)
      pool <- approximation$pool
      approximation$pool <- NULL
    }
    approximation$estimate <- approximation$estimate[expected]
    approximation$covariance <- approximation$covariance[expected, expected, drop = FALSE]
    draws <- draws[, expected, drop = FALSE]
    data <- first$data
    formula <- first$formula
    # Trial counts in the TMB fit follow its analysis row order. Add a response
    # trials term when the original formula supplied them through an argument.
    if (first$family$family == "binomial" && is.null(formula_trial_column(formula))) {
      trial_name <- first$trial_source
      if (is.null(trial_name)) trial_name <- make.unique(c(names(data), ".dipmix_brms_trials"))[ncol(data)+1L]
      data[[trial_name]] <- first$trial_values
      formula[[2L]] <- call("|", formula[[2L]], call("trials", as.name(trial_name)))
    }
    family <- brms::brmsfamily(first$family$family, link = first$family$link)
    adapter <- brms::brm(formula, data, family = family, empty = TRUE, backend = "rstan")
    stan_data <- brms::make_standata(adapter$formula, data = data, family = family)
    raw <- tmb_brms_draws(first, draws, stan_data, include_ranef)
    # Use the public CSV reader and brms renaming method, avoiding assumptions
    # about the internal slots of a stanfit. The file is removed after reading.
    adapter$fit <- normal_draws_stanfit(raw, draws, approximation)
    adapter <- brms::rename_pars(adapter)
    adapter$algorithm <- "normal_approximation"
    adapter$dipmix_source <- object
    adapter$dipmix_approximation <- c(approximation,
      list(method = "joint normal likelihood approximation", nsim = nrow(draws),
           include_ranef = include_ranef,
           trial_source = formula_trial_column(formula),
           rubin = pool))
    class(adapter) <- c("dipmix_brms_approximation", class(adapter))
    adapter
  })
}

#' Display conditional effects of a double weighted model
#'
#' Bayesian fits use [brms::conditional_effects()]. For TMB, calls [tmb_draws()]
#' and [as_brmsfit()], then uses the same brms grids, summaries and plotting
#' methods. TMB limits are simulated normal-approximation limits; they are not
#' posterior credible intervals. The default sets subject effects to zero.
#' `re_formula = NULL`, or a subject-effect formula, requests joint draws of
#' fitted subject effects. These require the full joint covariance matrix.
#'
#' Combined TMB fits use the Rubin-corrected covariance for the draws. Their
#' simulated limits use a normal approximation, whereas [predict.dipmix_combined()]
#' and the effect extractors use approximate marginal t limits.
#' @param x A fitted dipmix model or brmsfit. Combined dipmix fits are supported
#'   for TMB.
#' @param ... brms conditional-effect choices, such as `effects`, `conditions`,
#'   `prob`, `robust`, `resolution`, `spaghetti` or `method`.
#' @param nsim Number of normal draws for TMB. When omitted, reuses stored
#'   draws if available and compatible with the requested subject effects.
#' @param seed Optional seed, restoring the previous random-number state.
#' @param re_formula Subject effects used in predictions, as in brms.
#' @return A `brms_conditional_effects` object. TMB results carry normal
#'   approximation information in the `dipmix_approximation` attribute.
#' @examples
#' if (requireNamespace("brms", quietly = TRUE) && requireNamespace("rstan", quietly = TRUE)) {
#'   d <- simulate_dipmix(40, 4, seed = 12)
#'   fit <- dip(y ~ time + (1 | id), d, "id", "time",
#'                 weights = rep(1, nrow(d)), backend = "TMB")
#'   effects <- conditional_effects(fit, effects = "time", nsim = 500, seed = 42)
#'   effects$time
#' }
#' @export
conditional_effects <- function(x, ...) {
  if (inherits(x, "brmsfit")) return(brms::conditional_effects(x, ...))
  UseMethod("conditional_effects")
}

#' @rdname conditional_effects
#' @exportS3Method brms::conditional_effects
#' @export
conditional_effects.dipmix <- function(x, ..., nsim = 4000, seed = NULL, re_formula = NA) {
  if (!requireNamespace("brms", quietly = TRUE)) stop("Install brms to calculate conditional effects.")
  with_dipmix_seed(seed, {
    if (x$backend == "brms") {
      if (inherits(x, "dipmix_combined"))
        stop("For combined Bayesian fits, use conditional_plot with a prediction grid.")
      brms::conditional_effects(x$fit, re_formula = re_formula, ...)
    } else {
      include <- !(length(re_formula) == 1L && is.atomic(re_formula) && is.na(re_formula))
      use_stored <- missing(nsim) && is.null(seed) && is.environment(x$samples) &&
        !is.null(x$samples$draws) && (!include || isTRUE(x$samples$include_ranef))
      adapter <- if (use_stored) stored_tmb_brmsfit(x, include) else as_brmsfit(x, nsim, include_ranef = include)
      result <- brms::conditional_effects(adapter, re_formula = re_formula, ...)
      attr(result, "dipmix_approximation") <- adapter$dipmix_approximation
      result
    }
  })
}

#' @rdname conditional_effects
#' @exportS3Method brms::conditional_effects
#' @export
conditional_effects.dipmix_combined <- conditional_effects.dipmix

#' Summarise a TMB normal approximation supplied to brms
#' @param object A dipmix brms approximation.
#' @param ... Arguments to the original TMB summary.
#' @return The original likelihood summary, without MCMC diagnostics.
#' @export
summary.dipmix_brms_approximation <- function(object, ...) summary(object$dipmix_source, ...)

#' Print a TMB normal approximation supplied to brms
#' @param x A dipmix brms approximation.
#' @param ... Arguments to the original TMB printing method.
#' @return Invisibly x.
#' @export
print.dipmix_brms_approximation <- function(x, ...) {
  cat("TMB normal likelihood draws supplied to brms;", x$dipmix_approximation$nsim, "draws\n")
  print(x$dipmix_source, ...)
  invisible(x)
}

#' Map TMB draws to the original brms Stan parameter names
#' @param object A TMB dipmix fit supplying design and parameter names.
#' @param draws Complete draws on fitted TMB coordinates.
#' @param stan_data brms data, including its design matrices and grouping indices.
#' @param include_ranef Whether subject coordinates are present.
#' @return Draws with original brms Stan names, ready for public renaming.
#' @keywords internal
tmb_brms_draws <- function(object, draws, stan_data, include_ranef) {
  X <- object$design$X
  Z <- object$design$Z
  q <- ncol(Z)
  brms_Z <- do.call(cbind, stan_data[paste0("Z_1_", seq_len(q))])
  if (!identical(dim(X), dim(stan_data$X)) || !identical(dim(Z), dim(brms_Z)) ||
      !isTRUE(all.equal(unname(X), unname(stan_data$X), tolerance = 1e-12, check.attributes = FALSE)) ||
      !isTRUE(all.equal(unname(Z), unname(brms_Z), tolerance = 1e-12, check.attributes = FALSE)) ||
      !identical(as.integer(stan_data$M_1), as.integer(q)))
    stop("The brms and fitted TMB design matrices do not agree.")
  p <- ncol(X)
  intercept <- which(colnames(X) == "(Intercept)")
  beta <- setdiff(seq_len(p), intercept)
  raw <- draws[, seq_len(p), drop = FALSE]
  names <- character(p)
  if (length(intercept)) names[intercept] <- "b_Intercept"
  names[beta] <- paste0("b.", seq_along(beta))
  colnames(raw) <- names
  coordinates <- names(object$fit$coefficients)
  sd_index <- which(coordinates == "log_sd")
  sd <- exp(draws[, sd_index, drop = FALSE])
  colnames(sd) <- paste0("sd_1.", seq_len(q))
  raw <- cbind(raw, sd)
  if (q > 1L) {
    pairs <- which(upper.tri(matrix(0, q, q)), arr.ind = TRUE)
    correlations <- t(matrix(vapply(seq_len(nrow(draws)), function(i) {
      parameters <- stats::setNames(draws[i, seq_along(coordinates)], coordinates)
      tmb_varcorr_components(object, parameters)$cor[pairs]
    }, numeric(nrow(pairs))), nrow = nrow(pairs), ncol = nrow(draws)))
    colnames(correlations) <- paste0("cor_1.", seq_len(nrow(pairs)))
    raw <- cbind(raw, correlations)
  }
  # Transform the fitted auxiliary coordinates to brms's statistical units.
  # Student-t nu = 1 + exp(log_nu); beta precision is named phi in brms.
  auxiliary <- list(log_sigma = "sigma", log_shape = if (object$design$family_code == 6L) "phi" else "shape",
                    log_nu = "nu", extra_logit = if (object$design$family_code %in% c(10L,11L)) "zi" else "hu")
  for (name in names(auxiliary)) {
    index <- which(coordinates == name)
    if (!length(index)) next
    value <- if (name == "extra_logit") stats::plogis(draws[, index]) else exp(draws[, index])
    if (name == "log_nu") value <- 1 + value
    raw <- cbind(raw, value)
    colnames(raw)[ncol(raw)] <- auxiliary[[name]]
  }
  if (include_ranef) {
    # Match the brms group numbers to the subject labels used when fitting TMB.
    labels <- as.character(object$data[[object$id]])[
      match(seq_len(stan_data$N_1), stan_data$J_1)]
    subject <- match(labels, object$weights$labels)
    if (anyNA(subject)) stop("brms subject levels do not agree with the fitted TMB subjects.")
    columns <- outer(seq_len(q), subject, function(coefficient, i) (i-1L)*q + coefficient)
    random <- draws[, length(coordinates) + as.vector(t(columns)), drop = FALSE]
    # brms saves one vector per subject coefficient, r_1_1, r_1_2, and so on.
    # Supply subjects fastest within each vector for the public renaming step.
    colnames(random) <- as.vector(outer(seq_along(subject), seq_len(q),
      function(i, coefficient) paste0("r_1_", coefficient, ".", i)))
    raw <- cbind(raw, random)
  }
  if (any(!is.finite(raw))) stop("Normal draws produced non-finite transformed parameters.")
  raw
}

#' Read normal draws through the public rstan CSV method
#' @param raw Draws with original brms Stan parameter names.
#' @param draws Corresponding draws on fitted TMB coordinates.
#' @param approximation Their normal centre and covariance.
#' @return A stanfit containing normal draws, with no Stan sampling performed.
#' @keywords internal
normal_draws_stanfit <- function(raw, draws, approximation) {
  # Evaluate the normal density in the original fitted coordinates. It is only
  # a description of the approximation, not the weighted model likelihood.
  root <- chol(approximation$covariance)
  centred <- sweep(draws, 2L, approximation$estimate, `-`)
  z <- t(backsolve(root, t(centred), transpose = TRUE))
  log_density <- -.5*rowSums(z^2) - sum(log(diag(root))) - .5*ncol(draws)*log(2*pi)
  file <- tempfile("dipmix-normal-", fileext = ".csv")
  on.exit(unlink(file), add = TRUE)
  metadata <- c("# model = dipmix_normal_approximation", paste0("# num_samples = ", nrow(raw)),
    "# num_warmup = 0", "# save_warmup = 0", "# thin = 1", "# id = 1",
    "# sampler_t = Normal_approximation",
    # No Stan timings exist. The reader's optional elapsed-time entries are NA.
    "# Elapsed Time: NA (Warm-up)", "# NA (Sampling)", "# NA (Total)")
  writeLines(c(metadata, paste(c("lp__", colnames(raw)), collapse = ",")), file)
  utils::write.table(cbind(lp__ = log_density, raw), file, sep = ",", quote = FALSE,
                     row.names = FALSE, col.names = FALSE, append = TRUE)
  rstan::read_stan_csv(file)
}
