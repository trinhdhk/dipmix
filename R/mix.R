#' Fit and combine models with supplied bootstrap weights
#'
#' Fits the same model to each supplied bootstrap dataset, then calls
#' [combine()] with the original fit as `reference`. The main fit supplies the
#' reported estimates and predicted curves. The bootstrap fits supply
#' \out{$W=m^{-1}\sum_k U_k$} and
#' \out{$B=(m-1)^{-1}\sum_k(Q_k-Q_0)(Q_k-Q_0)^\mathsf{T}$};
#' the corrected covariance is \out{$$T=W+(1+1/m)B.$$}
#'
#' When `object` is an empty-data template from [dipme()], no main fit is used.
#' Each bootstrap dataset is fitted using the saved model. Point estimates are
#' the mean fitted parameter estimates, and between-repeat variation is centred
#' on that mean: \out{$$\bar Q=m^{-1}\sum_k Q_k,\qquad
#' B=(m-1)^{-1}\sum_k(Q_k-\bar Q)(Q_k-\bar Q)^\mathsf{T}.$$}
#' `mix.formula()` first makes an empty-data template and then follows exactly
#' the same calculation. TMB scales and correlations are combined on their
#' fitted coordinates, including log scales; Bayesian parameter estimates are
#' the means of the component posterior means.
#'
#' Provide a list of data frames with one weight column of the same name in
#' every dataset, or a stacked data frame with a repeat identifier. The datasets
#' and their bootstrap weights must already exist: this method does not simulate
#' survival probabilities or generate weights. At least two repeats are needed.
#' Both brms and TMB are supported, using the original formula, family and backend.
#' Each repeat normalises its own measurement and subject weights, for both
#' brms and TMB.
#'
#' Column names for the weights are inherited from the main fit when available.
#' If it was fitted using numeric weight vectors, supply a column name explicitly.
#' An explicit `weights` column takes precedence over the main probability setup.
#' Subject weights default to the main subject-weight column, or the first
#' measurement weight when the main fit used that convention. Set
#' `subject_weights = NULL` explicitly to choose the first-measurement convention.
#'
#' Fitting settings are retained from the main fit and may be changed through
#' `...`, for example `iter`, `chains`, `cores` or TMB `control`. Models are fitted
#' sequentially; brms may run chains in parallel according to `cores`. A retained
#' or supplied Bayesian seed is advanced by one for each repeat. The Bayesian
#' priors are retained from the fitted main model, including its default priors.
#' Templates and formula calls retain supplied priors. If no prior is supplied,
#' brms chooses its defaults using each bootstrap dataset. Supply explicit
#' priors when the same data-dependent prior is needed in every repeat.
#' Failed repeats stop the calculation and identify the dataset; none are omitted.
#' @param object An original fitted dipmix model, an empty-data dipmix template,
#'   a two-sided formula or a univariate brms formula. A combined model cannot
#'   be fitted again with mix.
#' @param data A list of bootstrap data frames, or a stacked data frame.
#' @param weights Name of the measurement-weight column. Inherits the original
#'   column setup if neither weights nor probability is supplied.
#' @param subject_weights Optional name of the subject-weight column.
#' @param probability Optional name of a selection-probability column, instead of weights.
#' @param numerator Optional name of a stabilising probability column.
#' @param replicate Column identifying repeats when data is a stacked data frame.
#' @param trials Optional trial-count column. When omitted, retains the original
#'   trial column or matches the main trial counts by subject and time. If tied
#'   measurements have different trial counts, supply a trial column explicitly.
#' @param variables Parameters to retain in [combine()].
#' @param id,time Subject and time column names for a formula call.
#' @param backend,family,prior,stan_backend,draw_hessian,nsim,simulation_seed,include_ranef
#'   Model and draw settings for a formula call; see [dipme()].
#' @param ... Named fitting arguments to [dipme()]. Formula calls save these in
#'   a template. Model-object calls override saved fitting settings; the formula,
#'   response family, backend and priors are retained.
#' @return A dipmix_combined object. Its fits element contains every bootstrap
#'   fit, its reference element is the main fit or NULL, and bootstrap records the
#'   repeat names and weight-column choices. All combined-model methods apply.
#'   `variance` reports within-replicate variance, between-replicate variance,
#'   the finite-repeat contribution and total variance for each selected
#'   parameter. `within`, `between` and `total` contain the full covariance
#'   matrices. These use fitted parameter scales; for TMB, scale parameters
#'   are on log scales. The main fit is excluded from the within-replicate mean.
#'   For an empty-data template or formula call, `template` retains the saved
#'   model settings. Its reference is NULL and all combined-model methods use
#'   the bootstrap mean rather than a main-fit estimate. Predictions keep the
#'   pooling scales described in [predict.dipmix_combined()].
#' @examples
#' d <- simulate_dipmix(40, 4, seed = 12)
#' d$weight <- 1 / d$probability
#' main <- dipme(y ~ time + (1 | id), d, "id", "time",
#'                 weights = "weight", backend = "TMB")
#' first <- second <- d
#' first$weight <- d$weight * exp(0.02 * d$time)
#' second$weight <- d$weight * exp(-0.02 * d$time)
#' pooled <- mix(main, list(first, second))
#' summary(pooled)
#' pooled$variance
#' template <- dipme(y ~ time + (1 | id), data.frame(), "id", "time",
#'                 weights = "weight", backend = "TMB")
#' from_template <- mix(template, list(first, second))
#' from_formula <- mix(y ~ time + (1 | id), list(first, second),
#'                     id = "id", time = "time", weights = "weight", backend = "TMB")
#' coef(from_template)
#' coef(from_formula)
#' @export
mix <- function(object, ...) UseMethod("mix")

#' @rdname mix
#' @export
mix.dipmix <- function(object, data, weights = NULL, subject_weights = NULL,
                             probability = NULL, numerator = NULL, replicate = NULL,
                             trials = NULL, variables = NULL, ...) {
  template <- inherits(object, "dipmix_template")
  if (inherits(object, "dipmix_combined") || (!template && is.null(object$fit)))
    stop("object must be an original fitted dipmix model or an empty-data template.")
  datasets <- bootstrap_datasets(data, replicate)
  setup <- bootstrap_setup(object)
  explicit_weight <- !is.null(weights) || !is.null(probability)
  if (!explicit_weight) {
    weights <- setup$weights
    probability <- setup$probability
  }
  if (missing(subject_weights)) subject_weights <- setup$subject_weights
  if (missing(numerator) && is.null(weights)) numerator <- setup$numerator
  columns <- list(weights = weights, subject_weights = subject_weights,
                  probability = probability, numerator = numerator)
  for (name in names(columns)) bootstrap_column(columns[[name]], name)
  if (is.null(weights) && is.null(probability))
    stop("Supply weights or probability as a bootstrap column name.")
  if (!is.null(trials)) bootstrap_column(trials, "trials")
  # A fitted main model supplies a point estimate and its parameter names.
  # A template has neither: each repeat checks its own fitted quantities,
  # and combine() will calculate their mean after every fit has succeeded.
  if (!template) {
    main_moments <- fit_pooling_moments(object, variables)
    if (any(!is.finite(main_moments$estimate)) || any(!is.finite(main_moments$covariance)))
      stop("The main fit must have finite estimates and covariances.")
  }
  overrides <- list(...)
  if (length(overrides) && (is.null(names(overrides)) || any(!nzchar(names(overrides))) ||
                           anyDuplicated(names(overrides))))
    stop("Further fitting arguments must have distinct names.")
  reserved <- c("formula", "data", "id", "time", "backend", "family", "prior", "prepare",
                "weights", "subject_weights", "probability", "numerator", "trials", "stan_backend")
  if (length(intersect(names(overrides), reserved)))
    stop("The main model, backend and priors must be retained; change only fitting settings.")
  settings <- setup$arguments
  settings[names(overrides)] <- overrides
  # Validate all supplied weights and trial counts before fitting any repeat.
  # Both methods use mean-one subject weights. Each refit repeats this
  # calculation using that repeat's own subject-weight mean.
  trial_arguments <- vector("list", length(datasets))
  for (k in seq_along(datasets)) {
    trial_arguments[k] <- list(tryCatch({
      do.call(dipmix_weights, c(list(data = datasets[[k]], id = object$id, time = object$time,
                                     normalise = TRUE), columns))
      bootstrap_trials(object, datasets[[k]], trials)
    }, error = function(e) stop("Bootstrap dataset ", k, ": ", conditionMessage(e), call. = FALSE)))
  }
  fits <- vector("list", length(datasets))
  names(fits) <- names(datasets)
  for (k in seq_along(datasets)) {
    repeat_settings <- settings
    if (object$backend == "brms" && !is.null(settings$seed) &&
        !(length(settings$seed) == 1L && is.na(settings$seed))) {
      seed <- settings$seed
      if (length(seed) != 1L || !is.numeric(seed) || !is.finite(seed) || seed < 0 ||
          seed != floor(seed) || seed > .Machine$integer.max)
        stop("seed must be a non-negative integer.")
      # Distinct seeds avoid using identical chain randomness in every repeat,
      # while keeping the complete calculation reproducible with one base seed.
      repeat_settings$seed <- as.integer((as.double(seed) + k-1) %% (as.double(.Machine$integer.max)+1))
    }
    arguments <- c(list(formula = object$formula, data = datasets[[k]], id = object$id,
                        time = object$time, backend = object$backend, family = object$family,
                        prior = setup$prior, stan_backend = setup$stan_backend,
                        trials = trial_arguments[[k]]), columns, repeat_settings)
    fits[[k]] <- tryCatch({
      fitted <- do.call(dipme, arguments)
      # Check each fitted covariance before moving to the next dataset, so a
      # failed Hessian or too few posterior samples identifies the repeat.
      moments <- fit_pooling_moments(fitted, variables)
      if (any(!is.finite(moments$estimate)) || any(!is.finite(moments$covariance)))
        stop("The fitted estimates and covariances must be finite.")
      fitted
    }, error = function(e)
      stop("Bootstrap dataset ", k, ": ", conditionMessage(e), call. = FALSE))
  }
  # Each bootstrap covariance contributes once to W. A fitted main model
  # supplies the point estimate and centre for B without counting as a repeat.
  # With a template, there is no reference: combine() uses the repeat mean
  # for both the point estimate and the centre of the between-repeat variance.
  result <- combine(fits, reference = if (template) NULL else object, variables = variables)
  if (template) result$template <- object
  result$bootstrap <- list(names = names(datasets), columns = columns, replicate = replicate)
  result
}

#' Arrange supplied bootstrap datasets in repeat order
#' @param data List of frames or a stacked frame.
#' @param replicate Optional repeat column name.
#' @return Named list of at least two non-empty data frames.
#' @keywords internal
bootstrap_datasets <- function(data, replicate = NULL) {
  if (is.data.frame(data)) {
    if (is.null(replicate)) stop("Supply replicate for stacked bootstrap data, or use a list of datasets.")
    bootstrap_column(replicate, "replicate")
    if (!replicate %in% names(data) || anyNA(data[[replicate]]))
      stop("replicate must name a column with observed repeat identifiers.")
    labels <- as.character(data[[replicate]])
    data <- split(data, factor(labels, levels = unique(labels)), drop = TRUE)
  } else if (!is.null(replicate)) stop("replicate is used only with stacked data.")
  if (!is.list(data) || length(data) < 2L ||
      !all(vapply(data, function(d) is.data.frame(d) && nrow(d) > 0L, logical(1))))
    stop("Supply at least two non-empty bootstrap datasets.")
  if (is.null(names(data))) names(data) <- as.character(seq_along(data))
  # The saved data of a dipmix fit include its two calculated weight columns.
  # Remove those columns so each refit calculates them from the supplied raw
  # bootstrap weight column. Other reserved names still receive the usual check.
  lapply(data, function(d) {
    d[, !names(d) %in% c(".dipmix_weight", ".dipmix_subject_weight"), drop = FALSE]
  })
}

#' Recover column names and fitting settings from the main fit
#' @param object An original dipmix fit.
#' @return Original weighting choices, priors and fitting settings.
#' @keywords internal
bootstrap_setup <- function(object) {
  setup <- object$setup
  if (is.null(setup)) {
    # Older fits did not store settings. Literal column names in the original
    # call are safe to read; evaluating that call could depend on changed data.
    arguments <- object$specification$arguments
    setup <- list(weights = object$call$weights, probability = object$call$probability,
                  subject_weights = object$call$subject_weights, numerator = object$call$numerator,
                  prior = arguments$prior, stan_backend = arguments$backend,
                  arguments = arguments[setdiff(names(arguments), c("formula", "data", "family",
                    "prior", "backend", "stanvars"))])
  }
  if (is.null(setup$arguments)) setup$arguments <- list()
  # A fitted Bayesian model records its realised default priors. A template
  # retains the supplied priors, allowing brms to choose defaults from each
  # repeat's data when no explicit prior was supplied.
  if (object$backend == "brms" && !is.null(object$fit)) setup$prior <- object$fit$prior
  if (object$backend == "TMB") setup$prior <- NULL
  if (is.null(setup$stan_backend)) setup$stan_backend <- "cmdstanr"
  setup
}

#' Check a bootstrap column choice
#' @param column A column name or NULL.
#' @param label Argument name for the error message.
#' @return Invisibly NULL, or an error if no single column name is supplied.
#' @keywords internal
bootstrap_column <- function(column, label) {
  if (!is.null(column) && (!is.character(column) || length(column) != 1L ||
                           is.na(column) || !nzchar(column)))
    stop(label, " must be a single column name for bootstrap datasets.")
  invisible(NULL)
}

#' Retain binomial trial counts when refitting a bootstrap dataset
#' @param object An original fit.
#' @param data One bootstrap dataset.
#' @param trials Optional supplied trial column.
#' @return A trial column name, a matched vector, or NULL for formula-defined trials.
#' @keywords internal
bootstrap_trials <- function(object, data, trials = NULL) {
  # A trials() response addition already supplies counts. Passing them again
  # through dipmix's argument would specify the same quantity twice.
  if (!object$trial_argument) {
    if (!is.null(trials) && !is.null(object$trial_source))
      stop("The formula supplies trials; retain its trial column in every dataset.")
    if (!is.null(object$trial_source)) {
      counts <- weight_vector(object$trial_source, data, "trials")
      if (any(counts != floor(counts))) stop("trials must be positive integers.")
    }
    if (!is.null(trials)) {
      counts <- weight_vector(trials, data, "trials")
      if (any(counts != floor(counts))) stop("trials must be positive integers.")
    }
    return(trials)
  }
  if (is.null(trials)) trials <- object$trial_source
  if (!is.null(trials)) {
    counts <- weight_vector(trials, data, "trials")
    if (any(counts != floor(counts))) stop("trials must be positive integers.")
    return(trials)
  }
  # Trial vectors are attached to visits, rather than row positions. Match by
  # subject and time so that shuffled bootstrap rows retain the correct counts.
  original <- object$data
  key <- function(d) paste(as.character(d[[object$id]]), as.character(d[[object$time]]), sep = "\r")
  original_key <- key(original)
  # A shared subject and time may identify several processing methods. Matching
  # is harmless when their trial counts agree; otherwise a row-specific trial
  # column is needed to avoid assigning one method's count to another method.
  tied <- duplicated(original_key) | duplicated(original_key, fromLast = TRUE)
  if (any(tied)) {
    counts <- split(object$trial_values[tied], original_key[tied])
    if (any(vapply(counts, function(n) length(unique(n)) > 1L, logical(1))))
      stop("Trial counts differ at tied subject and time values; supply a trials column for bootstrap data.")
  }
  index <- match(key(data), original_key)
  if (anyNA(index)) stop("Supply a trials column for visits absent from the main fit.")
  object$trial_values[index]
}

#' @rdname mix
#' @export
mix.default <- function(object, ...) {
  stop("object must be an original fitted dipmix model, an empty-data template or a formula.")
}

#' @rdname mix
#' @export
mix.formula <- function(object, data, id, time, weights = NULL, subject_weights = NULL,
    probability = NULL, numerator = NULL, replicate = NULL, trials = NULL,
    variables = NULL, backend = c("brms", "TMB"), family = stats::gaussian(),
    prior = NULL, stan_backend = c("cmdstanr", "rstan"), draw_hessian = FALSE,
    nsim = 4000, simulation_seed = NULL, include_ranef = FALSE, ...) {
  # Use the same empty-data path as a saved template, so formula calls and
  # template calls retain identical weighting, prior and fitting choices.
  template <- dipme(object, data.frame(), id = id, time = time, weights = weights,
    subject_weights = subject_weights, probability = probability, numerator = numerator,
    trials = trials, backend = backend, family = family, prior = prior,
    stan_backend = stan_backend, draw_hessian = draw_hessian, nsim = nsim,
    simulation_seed = simulation_seed, include_ranef = include_ranef, ...)
  mix(template, data, replicate = replicate, variables = variables)
}

#' @rdname mix
#' @export
mix.brmsformula <- mix.formula
