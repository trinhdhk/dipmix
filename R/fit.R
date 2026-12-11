#' Fit a double inverse probability weighted mixed model
#'
#' Fits one Gaussian vector of subject effects with a common covariance matrix.
#' Random intercepts and slopes, factors and transformed fixed predictors are
#' supported. Subject identifiers cannot also be predictors. Use a formula such as `y ~ time + (1 + time | id)`.
#' The weighted joint log density is
#' \out{$$\sum_{i,j}v_{ij}\log f(y_{ij}\mid b_i,\beta)
#' +\sum_i a_i\log g(b_i\mid\Sigma).$$}
#' Both backends divide observation and subject weights by the mean subject
#' weight. TMB weights the complete Gaussian subject-effect density directly;
#' brms uses its equivalent non-centred representation.
#' Standard deviations
#' retain their model units; they are not multiplied or divided by this mean.
#' Bayesian fitting divides non-LKJ parameter log priors by the mean subject
#' weight, including fixed-effect, scale and family-parameter priors. The LKJ
#' correlation density and automatic parameter Jacobians are unchanged.
#' TMB integrates subject effects using the Laplace approximation and estimates
#' parameters by maximum likelihood. For Gaussian outcomes with an identity link the integral is exact.
#'
#' The method assumes positive, correctly estimated selection probabilities and
#' sufficient adjustment for selection. Fitted intervals condition on the supplied
#' weights. They do not account for estimating survival probabilities.
#' @param formula A two-sided formula. TMB requires exactly one `(terms | id)`
#'   term. brms also accepts a univariate `brms::bf()` formula, with response
#'   additions and auxiliary predictors. All subject terms must use `id`.
#' @param data A data frame. An empty data frame, including `data.frame()`,
#'   returns an unfitted model template for [mix()]. Column names and fitting
#'   settings are saved; no weights, design matrices or model estimates are
#'   calculated until bootstrap data are supplied.
#' @param id,time Names of subject and measurement time columns.
#' @param weights,subject_weights,probability,numerator See [dipmix_weights()].
#' @param backend Either `"brms"` (Bayesian) or `"TMB"` (likelihood).
#' @param family An ordinary R family, brms family, [dipmix_family()] object,
#'   or family name. brms accepts its response families and links. See
#'   [dipmix_family()] for the families implemented in TMB.
#' @param trials Binomial trial counts: a data column name or numeric vector in
#'   original row order. Defaults to one. brms formulas can instead use
#'   `y | trials(n) ~ ...`; supply the trial counts in only one place.
#' @param prior Optional brms priors. TMB does not use priors.
#' @param prepare With non-empty data, return the Stan code and data or TMB
#'   specification without fitting when TRUE. Empty data always return a model
#'   template. Inspect a prepared specification before a long fit.
#' @param ... For brms, further arguments to `brms::brm()` (including `backend`,
#'   chosen instead through `stan_backend`, are not permitted). For TMB, use
#'   `control = list(...)` to pass iteration limits to `stats::nlminb()`.
#' @param stan_backend Stan interface: `"cmdstanr"` or `"rstan"`.
#' @param draw_hessian For TMB, generate and store normal parameter draws after
#'   fitting, enabling the `posterior_*` methods. Defaults to FALSE.
#' @param nsim Number of stored TMB draws when `draw_hessian = TRUE`.
#' @param simulation_seed Optional seed for the TMB draws.
#' @param include_ranef Include fitted subject effects in stored TMB draws.
#' @return A `dipmix` object, or a `dipmix_spec` when `prepare = TRUE`. The
#'   `weights` component records normalisation and effective sample sizes.
#'   Empty data return a `dipmix_template` inheriting from `dipmix`, with
#'   `fit = NULL`. Its weight and trial choices must be column names or NULL.
#'   When this template is passed to [mix()], bootstrap means supply the point
#'   estimates and the between-repeat variance is centred on those means.
#' @export
#' @examples
#' d <- simulate_dipmix(n = 30, visits = 3, seed = 4)
#' fit <- dipme(y ~ time + (1 | id), d, "id", "time",
#'               probability = "probability", backend = "TMB")
#' summary(fit)
#' template <- dipme(y ~ time + (1 | id), data.frame(), "id", "time",
#'                 probability = "probability", backend = "TMB")
#' template
dipme <- function(formula, data, id, time, weights = NULL,
                   subject_weights = NULL, probability = NULL, numerator = NULL,
                   backend = c("brms", "TMB"), family = stats::gaussian(),
                   prior = NULL, prepare = FALSE, trials = NULL,
                   stan_backend = c("cmdstanr", "rstan"), draw_hessian = FALSE,
                   nsim = 4000, simulation_seed = NULL, include_ranef = FALSE, ...) {
  backend <- match.arg(backend)
  stan_backend <- match.arg(stan_backend)
  if (!is.logical(draw_hessian) || length(draw_hessian) != 1L || is.na(draw_hessian))
    stop("draw_hessian must be TRUE or FALSE.")
  if (draw_hessian && (backend != "TMB" || prepare))
    stop("draw_hessian = TRUE requires a fitted TMB model, with prepare = FALSE.")
  # Empty data save the statistical model for later fitting. There are no
  # observations from which to calculate weights or build a design matrix.
  # Retaining the formula itself also retains its environment and functions
  # used in transformations, rather than trying to reconstruct them later.
  if (is.data.frame(data) && nrow(data) == 0L) {
    if (!(inherits(formula, "formula") && length(formula) == 3L) &&
        !inherits(formula, "brmsformula")) stop("formula must be a two-sided formula or brms formula.")
    for (column in list(id, time))
      if (!is.character(column) || length(column) != 1L || is.na(column) || !nzchar(column))
        stop("id and time must be single column names.")
    for (name in c("weights", "subject_weights", "probability", "numerator", "trials"))
      bootstrap_column(get(name), name)
    if (!is.null(weights) && !is.null(probability)) stop("Supply weights or probability, not both.")
    if (!is.null(numerator) && is.null(probability)) stop("numerator requires probability.")
    dots <- list(...)
    if (backend == "TMB" && !is.null(prior)) stop("TMB estimates likelihoods and does not use prior.")
    if (backend == "TMB" && length(setdiff(names(dots), "control")))
      stop("For TMB, only control may be supplied through ... .")
    trial_source <- if (is.null(trials)) formula_trial_column(formula) else trials
    if (!is.null(trials) && !is.null(formula_trial_column(formula)))
      stop("Supply trials in the formula or the argument, not both.")
    # Settings for normal draws are deferred with the model. Each fitted
    # repeat can then use the same draw count and subject-effect choice.
    arguments <- c(dots, list(draw_hessian = draw_hessian, nsim = nsim,
      simulation_seed = simulation_seed, include_ranef = include_ranef))
    return(structure(list(fit = NULL, formula = formula, data = data,
      id = id, time = time, backend = backend, family = family,
      weights = NULL, design = NULL, specification = NULL,
      trial_source = trial_source, trial_values = NULL, trial_argument = !is.null(trials),
      setup = list(weights = weights, subject_weights = subject_weights,
        probability = probability, numerator = numerator, prior = prior,
        stan_backend = stan_backend, arguments = arguments), call = match.call()),
      class = c("dipmix_template", "dipmix")))
  }
  w <- dipmix_weights(data, id, time, weights, subject_weights, probability, numerator,
                      normalise = TRUE)
  # Trial counts refer to the original row order, just like observation weights.
  if (is.null(trials)) trial_values <- rep(1, nrow(data)) else
    trial_values <- weight_vector(trials, data, "trials")
  if (any(trial_values != floor(trial_values))) stop("trials must be positive integers.")
  trial_source <- if (is.character(trials)) trials else NULL
  if (backend == "brms" && is.null(trials)) {
    trial_source <- formula_trial_column(formula)
    if (!is.null(trial_source)) {
      trial_values <- weight_vector(trial_source, data, "trials")
      if (any(trial_values != floor(trial_values))) stop("trials must be positive integers.")
    }
  }
  # TMB also accepts the familiar y | trials(n) response notation.
  tmb_formula <- formula
  if (backend == "TMB" && inherits(formula, "formula") && is.call(formula[[2L]]) &&
      identical(formula[[2L]][[1L]], as.name("|"))) {
    term <- formula[[2L]][[3L]]
    if (!is.call(term) || !identical(term[[1L]], as.name("trials")) || !is.symbol(term[[2L]]))
      stop("TMB response additions currently support trials(column) only.")
    if (!is.null(trials)) stop("Supply trials in the formula or the argument, not both.")
    trial_source <- as.character(term[[2L]])
    trial_values <- weight_vector(trial_source, data, "trials")
    if (any(trial_values != floor(trial_values))) stop("trials must be positive integers.")
    tmb_formula[[2L]] <- formula[[2L]][[2L]]
  }
  dots <- list(...)
  if (backend == "TMB" && !is.null(prior)) stop("TMB estimates likelihoods and does not use prior.")
  if (backend == "TMB" && length(setdiff(names(dots), "control")))
    stop("For TMB, only control may be supplied through ... .")
  if (backend == "brms") {
    if (!requireNamespace("brms", quietly = TRUE)) stop("Install brms for Bayesian fitting.")
    # brms, rather than the TMB response checks, validates its response families,
    # auxiliary predictors and additions such as trials, censoring and truncation.
    if (is.character(family)) family <- brms::brmsfamily(family)
    spec <- brms_spec(formula, w, id, family, prior, stan_backend, dots,
                      if (is.null(trials)) NULL else trial_values[w$order])
    design <- NULL
    family <- spec$brms$family
    fitted <- if (prepare) NULL else do.call(brms::brm, spec$arguments)
  } else {
    if (inherits(formula, "brmsformula"))
      stop("TMB uses an ordinary formula; supply trials through the trials argument.")
    design <- model_design(tmb_formula, w$data, id, family, trial_values[w$order])
    family <- design$family
    spec <- tmb_spec(design, w)
    fitted <- if (prepare) NULL else fit_tmb(spec, dots$control)
  }
  result <- structure(list(fit = fitted, backend = backend, formula = formula,
                 family = family, data = w$data, id = id, time = time,
                 weights = w, design = design, specification = spec,
                 trial_source = trial_source, trial_values = trial_values[w$order],
                 trial_argument = !is.null(trials),
                 setup = list(weights = weights, subject_weights = subject_weights,
                              probability = probability, numerator = numerator,
                              prior = prior, stan_backend = stan_backend, arguments = dots),
                 call = match.call()), class = if (prepare) "dipmix_spec" else "dipmix")
  # An environment retains draws when draw_hessian(fit) is called later, without
  # replacing the fitted estimates. Each newly fitted model has its own store.
  if (backend == "TMB" && !prepare) result$samples <- new.env(parent = emptyenv())
  if (draw_hessian) result <- add_tmb_draws(result, nsim, simulation_seed, include_ranef)
  result
}

#' Print an unfitted model template
#' @param x A dipmix template created with empty data.
#' @param ... Unused.
#' @return Invisibly the template.
#' @export
print.dipmix_template <- function(x, ...) {
  cat("Unfitted double weighted model template (", x$backend, ")\n", sep = "")
  print(x$formula)
  cat("Subject:", x$id, "; time:", x$time, "\n")
  cat("Supply bootstrap data to mix(); point estimates will use the bootstrap mean.\n")
  invisible(x)
}

#' Construct fixed and subject design matrices
#' @param formula Mixed model formula.
#' @param data Ordered data frame.
#' @param id Subject column name.
#' @param family Response family.
#' @param trials Trial counts in analysis row order.
#' @return Matrices, response, terms and factor levels used for prediction.
#' @keywords internal
model_design <- function(formula, data, id, family, trials = rep(1, nrow(data))) {
  if (!inherits(formula, "formula") || length(formula) != 3L)
    stop("formula must be a two-sided formula.")
  if (!is.symbol(formula[[2L]])) stop("The response must be a single data column.")
  bars <- reformulas::findbars(formula)
  if (length(bars) != 1L || !is.symbol(bars[[1L]][[3L]]) ||
      as.character(bars[[1L]][[3L]]) != id)
    stop("Use exactly one random-effect term grouped by id.")
  if (grepl("||", paste(deparse(formula), collapse = ""), fixed = TRUE))
    stop("Use a single correlated random-effect term with |.")
  fixed <- reformulas::nobars(formula)
  random <- stats::as.formula(call("~", bars[[1L]][[2L]]), env = environment(formula))
  if (id %in% all.vars(fixed)[-1L] || id %in% all.vars(random))
    stop("Subject identifiers cannot also be predictors.")
  # Refuse omitted rows: subject weights refer to the earliest supplied visit.
  # Dropping rows could otherwise alter recruitment weights without notice.
  mf <- stats::model.frame(fixed, data, na.action = stats::na.fail)
  mr <- stats::model.frame(random, data, na.action = stats::na.fail)
  X <- stats::model.matrix(fixed, mf)
  Z <- stats::model.matrix(random, mr)
  y <- stats::model.response(mf)
  if (!is.numeric(y) || any(!is.finite(y))) stop("Response values must be finite numbers.")
  if (any(!is.finite(X)) || any(!is.finite(Z))) stop("Predictors must be finite.")
  if (ncol(X) == 0L || ncol(Z) == 0L) stop("Include fixed and subject coefficients.")
  if (qr(X)$rank != ncol(X)) stop("The fixed-effect design is not of full rank.")
  if (!is.null(stats::model.offset(mf))) stop("Offsets are not yet supported.")
  response_family <- tmb_family(family, y, trials)
  list(X = X, Z = Z, y = as.numeric(y), fixed = fixed, random = random,
       fixed_terms = stats::delete.response(stats::terms(mf)),
       random_terms = stats::terms(mr),
       fixed_levels = stats::.getXlevels(stats::terms(mf), mf),
       random_levels = stats::.getXlevels(stats::terms(mr), mr),
       fixed_contrasts = attr(X, "contrasts"), random_contrasts = attr(Z, "contrasts"),
       family_code = response_family$code, link_code = response_family$link,
       family = response_family$family, trials = trials)
}

#' Prepare TMB data and starting values
#' @param design Design matrices and outcome.
#' @param weights Prepared weights.
#' @return Data and parameter lists for TMB.
#' @keywords internal
tmb_spec <- function(design, weights) {
  q <- ncol(design$Z)
  code <- design$family_code
  # Starting values use the linked response, without subject effects. Lognormal
  # models regress log(y); a small adjustment keeps boundary proportions and
  # zero counts finite. These values start estimation and do not alter y.
  y <- design$y
  initial_response <- if (code %in% c(7L, 15L)) log(pmax(y, .01)) else y
  if (code == 2L) initial_response <- (y + .5) / (design$trials + 1)
  if (code == 6L) initial_response <- pmin(.99, pmax(.01, y))
  if (design$link_code == 1L) initial_response <- pmax(initial_response, .1)
  target <- design$family$linkfun(initial_response)
  beta <- as.vector(qr.solve(design$X, target))
  beta[!is.finite(beta)] <- 0
  residual <- initial_response - as.vector(design$X %*% beta)
  scale <- if (code %in% c(0L, 3L, 7L, 15L)) max(stats::sd(residual), .2) else 1
  # Use the same normalised powers as brms. Although the centred TMB density
  # needs no subject-effect Jacobian adjustment, retaining raw subject powers
  # above one makes the marginal density unbounded as variances approach zero.
  # The C++ calculation still weights the complete covariance determinant.
  list(data = list(y = y, X = unname(design$X), Z = unname(design$Z),
                   subject = weights$subject - 1L,
                   obs_weight = weights$observation,
                   subject_weight = weights$subject_weight, family = code,
                   link = design$link_code, trials = design$trials),
       parameters = list(beta = beta, log_sd = rep(log(scale / 2), q),
                         corr = rep(0, q * (q - 1L) / 2L),
                         log_sigma = log(scale), log_shape = log(2),
                         log_nu = log(4), extra_logit = stats::qlogis(.2),
                         b = matrix(0, q, length(weights$labels))))
}

#' Estimate the TMB marginal weighted likelihood
#' @param specification Prepared TMB data and parameters.
#' @param control Iteration settings for nlminb.
#' @return Estimates, covariance, subject modes and convergence information.
#' @keywords internal
fit_tmb <- function(specification, control = NULL) {
  obj <- make_tmb_object(specification)
  if (is.null(control)) control <- list(iter.max = 1000, eval.max = 1500)
  opt <- stats::nlminb(obj$par, obj$fn, obj$gr, control = control)
  # Evaluate at the final estimate to retain matching conditional subject modes.
  obj$fn(opt$par)
  report <- TMB::sdreport(obj, par.fixed = opt$par)
  if (opt$convergence != 0L || !isTRUE(report$pdHess))
    warning("Check convergence: ", opt$message, "; positive definite Hessian: ", report$pdHess)
  # sdreport includes uncertainty from estimating the model parameters in the
  # standard errors of the subject effects. Its vector follows R's column order:
  # all coefficients for the first subject, then those for the second subject.
  random <- summary(report, "random")
  mode_se <- matrix(random[, "Std. Error"], nrow = nrow(specification$parameters$b))
  # sdreport evaluates small perturbations for derivatives. Restore the exact
  # fitted parameters before reporting modes and outcome-scale dispersions.
  gradient <- max(abs(obj$gr(opt$par)))
  obj$fn(opt$par)
  fitted_report <- obj$report()
  list(opt = opt, coefficients = opt$par, vcov = report$cov.fixed,
       report = summary(report, "report"), modes = fitted_report$b, mode_se = mode_se,
       Sigma = fitted_report$Sigma, sigma = fitted_report$sigma,
       shape = fitted_report$shape, nu = fitted_report$nu, extra = fitted_report$extra,
       pdHess = report$pdHess, gradient = gradient)
}

#' Construct the weighted TMB objective
#' @param specification Prepared TMB data and parameters.
#' @return A TMB objective with subject effects integrated out.
#' @keywords internal
make_tmb_object <- function(specification) {
  # Integrate over b on its original scale. For non-Gaussian responses TMB
  # approximates this integral around the conditional mode (Laplace method).
  # Fix unused auxiliary parameters so they cannot cause a flat Hessian.
  code <- specification$data$family
  map <- list()
  if (!code %in% c(0L, 3L, 7L, 15L)) map$log_sigma <- factor(NA)
  if (!code %in% c(4L, 5L, 6L, 8L, 11L, 13L, 14L)) map$log_shape <- factor(NA)
  if (code != 3L) map$log_nu <- factor(NA)
  if (code < 10L) map$extra_logit <- factor(NA)
  TMB::MakeADFun(specification$data, specification$parameters,
                        random = "b", map = map, DLL = "dipmix", silent = TRUE)
}
