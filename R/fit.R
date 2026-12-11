#' Fit a double inverse probability weighted mixed model
#'
#' Fits a model for repeated measurements with separate weights for visits and
#' subjects. Use `backend = "TMB"` for likelihood estimation with RTMB, or
#' `backend = "brms"` for Bayesian estimation with Stan. See the theory
#' vignette for the weighting assumptions.
#'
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
#' @param trials Non-negative integer binomial trial counts: a data column name or numeric vector in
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
dipme <- function(
  formula,
  data,
  id,
  time,
  weights = NULL,
  subject_weights = NULL,
  probability = NULL,
  numerator = NULL,
  backend = c("brms", "TMB"),
  family = stats::gaussian(),
  prior = NULL,
  prepare = FALSE,
  trials = NULL,
  stan_backend = c("cmdstanr", "rstan"),
  draw_hessian = FALSE,
  nsim = 4000,
  simulation_seed = NULL,
  include_ranef = FALSE,
  ...
) {
  backend <- match.arg(backend)
  stan_backend <- match.arg(stan_backend)
  if (
    !is.logical(draw_hessian) ||
      length(draw_hessian) != 1L ||
      is.na(draw_hessian)
  ) {
    dipmix_abort("draw_hessian must be TRUE or FALSE.")
  }
  if (draw_hessian && (backend != "TMB" || prepare)) {
    dipmix_abort(
      "draw_hessian = TRUE requires a fitted TMB model, with prepare = FALSE."
    )
  }
  # Empty data save the statistical model for later fitting. There are no
  # observations from which to calculate weights or build a design matrix.
  # Retaining the formula itself also retains its environment and functions
  # used in transformations, rather than trying to reconstruct them later.
  if (is.data.frame(data) && nrow(data) == 0L) {
    if (
      !(inherits(formula, "formula") && length(formula) == 3L) &&
        !inherits(formula, "brmsformula")
    ) {
      dipmix_abort("formula must be a two-sided formula or brms formula.")
    }
    for (column in list(id, time)) {
      if (
        !is.character(column) ||
          length(column) != 1L ||
          is.na(column) ||
          !nzchar(column)
      ) {
        dipmix_abort("id and time must be single column names.")
      }
    }
    for (name in c(
      "weights",
      "subject_weights",
      "probability",
      "numerator",
      "trials"
    )) {
      bootstrap_column(get(name), name)
    }
    if (!is.null(weights) && !is.null(probability)) {
      dipmix_abort("Supply weights or probability, not both.")
    }
    if (!is.null(numerator) && is.null(probability)) {
      dipmix_abort("numerator requires probability.")
    }
    dots <- list(...)
    if (backend == "TMB" && !is.null(prior)) {
      dipmix_abort("TMB estimates likelihoods and does not use prior.")
    }
    if (backend == "TMB" && length(setdiff(names(dots), "control"))) {
      dipmix_abort("For TMB, only control may be supplied through ... .")
    }
    trial_source <- if (is.null(trials)) {
      formula_trial_column(formula)
    } else {
      trials
    }
    if (!is.null(trials) && !is.null(formula_trial_column(formula))) {
      dipmix_abort("Supply trials in the formula or the argument, not both.")
    }
    # Settings for normal draws are deferred with the model. Each fitted
    # repeat can then use the same draw count and subject-effect choice.
    arguments <- c(
      dots,
      list(
        draw_hessian = draw_hessian,
        nsim = nsim,
        simulation_seed = simulation_seed,
        include_ranef = include_ranef
      )
    )
    return(structure(
      list(
        fit = NULL,
        formula = formula,
        data = data,
        id = id,
        time = time,
        backend = backend,
        family = family,
        weights = NULL,
        design = NULL,
        specification = NULL,
        priors = prior,
        trial_source = trial_source,
        trial_values = NULL,
        trial_argument = !is.null(trials),
        setup = list(
          weights = weights,
          subject_weights = subject_weights,
          probability = probability,
          numerator = numerator,
          prior = prior,
          stan_backend = stan_backend,
          arguments = arguments
        ),
        call = match.call()
      ),
      class = c("dipmix_template", "dipmix")
    ))
  }
  w <- dipmix_weights(
    data,
    id,
    time,
    weights,
    subject_weights,
    probability,
    numerator,
    normalise = TRUE
  )
  # Trial counts refer to the original row order, just like observation weights.
  if (is.null(trials)) {
    trial_values <- rep(1, nrow(data))
  } else {
    trial_values <- trial_vector(trials, data)
  }
  if (any(trial_values != floor(trial_values))) {
    dipmix_abort("trials must be non-negative integers.")
  }
  trial_source <- if (is.character(trials)) trials else NULL
  if (backend == "brms" && is.null(trials)) {
    trial_source <- formula_trial_column(formula)
    if (!is.null(trial_source)) {
      trial_values <- trial_vector(trial_source, data)
      if (any(trial_values != floor(trial_values))) {
        dipmix_abort("trials must be non-negative integers.")
      }
    }
  }
  # TMB also accepts the familiar y | trials(n) response notation.
  tmb_formula <- formula
  if (
    backend == "TMB" &&
      inherits(formula, "formula") &&
      is.call(formula[[2L]]) &&
      identical(formula[[2L]][[1L]], as.name("|"))
  ) {
    term <- formula[[2L]][[3L]]
    if (
      !is.call(term) ||
        !identical(term[[1L]], as.name("trials")) ||
        !is.symbol(term[[2L]])
    ) {
      dipmix_abort(
        "TMB response additions currently support trials(column) only."
      )
    }
    if (!is.null(trials)) {
      dipmix_abort("Supply trials in the formula or the argument, not both.")
    }
    trial_source <- as.character(term[[2L]])
    trial_values <- trial_vector(trial_source, data)
    if (any(trial_values != floor(trial_values))) {
      dipmix_abort("trials must be non-negative integers.")
    }
    tmb_formula[[2L]] <- formula[[2L]][[2L]]
  }
  dots <- list(...)
  if (backend == "TMB" && !is.null(prior)) {
    dipmix_abort("TMB estimates likelihoods and does not use prior.")
  }
  if (backend == "TMB" && length(setdiff(names(dots), "control"))) {
    dipmix_abort("For TMB, only control may be supplied through ... .")
  }
  if (backend == "brms") {
    if (!requireNamespace("brms", quietly = TRUE)) {
      dipmix_abort("Install brms for Bayesian fitting.")
    }
    # brms, rather than the TMB response checks, validates its response families,
    # auxiliary predictors and additions such as trials, censoring and truncation.
    if (inherits(family, "family_spec")) {
      if (
        identical(family$family, "skew_normal") &&
          !identical(family$parameterisation, "mean_sd")
      ) {
        dipmix_abort(
          "dipmix uses the response mean and SD for the skew-normal family. Declare it with dipmix_family()."
        )
      }
      if (!is.null(family$categories)) {
        dipmix_abort(
          "Declare the response categories in the observed outcome for dipmix."
        )
      }
      family <- brms::brmsfamily(
        canonical_family(family$family),
        link = spec_named_link(family)
      )
    } else if (is.character(family)) {
      family <- brms::brmsfamily(family)
    }
    spec <- brms_spec(
      formula,
      w,
      id,
      family,
      prior,
      stan_backend,
      dots,
      if (is.null(trials)) NULL else trial_values[w$order]
    )
    design <- NULL
    family <- spec$brms$family
    fitted <- if (prepare) NULL else do.call(brms::brm, spec$arguments)
  } else {
    if (inherits(formula, "brmsformula")) {
      dipmix_abort(
        "TMB uses an ordinary formula; supply trials through the trials argument."
      )
    }
    design <- dipmix_design(
      tmb_formula,
      w$data,
      id,
      family,
      trial_values[w$order]
    )
    family <- design$family
    spec <- tmb_spec(design, w)
    fitted <- if (prepare) NULL else fit_tmb(spec, dots$control)
  }
  result <- structure(
    list(
      fit = fitted,
      backend = backend,
      formula = formula,
      family = family,
      data = w$data,
      id = id,
      time = time,
      priors = if (backend == "brms") {
        (if (prepare) spec$brms else fitted)$prior
      } else {
        NULL
      },
      weights = w,
      design = design,
      specification = spec,
      trial_source = trial_source,
      trial_values = trial_values[w$order],
      trial_argument = !is.null(trials),
      setup = list(
        weights = weights,
        subject_weights = subject_weights,
        probability = probability,
        numerator = numerator,
        prior = prior,
        stan_backend = stan_backend,
        arguments = dots
      ),
      call = match.call()
    ),
    class = if (prepare) "dipmix_spec" else "dipmix"
  )
  # An environment retains draws when draw_hessian(fit) is called later, without
  # replacing the fitted estimates. Each newly fitted model has its own store.
  if (backend == "TMB" && !prepare) {
    result$samples <- new.env(parent = emptyenv())
  }
  if (draw_hessian) {
    result <- add_tmb_draws(result, nsim, simulation_seed, include_ranef)
  }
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
  cat(
    "Supply bootstrap data to mix(); point estimates will use the bootstrap mean.\n"
  )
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
dipmix_design <- function(
  formula,
  data,
  id,
  family,
  trials = rep(1, nrow(data))
) {
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    dipmix_abort("formula must be a two-sided formula.")
  }
  if (!is.symbol(formula[[2L]])) {
    dipmix_abort("The response must be a single data column.")
  }
  bars <- reformulas::findbars(formula)
  if (
    length(bars) != 1L ||
      !is.symbol(bars[[1L]][[3L]]) ||
      as.character(bars[[1L]][[3L]]) != id
  ) {
    dipmix_abort("Use exactly one random-effect term grouped by id.")
  }
  if (grepl("||", collapse_text(deparse(formula), ""), fixed = TRUE)) {
    dipmix_abort("Use a single correlated random-effect term with |.")
  }
  fixed <- reformulas::nobars(formula)
  random <- stats::as.formula(
    call("~", bars[[1L]][[2L]]),
    env = environment(formula)
  )
  if (id %in% all.vars(fixed)[-1L] || id %in% all.vars(random)) {
    dipmix_abort("Subject identifiers cannot also be predictors.")
  }
  # Refuse omitted rows: subject weights refer to the earliest supplied visit.
  # Dropping rows could otherwise alter recruitment weights without notice.
  mf <- stats::model.frame(fixed, data, na.action = stats::na.fail)
  mr <- stats::model.frame(random, data, na.action = stats::na.fail)
  X <- stats::model.matrix(fixed, mf)
  Z <- stats::model.matrix(random, mr)
  y <- stats::model.response(mf)
  response_family <- .tmb_family(family, y, trials)
  y <- response_family$y
  if (any(!is.finite(X)) || any(!is.finite(Z))) {
    dipmix_abort("Predictors must be finite.")
  }
  if (ncol(Z) == 0L) {
    dipmix_abort("Include subject coefficients.")
  }
  if (qr(X)$rank != ncol(X)) {
    dipmix_abort("The fixed-effect design is not of full rank.")
  }
  if (!is.null(stats::model.offset(mf))) {
    dipmix_abort("Offsets are not yet supported.")
  }
  # Ordinal thresholds absorb the fixed intercept. Retain the original terms
  # for prediction, removing the same column whenever a design is rebuilt.
  if (response_family$code %in% 20:23) {
    X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  }
  category <- NULL
  if (response_family$code == 24L) {
    levels <- response_family$category_levels
    reference <- if (is.null(response_family$family$refcat)) {
      levels[1L]
    } else {
      as.character(response_family$family$refcat)
    }
    nonreference <- levels[levels != reference]
    category <- list(
      levels = levels,
      reference = reference,
      nonreference = nonreference,
      p = ncol(X),
      q = ncol(Z),
      X_names = colnames(X),
      Z_names = colnames(Z)
    )
    # Each non-reference log odds has its own regression and subject vector.
    # Independent covariance blocks match an ordinary brms categorical formula.
    X <- .category_design(X, nonreference)
    Z <- .category_design(Z, nonreference)
  }
  list(
    X = X,
    Z = Z,
    y = as.numeric(y),
    fixed = fixed,
    random = random,
    fixed_terms = stats::delete.response(stats::terms(mf)),
    random_terms = stats::terms(mr),
    fixed_levels = stats::.getXlevels(stats::terms(mf), mf),
    random_levels = stats::.getXlevels(stats::terms(mr), mr),
    fixed_contrasts = attr(X, "contrasts"),
    random_contrasts = attr(Z, "contrasts"),
    family_code = response_family$code,
    link_code = response_family$link,
    family = response_family$family,
    trials = trials,
    category_levels = response_family$category_levels,
    category = category
  )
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
  if (code %in% c(2L, 17:19)) {
    initial_response <- (y + .5) / (design$trials + 1)
  }
  if (code == 6L) {
    initial_response <- pmin(.99, pmax(.01, y))
  }
  if (design$link_code == 1L) {
    initial_response <- pmax(initial_response, .1)
  }
  if (design$link_code %in% c(9L, 10L)) {
    initial_response <- pmax(initial_response, .1)
  }
  if (
    code %in% c(0L, 3L, 16L) && design$link_code %in% c(2L, 3L, 4L, 7L, 8L, 11L)
  ) {
    initial_response <- pmin(.99, pmax(.01, initial_response))
  }
  target <- if (code %in% 20:24) {
    rep(0, length(y))
  } else {
    design$family$linkfun(initial_response)
  }
  beta <- if (code == 24L) {
    rep(0, ncol(design$X))
  } else if (ncol(design$X)) {
    as.vector(qr.solve(design$X, target))
  } else {
    numeric()
  }
  beta[!is.finite(beta)] <- 0
  residual <- initial_response - as.vector(design$X %*% beta)
  scale <- if (code %in% c(0L, 3L, 7L, 15L, 16L)) {
    max(stats::sd(residual), .2)
  } else {
    1
  }
  # Use the same normalised powers as brms. Although the centred TMB density
  # needs no subject-effect Jacobian adjustment, retaining raw subject powers
  # above one makes the marginal density unbounded as variances approach zero.
  # The R likelihood still weights the complete covariance determinant.
  result <- list(
    data = list(
      y = y,
      X = unname(design$X),
      Z = unname(design$Z),
      subject = weights$subject - 1L,
      obs_weight = weights$observation,
      subject_weight = weights$subject_weight,
      family = code,
      link = design$link_code,
      trials = design$trials
    ),
    parameters = list(
      beta = beta,
      log_sd = rep(log(scale / 2), q),
      corr = rep(0, q * (q - 1L) / 2L),
      log_sigma = log(scale),
      log_shape = log(2),
      log_nu = log(4),
      extra_logit = stats::qlogis(.2),
      b = matrix(0, q, length(weights$labels))
    )
  )
  if (code == 16L) {
    result$parameters$alpha <- 1
  }
  if (code %in% 20:23) {
    # Cumulative thresholds are increasing through positive gaps. Other
    # ordinal families have unrestricted category intercepts, as in brms.
    proportions <- cumsum(tabulate(y, length(design$category_levels))) /
      length(y)
    thresholds <- design$family$linkfun(proportions[-length(proportions)])
    result$parameters$threshold <- if (code == 20L) {
      c(thresholds[1L], log(diff(thresholds)))
    } else {
      thresholds
    }
    result$data$ncat <- length(design$category_levels)
  }
  if (code == 24L) {
    result$data$ncat <- length(design$category$levels)
    result$data$category_p <- design$category$p
    result$data$category_q <- design$category$q
    result$data$category_index <- match(
      design$category$nonreference,
      design$category$levels
    )
    result$data$reference_index <- match(
      design$category$reference,
      design$category$levels
    )
  }
  result
}

#' Estimate the TMB marginal weighted likelihood
#' @param specification Prepared TMB data and parameters.
#' @param control Iteration settings for nlminb.
#' @return Estimates, covariance, subject modes and convergence information.
#' @keywords internal
fit_tmb <- function(specification, control = NULL) {
  obj <- make_tmb_object(specification)
  if (is.null(control)) {
    control <- list(iter.max = 1000, eval.max = 1500)
  }
  opt <- stats::nlminb(obj$par, obj$fn, obj$gr, control = control)
  # Evaluate at the final estimate to retain matching conditional subject modes.
  obj$fn(opt$par)
  report <- RTMB::sdreport(obj, par.fixed = opt$par)
  if (opt$convergence != 0L || !isTRUE(report$pdHess)) {
    dipmix_warn(
      "Check convergence: ",
      opt$message,
      "; positive definite Hessian: ",
      report$pdHess
    )
  }
  # sdreport includes uncertainty from estimating the model parameters in the
  # standard errors of the subject effects. Its vector follows R's column order:
  # all coefficients for the first subject, then those for the second subject.
  random <- summary(report, "random")
  mode_se <- matrix(
    random[, "Std. Error"],
    nrow = nrow(specification$parameters$b)
  )
  # sdreport evaluates small perturbations for derivatives. Restore the exact
  # fitted parameters before reporting modes and outcome-scale dispersions.
  gradient <- max(abs(obj$gr(opt$par)))
  obj$fn(opt$par)
  fitted_report <- obj$report()
  list(
    engine = "RTMB",
    opt = opt,
    coefficients = opt$par,
    vcov = report$cov.fixed,
    report = summary(report, "report"),
    modes = fitted_report$b,
    mode_se = mode_se,
    Sigma = fitted_report$Sigma,
    sigma = fitted_report$sigma,
    shape = fitted_report$shape,
    nu = fitted_report$nu,
    extra = fitted_report$extra,
    alpha = fitted_report$alpha,
    thresholds = fitted_report$thresholds,
    pdHess = report$pdHess,
    gradient = gradient
  )
}

#' Construct the weighted TMB objective
#' @param specification Prepared model data and parameters.
#' @param random Parameters to integrate out; NULL retains the joint density.
#' @param map Optional parameter map. NULL fixes unused family parameters.
#' @return An RTMB objective with subject effects integrated out by default.
#' @keywords internal
make_tmb_object <- function(specification, random = "b", map = NULL) {
  # Integrate over b on its original scale. For non-Gaussian responses TMB
  # approximates this integral around the conditional mode (Laplace method).
  # Fix unused auxiliary parameters so they cannot cause a flat Hessian.
  code <- specification$data$family
  if (is.null(map)) {
    map <- list()
    if (!code %in% c(0L, 3L, 7L, 15L, 16L)) {
      map$log_sigma <- factor(NA)
    }
    if (!code %in% c(4L, 5L, 6L, 8L, 11L, 13L, 14L, 17L, 19L)) {
      map$log_shape <- factor(NA)
    }
    if (code != 3L) {
      map$log_nu <- factor(NA)
    }
    if (!code %in% c(10:15, 18L, 19L)) {
      map$extra_logit <- factor(NA)
    }
    if (code == 24L) {
      # Fix cross-category Cholesky entries to zero. Within-category subject
      # intercepts and slopes retain an unstructured covariance of their own.
      q <- nrow(specification$parameters$b)
      positions <- which(lower.tri(diag(q)), arr.ind = TRUE)
      positions <- positions[
        order(positions[, 1L], positions[, 2L]),
        ,
        drop = FALSE
      ]
      block <- (seq_len(q) - 1L) %/% specification$data$category_q
      free <- block[positions[, 1L]] == block[positions[, 2L]]
      indices <- rep(NA_integer_, length(free))
      indices[free] <- seq_len(sum(free))
      map$corr <- factor(indices)
    }
  }
  RTMB::MakeADFun(
    .make_rtmb_likelihood(specification$data),
    specification$parameters,
    random = random,
    map = map,
    silent = TRUE
  )
}
