#' Compare two conditional covariate profiles
#'
#' Following the paired comparison in JoiNMe, predicts both profiles in one
#' calculation and subtracts group B from group A within each draw. This retains
#' their covariance. Subtracting separately printed uncertainty limits does not
#' give an interval for the contrast.
#'
#' @param x A fitted dipmix model, including a combined bootstrap fit.
#' @param groupA,groupB Non-empty named lists or named atomic vectors of scalar
#'   predictor values. Lists preserve different value types.
#' @param conditions Optional data frame of common predictor values. Each row
#'   defines one comparison. A `cond__` column supplies display labels. Group
#'   assignments take precedence over conditions. Unspecified numeric predictors
#'   use their observed means; factors use their first fitted level; logical
#'   and character predictors use their first observed value.
#' @param method Either `"posterior_epred"` for expected responses or
#'   `"posterior_linpred"` for linear predictors. No future observation noise
#'   is added. Category probabilities retain a separate contrast per category.
#' @param re_formula Subject effects to include, as in brms; `NA` sets them to
#'   zero. With fitted subject effects, put the common subject in `conditions`.
#'   The subject identifier cannot be assigned through either group.
#' @param prob Probability covered by the equal-tailed uncertainty interval.
#' @param robust Use medians and median absolute deviations instead of means
#'   and standard deviations. Not available for combined Bayesian fits, which
#'   require means and variances for Rubin's correction.
#' @param nsim Number of inverse-Hessian normal draws for TMB (at least two)
#'   when no compatible stored draws are available. Stored draws are reused;
#'   call [draw_hessian()] to replace them.
#' @param draws Optional number of retained draws for each fitted model (at
#'   least two). Bayesian fits otherwise use all draws. TMB uses `nsim` draws.
#' @param seed Optional seed, restoring the previous random-number state.
#' @param trials Optional binomial trial counts, one per condition or a scalar.
#' @param summary Return a summary table if `TRUE`; otherwise return a tidy
#'   table with `.draw` and `.value` columns.
#' @param plot Display the contrast plot when returning a summary table.
#' @param ... Further arguments to the brms prediction method, such as `dpar`.
#'   Do not supply `newdata`, `ndraws`, `draw_ids` or `transform` here.
#' @return A `dipmix_conditional_contrast` data frame. Summary columns are
#'   `estimate__`, `se__`, `lower__` and `upper__`. Paired draws are retained in
#'   the `draws` attribute. Combined Bayesian results also carry a `rubin`
#'   attribute; their summary table reports within- and between-replicate
#'   variances, the finite-repeat contribution, total variance and degrees of
#'   freedom. [base::summary()], [base::print()] and [graphics::plot()] methods are supplied.
#' @details
#' At condition \out{$c$} and draw \out{$s$}, the contrast is
#' \out{$$D_c^{(s)}=\mu_A^{(s)}(c)-\mu_B^{(s)}(c).$$}
#' TMB uses [as_brmsfit()] to evaluate inverse-Hessian normal draws, including
#' the corrected parameter covariance for combined TMB fits. Its intervals are
#' normal-approximation simulation limits, not posterior credible intervals.
#' For combined Bayesian fits, calculate each replicate's contrast mean and
#' variance first, then apply \out{$$T=W+(1+1/B)V,$$} where \out{$V$} is the
#' between-replicate variance. The main fit supplies the contrast centre when
#' present. Intervals use the approximate marginal t degrees of freedom. Raw
#' mixture draws are retained without stretching; their empirical variance
#' differs from the corrected variance reported by summary and plot.
#' @examples
#' \dontrun{
#' contrast <- conditional_contrast(fit,
#'   groupA = list(treatment = "active"),
#'   groupB = list(treatment = "control"),
#'   conditions = data.frame(time = seq(0, 4, length.out = 30)), seed = 12)
#' summary(contrast)
#' plot(contrast, condition_variable = "time")
#' }
#' @seealso [conditional_effects()], [tmb_draws()], [mix()]
#' @export
conditional_contrast <- function(x, ...) UseMethod("conditional_contrast")

#' @rdname conditional_contrast
#' @export
conditional_contrast.dipmix <- function(x, groupA, groupB, conditions = NULL,
    method = c("posterior_epred", "posterior_linpred"), re_formula = NA,
    prob = .95, robust = FALSE, nsim = 4000, draws = NULL, seed = NULL,
    trials = NULL, summary = TRUE, plot = FALSE, ...) {
  method <- match.arg(method)
  check_prediction(NA, prob)
  for (value in list(robust, summary, plot))
    if (!is.logical(value) || length(value) != 1L || is.na(value))
      dipmix_abort("robust, summary and plot must be TRUE or FALSE.")
  for (value in list(nsim, if (!is.null(draws)) draws else 2L))
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value < 2 || value > .Machine$integer.max || value != as.integer(value))
      dipmix_abort("nsim and draws must be integers of at least two.")
  dots <- list(...)
  if (any(names(dots) %in% c("newdata", "ndraws", "draw_ids", "transform", "object", "re_formula")))
    dipmix_abort("Use the named contrast arguments to select data, draws and subject effects.")
  if (!requireNamespace("brms", quietly = TRUE)) dipmix_abort("Install brms for conditional contrasts.")
  combined_bayes <- inherits(x, "dipmix_combined") && x$backend == "brms"
  if (combined_bayes && robust) dipmix_abort("Combined Bayesian contrasts require robust = FALSE for Rubin's correction.")
  first <- if (inherits(x, "dipmix_combined")) {
    if (is.null(x$reference)) x$fits[[1L]] else x$reference
  } else x
  a <- contrast_group(groupA, "groupA")
  b <- contrast_group(groupB, "groupB")
  formula <- first$formula
  auxiliary <- if (inherits(formula, "brmsformula")) unique(unlist(lapply(formula$pforms, all.vars))) else character()
  if (inherits(formula, "brmsformula")) formula <- formula$formula
  predictors <- setdiff(unique(c(all.vars(formula), auxiliary, first$trial_source)),
                        all.vars(formula[[2L]])[1L])
  if (any(!union(names(a), names(b)) %in% predictors)) dipmix_abort("Unknown group predictor.")
  if (first$id %in% union(names(a), names(b)))
    dipmix_abort("Supply the common fitted subject in conditions, not groupA or groupB.")
  if (is.null(conditions)) conditions <- data.frame(cond__ = "1")
  if (!is.data.frame(conditions) || !nrow(conditions) || anyDuplicated(names(conditions)) ||
      any(!names(conditions) %in% c(predictors, "cond__")))
    dipmix_abort("conditions must be a non-empty data frame of model predictors, optionally with cond__ labels.")
  include <- !(length(re_formula) == 1L && is.atomic(re_formula) && is.na(re_formula))
  if (include && (!first$id %in% names(conditions) || anyNA(conditions[[first$id]]) ||
      any(!as.character(conditions[[first$id]]) %in% as.character(first$data[[first$id]]))))
    dipmix_abort("conditions must contain fitted subject identifiers when subject effects are included.")
  if (!"cond__" %in% names(conditions)) conditions$cond__ <- rownames(conditions)
  n <- nrow(conditions)
  # Start with the fitted column types and levels. Both groups share the same
  # reference values, conditions, row order and subject before any prediction.
  data_a <- contrast_profile(first$data, conditions, a)
  data_b <- contrast_profile(first$data, conditions, b)
  paired <- rbind(data_a, data_b)
  if (!is.null(trials)) {
    if (!length(trials) %in% c(1L, n)) dipmix_abort("trials must be scalar or have one value per condition.")
    trials <- rep(rep(trials, length.out = n), 2L)
  }
  result <- with_dipmix_seed(seed, {
    if (combined_bayes) {
      # Subtract before pooling. Pooling A and B separately loses their within-
      # fit covariance, which can be the largest contribution to precision.
      values <- lapply(x$fits, contrast_fit_draws, data = paired, n = n,
        method = method, re_formula = re_formula, nsim = nsim, draws = draws,
        trials = trials, dots = dots)
      check_draw_dimensions(values)
      reference <- if (is.null(x$reference)) NULL else colMeans(contrast_fit_draws(
        x$reference, paired, n, method, re_formula, nsim, draws, trials, dots))
      pool <- rubin_pool(lapply(values, colMeans),
        lapply(values, function(d) apply(d, 2L, stats::var)), reference)
      d <- mix_posterior_draws(values)
    } else {
      d <- contrast_fit_draws(x, paired, n, method, re_formula, nsim, draws, trials, dots)
      pool <- NULL
    }
    # Prediction columns are condition-major within each response category.
    # Preserve those labels when ordinal or categorical families return arrays.
    categories <- attr(d, "categories")
    if (combined_bayes) categories <- attr(values[[1L]], "categories")
    descriptors <- conditions[, setdiff(names(conditions), union(names(a), names(b))), drop = FALSE]
    descriptors <- descriptors[rep(seq_len(n), length.out = ncol(d)), , drop = FALSE]
    descriptors$condition_index__ <- rep(seq_len(n), length.out = ncol(d))
    if (!is.null(categories)) descriptors$category__ <- rep(categories, each = n)
    descriptors$groupA__ <- collapse_text(
      sprintf_text("%s=%s", names(a), vapply(a, as.character, character(1))),
      ", "
    )
    descriptors$groupB__ <- collapse_text(
      sprintf_text("%s=%s", names(b), vapply(b, as.character, character(1))),
      ", "
    )
    descriptors$method__ <- method
    descriptors$contrast__ <- "groupA - groupB"
    rownames(descriptors) <- NULL
    structure(descriptors, class = c("dipmix_conditional_contrast", "data.frame"),
      draws = d, rubin = pool, prob = prob, robust = robust, summarised = FALSE,
      time = first$time, backend = x$backend,
      approximation = if (x$backend == "TMB") "normal likelihood approximation" else "posterior")
  })
  if (summary) result <- summary(result, prob = prob, robust = robust) else {
    # Tidy draw output repeats descriptors in draw-major order. Its attributes
    # still retain the original paired matrix for later summary and plotting.
    d <- attr(result, "draws")
    at <- attributes(result)
    result <- result[rep(seq_len(nrow(result)), times = nrow(d)), , drop = FALSE]
    result$.draw <- rep(seq_len(nrow(d)), each = ncol(d))
    result$.value <- as.vector(t(d))
    for (name in setdiff(names(at), c("names", "row.names", "class"))) attr(result, name) <- at[[name]]
    class(result) <- c("dipmix_conditional_contrast", "data.frame")
  }
  if (plot && summary) print(plot(result))
  result
}

#' Validate a named conditional profile
#' @param group Named vector or list.
#' @param argument Argument name used in the error message.
#' @return A named list of scalar assignments.
#' @keywords internal
contrast_group <- function(group, argument) {
  if (!(is.atomic(group) || is.list(group)) || is.data.frame(group) || !length(group) ||
      is.null(names(group)) || anyNA(names(group)) || any(!nzchar(names(group))) ||
      anyDuplicated(names(group))) dipmix_abort(argument, " must be a non-empty uniquely named vector or list.")
  group <- as.list(group)
  if (any(vapply(group, function(v) length(v) != 1L || is.list(v) || anyNA(v) ||
      (is.numeric(v) && !is.finite(v)), logical(1))))
    dipmix_abort(argument, " must contain single non-missing finite values.")
  group
}

#' Form a conditional profile using fitted column types
#' @param data Fitting data.
#' @param conditions Common prediction conditions.
#' @param group Checked group assignments.
#' @return Prediction data with the fitted factor levels retained.
#' @keywords internal
contrast_profile <- function(data, conditions, group) {
  result <- data[rep(1L, nrow(conditions)), , drop = FALSE]
  for (name in names(data)) {
    observed <- data[[name]]
    reference <- if (is.factor(observed)) levels(observed)[1L] else if (is.numeric(observed))
      mean(observed, na.rm = TRUE) else observed[which(!is.na(observed))[1L]]
    value <- if (name %in% names(group)) rep(group[[name]], nrow(conditions)) else
      if (name %in% names(conditions)) conditions[[name]] else rep(reference, nrow(conditions))
    value[is.na(value)] <- reference
    if (is.factor(observed)) value <- factor(value, levels = levels(observed), ordered = is.ordered(observed))
    else if (is.logical(observed)) value <- as.logical(value)
    else if (is.numeric(observed)) value <- suppressWarnings(as.numeric(value))
    else value <- as.character(value)
    if (name %in% union(names(group), names(conditions)) && anyNA(value))
      dipmix_abort("specified value is incompatible with fitted levels or type for ", name, ".")
    result[[name]] <- value
  }
  rownames(result) <- NULL
  result
}

#' Predict both profiles and form paired contrast draws
#' @param object Fitted model, or combined TMB model.
#' @param data Combined A then B prediction rows.
#' @param n Number of condition rows per group.
#' @param method Expected-response or linear-predictor method.
#' @param re_formula Subject effects used for both profiles.
#' @param nsim Number of TMB normal draws.
#' @param draws Optional retained draw count.
#' @param trials Paired binomial trial counts.
#' @param dots Further brms prediction arguments.
#' @return Draw matrix of A minus B, with category labels when applicable.
#' @keywords internal
contrast_fit_draws <- function(object, data, n, method, re_formula, nsim, draws, trials, dots) {
  first <- if (inherits(object, "dipmix_combined")) {
    if (is.null(object$reference)) object$fits[[1L]] else object$reference
  } else object
  data <- prediction_data(first, data, trials)
  if (object$backend == "TMB") {
    include <- !(length(re_formula) == 1L && is.atomic(re_formula) && is.na(re_formula))
    model <- if (is.environment(object$samples) && !is.null(object$samples$draws) &&
      (!include || isTRUE(object$samples$include_ranef))) stored_tmb_brmsfit(object, include) else
        as_brmsfit(object, nsim = nsim, include_ranef = include)
    trial_column <- model$dipmix_approximation$trial_source
    if (!is.null(trial_column)) {
      counts <- attr(data, "dipmix_trials")
      if (is.null(counts)) dipmix_abort("Supply trials for binomial conditional contrasts.")
      data[[trial_column]] <- rep(counts, length.out = nrow(data))
    }
  } else model <- object$fit
  fun <- if (method == "posterior_epred") brms::posterior_epred else brms::posterior_linpred
  values <- do.call(fun, c(list(object = model, newdata = data, re_formula = re_formula,
                               ndraws = draws), dots))
  dimensions <- dim(values)
  if (length(dimensions) < 2L || dimensions[2L] != 2L*n || length(dimensions) > 3L)
    dipmix_abort("Predictions must have draw, observation and optional category dimensions.")
  # Flatten categories only after prediction; each block then has exactly n
  # A columns followed by its n paired B columns. This also works for n = 1.
  flat <- matrix(values, nrow = dimensions[1L])
  categories <- if (length(dimensions) == 3L) dimnames(values)[[3L]] else NULL
  k <- if (length(dimensions) == 3L) dimensions[3L] else 1L
  index_a <- unlist(lapply(seq_len(k), function(i) (i-1L)*2L*n + seq_len(n)))
  result <- flat[, index_a, drop = FALSE] - flat[, index_a+n, drop = FALSE]
  if (any(!is.finite(result)) || nrow(result) < 2L) dipmix_abort("Contrasts require at least two finite paired draws.")
  if (k > 1L || length(dimensions) == 3L) {
    if (is.null(categories)) categories <- as.character(seq_len(k))
    attr(result, "categories") <- categories
    colnames(result) <- sprintf_text("%s:%s", rep(categories, each = n), rep(seq_len(n), k))
  }
  result
}

#' Summarise paired conditional contrasts
#' @param object A conditional contrast table, including draw-level output.
#' @param prob Interval probability.
#' @param robust Use medians and median absolute deviations for unpooled draws.
#' @param ... Unused.
#' @return A conditional contrast summary table retaining paired draws.
#' @export
summary.dipmix_conditional_contrast <- function(object, prob = attr(object, "prob"),
    robust = attr(object, "robust"), ...) {
  check_prediction(NA, prob)
  if (!is.logical(robust) || length(robust) != 1L || is.na(robust)) dipmix_abort("robust must be TRUE or FALSE.")
  d <- attr(object, "draws")
  pool <- attr(object, "rubin")
  if (!is.null(pool) && robust) dipmix_abort("Combined Bayesian contrasts require robust = FALSE for Rubin's correction.")
  # The first ncol(d) rows always contain one descriptor per predicted quantity,
  # whether the input is already summarised or expanded into a tidy draw table.
  result <- object[seq_len(ncol(d)), , drop = FALSE]
  remove <- intersect(names(result), c(".draw", ".value", "estimate__", "se__", "lower__", "upper__",
                                     "within__", "between__", "finite_repeat__", "total__", "df__"))
  result[remove] <- NULL
  if (is.null(pool)) {
    result$estimate__ <- if (robust) apply(d, 2L, stats::median) else colMeans(d)
    result$se__ <- if (robust) apply(d, 2L, stats::mad) else apply(d, 2L, stats::sd)
    limits <- vapply(seq_len(ncol(d)), function(j)
      stats::quantile(d[, j], c((1-prob)/2, (1+prob)/2), names = FALSE), numeric(2))
    result$lower__ <- limits[1L, ]; result$upper__ <- limits[2L, ]
  } else {
    tab <- rubin_table(pool, prob)
    result$estimate__ <- tab[, "Estimate"]; result$se__ <- tab[, "Est.Error"]
    result$lower__ <- tab[, "Lower"]; result$upper__ <- tab[, "Upper"]
    result$within__ <- pool$within; result$between__ <- pool$between
    result$finite_repeat__ <- pool$between/pool$m; result$total__ <- pool$total
    result$df__ <- pool$df
  }
  # Data-frame subsetting may discard statistical attributes, so retain them
  # explicitly. In particular, a later plot must use the same corrected pool.
  for (name in c("draws", "rubin", "time", "backend", "approximation")) attr(result, name) <- attr(object, name)
  attr(result, "prob") <- prob; attr(result, "robust") <- robust; attr(result, "summarised") <- TRUE
  rownames(result) <- NULL
  result
}

#' Print a conditional contrast table
#' @param x Conditional contrast table.
#' @param ... Arguments to the data-frame print method.
#' @return Invisibly the input table.
#' @export
print.dipmix_conditional_contrast <- function(x, ...) {
  cat("Conditional contrast: group A minus group B\n")
  cat(if (!is.null(attr(x, "rubin"))) "Rubin-corrected bootstrap uncertainty\n" else
    sprintf("%s uncertainty\n", label_text(attr(x, "approximation"))))
  print.data.frame(x, ...)
  invisible(x)
}

#' Plot conditional contrasts and their uncertainty
#' @param x Conditional contrast summary or draw table.
#' @param condition_variable Horizontal-axis column; defaults to fitted time
#'   when present, then the first varying numeric condition, then `cond__`.
#' @param ... Unused.
#' @return A ggplot object. Categories and other varying conditions form
#'   separate curves; the dashed horizontal line marks a zero contrast.
#' @export
plot.dipmix_conditional_contrast <- function(x, condition_variable = NULL, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) dipmix_abort("Install ggplot2 for contrast plots.")
  if (!isTRUE(attr(x, "summarised"))) x <- summary(x)
  candidates <- names(x)[!grepl("__$", names(x))]
  varying <- candidates[vapply(x[candidates], function(v) length(unique(v)) > 1L, logical(1))]
  if (is.null(condition_variable)) {
    numeric <- varying[vapply(x[varying], is.numeric, logical(1))]
    condition_variable <- if (attr(x, "time") %in% varying) attr(x, "time") else
      if (length(numeric)) numeric[1L] else "cond__"
  }
  if (!is.character(condition_variable) || length(condition_variable) != 1L || !condition_variable %in% names(x))
    dipmix_abort("condition_variable must name a column of the contrast table.")
  profiles <- c(setdiff(varying, condition_variable), if ("category__" %in% names(x)) "category__")
  x$profile__ <- if (length(profiles)) do.call(interaction, c(x[profiles], list(drop = TRUE, sep = ", "))) else "Contrast"
  figure <- ggplot2::ggplot(x, ggplot2::aes(x = .data[[condition_variable]], y = .data$estimate__,
    colour = .data$profile__, fill = .data$profile__, group = .data$profile__)) +
    ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "grey45")
  if (is.numeric(x[[condition_variable]]) && length(unique(x[[condition_variable]])) > 1L) {
    x <- x[order(x[[condition_variable]]), , drop = FALSE]
    figure$data <- x
    figure <- figure + ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower__, ymax = .data$upper__),
      alpha = .18, colour = NA) + ggplot2::geom_line()
  } else figure <- figure + ggplot2::geom_pointrange(ggplot2::aes(ymin = .data$lower__, ymax = .data$upper__))
  figure + ggplot2::labs(x = condition_variable, y = "Group A minus group B", colour = "Condition", fill = "Condition")
}
