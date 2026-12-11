#' Inspect observation weights over time
#'
#' Returns one row per measurement, including repeated measurements at the same
#' subject and time. These are the observation weights \out{$w_{ij}$}, not
#' the subject weights \out{$w'_i$}. With `scale = "raw"` the values are the
#' supplied weights, or stabilised inverse probabilities before normalisation.
#' With `scale = "normalised"`, each fit's values are divided by its mean
#' subject weight, as in the fitted likelihood.
#'
#' For a combined fit, each bootstrap fit must contain the same measurements.
#' If subject and time alone do not identify a measurement, `observation` must
#' name additional columns that identify it, such as a processing method. The
#' columns must identify every measurement in each fit; their values are used
#' to align rows even when the fitting datasets are in different orders.
#'
#' @param object A fitted dipmix or dipmix_combined object.
#' @param scale `"raw"` for the supplied measurement weights, or `"normalised"`
#'   for the weights used in fitting.
#' @param observation Optional character vector naming columns that distinguish
#'   measurements within a subject and time, such as a processing-method column.
#' @param subjects Optional subject identifiers to display; defaults to all.
#' @param level Probability covered by the combined-fit confidence interval.
#' @return A data frame containing subject, time and any specified observation
#'   columns, `.weight` and `.row`. Combined fits additionally contain `.se`,
#'   `.lower`, `.upper`, `.within`, `.between`, `.finite_repeat`, `.total` and
#'   `.df`. The `rubin` attribute contains the corresponding marginal moments.
#' @details
#' For a combined fit with \out{$m$} repeats, each stored observation weight is
#' treated as fixed within its repeat, so \out{$W=0$}. With a main fit the
#' estimate is its weight \out{$w_0$}, and the between-repeat term is
#' \out{$$B=\frac{1}{m-1}\sum_{k=1}^m(w_k-w_0)^2.$$} Without a main fit,
#' the repeat mean replaces \out{$w_0$}. The reported variance is
#' \out{$$T=(1+1/m)B.$$} Intervals use the package's approximate marginal t
#' degrees of freedom. The intervals reflect variation in the supplied weight
#' sets and the finite-repeat adjustment; no separate within-repeat uncertainty
#' for an individual weight is available from the fitted model. Intervals are
#' calculated on the weight scale and can extend below zero.
#' @seealso [plot_weights()], [mix()], [dipmix_weights()]
#' @examples
#' d <- simulate_dipmix(30, 3, seed = 4)
#' fit <- dipme(y ~ time + (1 | id), d, "id", "time",
#'            probability = "probability", backend = "TMB")
#' head(weight_data(fit))
#' if (requireNamespace("ggplot2", quietly = TRUE)) plot_weights(fit, subjects = head(unique(d$id), 3))
#' @export
weight_data <- function(object, scale = c("raw", "normalised"), observation = NULL,
                        subjects = NULL, level = .95) {
  if (!inherits(object, "dipmix")) dipmix_abort("object must be a fitted dipmix model.")
  if (!inherits(object, "dipmix_combined") && is.null(object$fit))
    dipmix_abort("object must be a fitted dipmix model.")
  scale <- match.arg(scale)
  check_prediction(NA, level)
  if (!is.null(observation) && (!is.character(observation) || !length(observation) ||
      anyNA(observation) || any(!nzchar(observation)) || anyDuplicated(observation)))
    dipmix_abort("observation must name distinct identifying columns.")
  if (any(observation %in% c(object$id, object$time)))
    dipmix_abort("observation must name columns other than the subject and time columns.")
  # The reference defines the displayed measurements and, when supplied, the
  # point estimate. Without it, the first repeat supplies the measurement grid
  # while the repeat mean supplies the point estimate.
  combined <- inherits(object, "dipmix_combined")
  first <- if (!combined) object else if (is.null(object$reference)) object$fits[[1L]] else object$reference
  columns <- c(first$id, first$time, observation)
  keys <- weight_keys(first, columns)
  result <- first$data[, columns, drop = FALSE]
  result$.row <- seq_len(nrow(result))
  values <- function(f) {
    if (scale == "raw") f$weights$observation_raw else f$weights$observation
  }
  if (!combined) {
    result$.weight <- values(first)
  } else {
    if (anyDuplicated(keys))
      dipmix_abort("Repeated subject and time pairs require observation columns that identify each measurement.")
    # Match each repeat against the displayed rows. An explicit key avoids
    # pairing unrelated processing methods when time points are duplicated.
    align <- function(f) {
      other <- weight_keys(f, columns)
      if (anyDuplicated(other)) dipmix_abort("observation columns must uniquely identify measurements in every repeat.")
      if (nrow(other) != nrow(keys)) dipmix_abort("Every repeat must contain the same measurements.")
      joined <- merge(transform(keys, .reference_row = seq_len(nrow(keys))),
                      transform(other, .repeat_row = seq_len(nrow(other))),
                      by = names(keys), all.x = TRUE, sort = FALSE)
      if (nrow(joined) != nrow(keys) || anyNA(joined$.repeat_row))
        dipmix_abort("Every repeat must contain the same subject, time and observation identifiers.")
      values(f)[joined$.repeat_row[order(joined$.reference_row)]]
    }
    estimates <- lapply(object$fits, align)
    reference <- if (is.null(object$reference)) NULL else values(first)
    # No variance for a single estimated weight is stored within each fit.
    # Use zero for W and apply the specified finite-repeat correction to B.
    variances <- lapply(estimates, function(v) rep(0, length(v)))
    pool <- rubin_pool(estimates, variances, reference)
    tab <- rubin_table(pool, level)
    result$.weight <- unname(tab[, "Estimate"])
    result$.se <- unname(tab[, "Est.Error"])
    result$.lower <- unname(tab[, "Lower"])
    result$.upper <- unname(tab[, "Upper"])
    result$.within <- unname(pool$within)
    result$.between <- unname(pool$between)
    result$.finite_repeat <- unname(pool$between / pool$m)
    result$.total <- unname(pool$total)
    result$.df <- unname(pool$df)
    attr(result, "rubin") <- pool
  }
  if (!is.null(subjects)) {
    if (!length(subjects) || anyNA(subjects)) dipmix_abort("subjects must contain observed subject identifiers.")
    unknown <- setdiff(as.character(subjects), as.character(result[[first$id]]))
    if (length(unknown)) dipmix_abort("Unknown subject identifiers: ", collapse_text(unknown, ", "), ".")
    result <- result[as.character(result[[first$id]]) %in% as.character(subjects), , drop = FALSE]
    # Keep the attached variance components in the same order as the subset.
    if (combined) {
      selected <- result$.row
      for (name in c("estimate", "within", "between", "total", "df"))
        pool[[name]] <- pool[[name]][selected]
      attr(result, "rubin") <- pool
    }
  }
  rownames(result) <- NULL
  attr(result, "scale") <- scale
  attr(result, "level") <- level
  result
}

#' Obtain measurement identifiers from a fitted data set
#' @param object A fitted dipmix model.
#' @param columns Subject, time and additional identifying column names.
#' @return A data frame of complete measurement identifiers.
#' @keywords internal
weight_keys <- function(object, columns) {
  if (!all(columns %in% names(object$data)))
    dipmix_abort("Every fit must contain the specified observation columns.")
  keys <- object$data[, columns, drop = FALSE]
  if (anyNA(keys)) dipmix_abort("Measurement identifiers must not be missing.")
  # Character keys make factor labels comparable when their levels or numeric
  # identifier types differ, without changing the displayed fitting data.
  keys[[1L]] <- as.character(keys[[1L]])
  if (length(columns) > 2L) for (j in seq.int(3L, length(columns)))
    keys[[j]] <- as.character(keys[[j]])
  names(keys) <- sprintf(".key%s", label_text(seq_along(keys)))
  keys
}

#' Plot observation weights for each subject over time
#'
#' Displays every subject unless `subjects` is specified. For combined models,
#' bands show the approximate intervals calculated by [weight_data()]. Where
#' measurement methods share a visit, supply `observation` to distinguish the
#' series. The plotted data remain available as the ggplot object's `data`.
#' @param object A fitted dipmix or dipmix_combined object.
#' @param scale,observation,subjects,level See [weight_data()].
#' @param facet Whether to show a separate panel for each subject.
#' @return A ggplot object containing the observation weights and, for combined
#'   fits, their corrected interval limits.
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   d <- simulate_dipmix(30, 3, seed = 4)
#'   fit <- dipme(y ~ time + (1 | id), d, "id", "time",
#'              probability = "probability", backend = "TMB")
#'   plot_weights(fit, subjects = head(unique(d$id), 3), facet = TRUE)
#' }
#' @export
plot_weights <- function(object, scale = c("raw", "normalised"), observation = NULL,
                         subjects = NULL, level = .95, facet = FALSE) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) dipmix_abort("Install ggplot2 to plot weights.")
  if (!is.logical(facet) || length(facet) != 1L || is.na(facet)) dipmix_abort("facet must be TRUE or FALSE.")
  data <- weight_data(object, scale, observation, subjects, level)
  # Keep subject and optional measurement-method series distinct. Points make
  # single measurements visible even when a series has only one time point.
  data$.subject <- factor(as.character(data[[object$id]]))
  data$.series <- if (length(observation)) interaction(data$.subject,
    do.call(interaction, c(data[observation], list(drop = TRUE))), drop = TRUE) else data$.subject
  figure <- ggplot2::ggplot(data, ggplot2::aes(x = .data[[object$time]], y = .data$.weight,
    colour = .data$.subject, group = .data$.series))
  if (inherits(object, "dipmix_combined")) figure <- figure +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$.lower, ymax = .data$.upper,
                                    fill = .data$.subject), alpha = .15, colour = NA)
  figure <- figure + ggplot2::geom_line() + ggplot2::geom_point() +
    ggplot2::labs(x = object$time, y = if (identical(attr(data, "scale"), "raw"))
      "Observation weight" else "Normalised observation weight",
      colour = object$id) + ggplot2::theme_minimal()
  if (inherits(object, "dipmix_combined")) figure <- figure + ggplot2::labs(fill = object$id)
  if (facet) figure <- figure + ggplot2::facet_wrap(ggplot2::vars(.data$.subject))
  figure
}
