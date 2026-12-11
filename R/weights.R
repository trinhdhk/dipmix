#' Prepare double inverse probability weights
#'
#' Orders subjects' measurements by time and uses the earliest measurement to
#' obtain the subject weight unless supplied explicitly. Measurements from
#' different processing methods may share a subject and time. Tied times retain
#' input row order; the first row at the earliest time supplies the subject weight.
#' When `normalise = TRUE`, both sets of weights
#' are divided by the mean across subjects, counting each subject once.
#' With \out{$c = n^{-1}\sum_i w'_i$}, the weights are \out{$a_i=w'_i/c$} and
#' \out{$v_{ij}=w_{ij}/c$}. Hence \out{$\sum_i a_i=n$}.
#' @param data A data frame with no missing values in the variables used.
#' @param id,time Names of the subject and measurement time columns.
#' @param weights Name of a positive weight column, or a numeric vector in row
#'   order. May be omitted when `probability` is supplied.
#' @param subject_weights Name of a column or a numeric vector in row order,
#'   constant within subjects. Defaults to the earliest measurement weight.
#' @param probability Name of a column or vector of probabilities in $(0,1]$.
#' @param numerator Optional stabilising probabilities in $(0,1]$; defaults to 1.
#' @param normalise Whether to divide both weight vectors by the mean subject
#'   weight. [dipme()] uses TRUE for both brms and TMB.
#' @return A list with ordered data, subject labels, raw and fitting weights,
#'   the divisor actually used (`normalisation`), the raw mean subject weight
#'   (`mean_subject_weight`), original row order and effective sample sizes.
#'   With `normalise = FALSE`, the fitting weights equal the raw weights and
#'   `normalisation` is one.
#' @export
#' @examples
#' d <- data.frame(id = c(2, 1, 1), time = c(0, 1, 0), p = c(.8, .5, .9))
#' dipmix_weights(d, "id", "time", probability = "p")
dipmix_weights <- function(data, id, time, weights = NULL,
                           subject_weights = NULL, probability = NULL,
                           numerator = NULL, normalise = TRUE) {
  if (!is.logical(normalise) || length(normalise) != 1L || is.na(normalise))
    stop("normalise must be TRUE or FALSE.")
  if (!is.data.frame(data) || !nrow(data)) stop("data must be a non-empty data frame.")
  if (!all(c(id, time) %in% names(data))) stop("id and time must name data columns.")
  if (anyNA(data[[id]]) || anyNA(data[[time]])) stop("Subject and time values must be observed.")
  if (!is.numeric(data[[time]]) || any(!is.finite(data[[time]])))
    stop("Measurement times must be finite numbers.")
  if (any(grepl("^\\.dipmix_", names(data)))) stop("Column names beginning .dipmix_ are reserved.")
  if (!is.null(weights) && !is.null(probability)) stop("Supply weights or probability, not both.")
  if (!is.null(numerator) && is.null(probability)) stop("numerator requires probability.")
  # Resolve probabilities before sorting, so vectors retain their row meaning.
  if (!is.null(probability)) {
    p <- weight_vector(probability, data, "probability", probability = TRUE)
    r <- if (is.null(numerator)) rep(1, nrow(data)) else
      weight_vector(numerator, data, "numerator", probability = TRUE)
    w <- r / p
  } else {
    if (is.null(weights)) stop("Supply weights or probability.")
    w <- weight_vector(weights, data, "weights")
  }
  s <- if (!is.null(subject_weights)) weight_vector(subject_weights, data, "subject_weights") else NULL
  # Sorting by character label also handles numeric and factor identifiers.
  # Each row is a measurement, including separate processing methods at the
  # same visit. Retain all rows and break time ties by their original position.
  # This also defines the first-measurement convention without guessing which
  # processing method should supply a recruitment weight.
  ord <- order(as.character(data[[id]]), data[[time]], seq_len(nrow(data)))
  data <- data[ord, , drop = FALSE]
  labels <- unique(as.character(data[[id]]))
  index <- match(as.character(data[[id]]), labels)
  first <- match(seq_along(labels), index)
  w <- w[ord]
  if (is.null(s)) {
    s <- w[first]
  } else {
    s <- s[ord]
    if (any(s != s[first][index])) stop("Subject weights must be constant within each subject.")
    s <- s[first]
  }
  # Count subjects, rather than visits, when finding the mean. A subject with
  # more visits must not have more influence on the normalising constant.
  # Both fitting methods use mean-one subject weights. These cancel Stan's
  # non-centred determinant term and avoid the unbounded variance limit of
  # raw subject powers in TMB. FALSE is available for inspecting raw weights.
  mean_subject_weight <- mean(s)
  normalisation <- if (normalise) mean_subject_weight else 1
  data$.dipmix_weight <- w / normalisation
  data$.dipmix_subject_weight <- s[index] / normalisation
  rownames(data) <- NULL
  list(data = data, labels = labels, subject = index, order = ord,
       observation_raw = w, subject_raw = s,
       observation = w / normalisation, subject_weight = s / normalisation,
       normalisation = normalisation, mean_subject_weight = mean_subject_weight,
       ess = c(observation = sum(w)^2 / sum(w^2), subject = sum(s)^2 / sum(s^2)))
}

#' Read and check a weight or probability vector
#' @param x A column name or numeric vector.
#' @param data The original data frame.
#' @param label Name used in error messages.
#' @param probability Whether values must also be at most one.
#' @return A finite positive numeric vector.
#' @keywords internal
weight_vector <- function(x, data, label, probability = FALSE) {
  if (is.character(x) && length(x) == 1L) {
    if (!x %in% names(data)) stop(label, " column was not found.")
    x <- data[[x]]
  }
  if (!is.numeric(x) || length(x) != nrow(data) || anyNA(x) ||
      any(!is.finite(x)) || any(x <= 0))
    stop(label, " must contain one finite positive number per row.")
  if (probability && any(x > 1)) stop(label, " must be at most one.")
  as.numeric(x)
}
