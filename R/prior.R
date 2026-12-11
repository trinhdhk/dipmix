#' Declare a portable coefficient prior
#' @param family Normal, Student-t or Laplace family name.
#' @param mu Location or one value per coefficient.
#' @param scale Positive scale or one value per coefficient.
#' @param df Positive degrees of freedom for Student-t.
#' @return A coefficient declaration usable in compatible model components.
#' @export
dipmix_prior <- function(family = c("normal", "student_t", "laplace"),
                         mu = 0, scale = 1, df = NULL) {
  family <- match.arg(family)
  if (family == "student_t") {
    if (is.null(df)) df <- 6
    if (length(df) != 1L) dipmix_abort("Student-t df must be one positive finite number.")
    df <- prior_numbers(df, "df", positive = TRUE)
  } else {
    if (!is.null(df)) dipmix_abort("Supply df only for a Student-t prior.")
    df <- NA_real_
  }
  structure(list(family = family, mu = prior_numbers(mu, "mu"),
                 scale = prior_numbers(scale, "scale", positive = TRUE),
                 df = df, global_df = NA_real_, global_scale = NA_real_,
                 slab_df = NA_real_, slab_scale = NA_real_),
            class = c("prior_spec", "coefficient_prior_spec", "list"))
}

prior_numbers <- function(x, field, positive = FALSE) {
  if (is.list(x)) x <- vapply(x, function(value) {
    if (!is.numeric(value) || length(value) != 1L)
      dipmix_abort(field, " lists must contain single numbers.")
    prior_numbers(value, field, positive)
  }, numeric(1))
  if (!is.numeric(x) || is.complex(x) || inherits(x, "integer64") ||
      !length(x) || any(!is.finite(x)) || (positive && any(x <= 0)))
    dipmix_abort(field, " must contain finite numbers in the prior's support.")
  as.numeric(x)
}

#' Assign a portable prior to a brms parameter in dipmix
#' @param prior A coefficient declaration from dipmix, joinme, joinmeTMB or mlcm.
#' @param class Explicit brms parameter class, for example `"b"`.
#' @param ... Further brms prior selectors such as `coef` or `dpar`.
#' @return A brms prior declaration for the Bayesian dipmix backend.
#' @details One call uses scalar hyperparameters. To assign different priors to
#' different coefficients, use separate calls with explicit selectors.
#' dipmix applies its usual subject-weight normalisation to the log prior.
#' @examples
#' if (requireNamespace("brms", quietly = TRUE)) {
#'   law <- dipmix_prior("normal", mu = 0.2, scale = 0.5)
#'   as_dipmix_prior(law, class = "b", coef = "time")
#' }
#' @export
as_dipmix_prior <- function(prior, class, ...) {
  if (!inherits(prior, c("coefficient_prior_spec", "joinme_prior_spec"))) dipmix_abort("Supply a portable coefficient prior.")
  if (!is.character(class) || length(class) != 1L || is.na(class) || !nzchar(class))
    dipmix_abort("Supply one explicit brms parameter class.")
  family <- prior[["family", exact = TRUE]]
  if (!is.character(family) || length(family) != 1L ||
      !family %in% c("normal", "student_t", "laplace"))
    dipmix_abort("Portable dipmix priors support Normal, Student-t and Laplace laws.")
  fields <- c("family", "mu", "scale", if (family == "student_t") "df")
  unused <- intersect(names(prior), setdiff(
    c("df", "global_df", "global_scale", "slab_df", "slab_scale"), fields))
  if (anyDuplicated(names(prior)) || !all(fields %in% names(prior)) ||
      length(setdiff(names(prior), c(fields, unused))) ||
      !all(vapply(prior[unused], identical, logical(1), NA_real_)))
    dipmix_abort("Prior fields are missing, duplicated or unused.")
  checked <- do.call(dipmix_prior, unclass(prior[fields]))
  parameters <- c(if (family == "student_t") checked$df, checked$mu, checked$scale)
  if (length(checked$mu) != 1L || length(checked$scale) != 1L)
    dipmix_abort("Each brms prior assignment requires scalar hyperparameters.")
  density <- if (family == "laplace") "double_exponential" else family
  # Decimal points in Stan must be independent of the user's print options.
  arguments <- formatC(parameters, digits = 17L, format = "g", decimal.mark = ".")
  expression <- sprintf("%s(%s)", density, collapse_text(trimws(arguments), ", "))
  brms::set_prior(expression, class = class, ...)
}

# Display the active parameters of the portable coefficient laws in order.

