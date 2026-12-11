#' Explain how to address a statistical or argument problem
#' @param message Text describing the problem.
#' @return A short instruction shown beneath an error or warning.
#' @keywords internal
.dipmix_condition_hint <- function(message) {
  # Keep the first line specific to the failed calculation. The information
  # line gives a practical next step, shared by checks of the same quantity.
  rules <- c(
    "bootstrap|repeat" = "Inspect the named bootstrap data and fitting settings; supply at least two successful fits for variance estimation.",
    "Hessian|covariance|convergence|optimisation|finite estimates|positive definite" = "Inspect summary(fit), rescale predictors if needed, and simplify poorly identified subject effects before fitting again.",
    "Install|installed" = "Install the named package, restart R if necessary, and run the calculation again.",
    "trial|Binomial|Bernoulli" = "Supply a trials column of non-negative integers and counts between zero and the number of trials.",
    "probability|probabilities|weight|numerator" = "Check the weighting columns: weights must be finite and positive, selection probabilities at most one, and subject weights constant within subject.",
    "draw|sample|posterior|Sampling" = "For a TMB fit, call draw_H(fit, nsim = 4000) after checking its Hessian; include_ranef = TRUE is needed for fitted subject effects.",
    "category|categories|threshold|Ordinal|ordinal|refcat" = "Check response levels and their order in every dataset; use ordered factors for ordinal outcomes and retain the same observed levels across repeats.",
    "subject.*time|observation.*identif|measurement.*identif|same measurements" = "Retain the same measurement identifiers across repeats; use observation columns to distinguish processing methods at a shared visit.",
    "brms.*code|brms.*unsupported|unsupported.*brms|prior contribution|subject ordering|subject-effect representation" = "Check the generated specification with dipme(..., prepare = TRUE) and use a supported univariate formula grouped by id.",
    "family|link|outcome|response|Count" = "Choose a supported family and link with dipmix_family(); check that the observed responses lie in that family's range.",
    "re_formula|known subjects|subject identifiers|group" = "Use re_formula = NA for zero subject effects, or re_formula = NULL with identifiers observed in the fitted data.",
    "formula|predictor|coefficient|rank|offset" = "Check the model formula and predictor columns; remove redundant terms and retain the fitted factor levels for prediction.",
    "column|data frame|data must|missing|observed|data differ" = "Check the named columns and missing values in the supplied data; provide common newdata when combining predictions.",
    "seed|nsim|integer|n and visits" = "Supply finite whole numbers in the stated range; use a fixed seed to repeat the same calculation.",
    "TRUE or FALSE|NULL or NA|arguments|Supply|must|requires|require|supported" = "Use the argument values stated above; see the help page for the function being called."
  )
  for (pattern in names(rules))
    if (grepl(pattern,message,ignore.case=TRUE)) return(unname(rules[[pattern]]))
  "Inspect the supplied model and arguments; see the help page for the function being called."
}

#' Signal an informative package error using cli
#' @param ... Message fragments, joined without a separator.
#' @param hint Optional instruction explaining how to address the problem.
#' @param call. Whether to display the calling function.
#' @param class Error classes, including dipmix_error.
#' @return Does not return; signals an error of class dipmix_error.
#' @keywords internal
dipmix_abort <- function(..., hint=NULL, call.=TRUE, class="dipmix_error") {
  message <- collapse_text(sprintf_text(NULL, ...))
  if (is.null(hint)) hint <- .dipmix_condition_hint(message)
  # Interpolate the complete text as a value, so braces in a formula or a
  # subject label are printed literally rather than evaluated as R code.
  cli::cli_abort(c("x"="{message}","i"="{hint}"),class=class,
                 call=if(isTRUE(call.)) rlang::caller_env() else NULL)
}

#' Signal an informative package warning using cli
#' @param ... Message fragments, joined without a separator.
#' @param hint Optional instruction explaining how to address the problem.
#' @param call. Whether to display the calling function.
#' @return Invisibly NULL; signals a warning of class dipmix_warning.
#' @keywords internal
dipmix_warn <- function(..., hint=NULL, call.=TRUE) {
  message <- collapse_text(sprintf_text(NULL, ...))
  if (is.null(hint)) hint <- .dipmix_condition_hint(message)
  cli::cli_warn(c("x"="{message}","i"="{hint}"),class="dipmix_warning",
                call=if(isTRUE(call.)) rlang::caller_env() else NULL)
  invisible(NULL)
}

# Format labels while retaining the length rules used by existing model names.
# A fixed prefix or suffix contributes one row even if all values are empty.
# Recycle each non-empty vector to the longest length, including partial cycles.
sprintf_text <- function(format = NULL, ..., .minimum = 0L) {
  values <- lapply(list(...), as.character)
  if (!length(values)) return(character())
  size <- max(.minimum, lengths(values))
  values <- lapply(values, function(value) {
    if (!length(value)) value <- ""
    rep_len(value, size)
  })
  if (is.null(format)) {
    return(Reduce(function(left, right) sprintf("%s%s", left, right),
                  values, init = rep.int("", size)))
  }
  do.call(sprintf, c(list(format), unname(values)))
}

# Print missing labels as "NA" and return an ordinary character vector.
collapse_text <- function(values, separator = "") {
  text <- sprintf("%s", as.character(values))
  if (is.null(separator)) return(text)
  as.character(glue::glue_collapse(text, sep = separator))
}

# A fixed part of a label remains even when its fitted index is absent.
label_text <- function(value) {
  text <- as.character(value)
  if (length(text)) text else ""
}
