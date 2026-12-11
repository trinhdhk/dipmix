# Render the stored summary tables in the current document format.
knit_summary <- function(title, sections, digits) {
  format <- if (knitr::is_latex_output()) "latex" else if (knitr::is_html_output(excludes = c("markdown", "gfm"))) "html" else "pipe"
  lines <- sprintf("### %s", title)
  add_table <- function(table, heading) {
    if (is.array(table) && length(dim(table)) == 3L) {
      labels <- dimnames(table)[[3L]]
      for (i in seq_len(dim(table)[3L])) {
        slice <- matrix(table[, , i, drop = FALSE], nrow = dim(table)[1L],
          ncol = dim(table)[2L], dimnames = dimnames(table)[1:2])
        label <- if (is.null(labels)) as.character(i) else labels[i]
        add_table(slice, sprintf("%s (%s)", heading, label))
      }
      return(invisible(NULL))
    }
    if (is.atomic(table) && is.null(dim(table)) && length(table)) {
      labels <- names(table)
      table <- if (is.null(labels)) data.frame(Value = unname(table)) else
        data.frame(Term = labels, Value = unname(table))
    }
    if (is.data.frame(table) || is.matrix(table)) {
      if (!nrow(table) || !ncol(table)) return(invisible(NULL))
      labels <- rownames(table)
      show_labels <- if (is.data.frame(table)) .row_names_info(table, 1L) > 0L else !is.null(labels)
      # Explicit labels such as subject IDs 1, 2, ... are still data, and
      # may appear more than once in a matrix. Do not use them as row names.
      if (show_labels) {
        table <- data.frame(Label = labels, as.data.frame(table, optional = TRUE),
          row.names = NULL, check.names = FALSE)
      }
      # Pipe tables are Markdown, so escape embedded markup in text cells.
      # HTML and LaTeX table cells are escaped directly by kable().
      if (format == "pipe") {
        escape <- function(text) {
          for (symbol in c("&", "<", ">", "[", "]", "`", "*", "_", "~", "$", "\\")) {
            entity <- sprintf("&#%d;", utf8ToInt(symbol))
            text <- gsub(symbol, entity, text, fixed = TRUE)
          }
          gsub("[\r\n]+", " ", text)
        }
        table <- as.data.frame(table, stringsAsFactors = FALSE, optional = TRUE)
        for (i in seq_along(table)) {
          if (is.character(table[[i]]) || is.factor(table[[i]])) {
            table[[i]] <- escape(as.character(table[[i]]))
          }
        }
        names(table) <- escape(names(table))
      }
      # Escape punctuation in headings derived from marker and group labels.
      heading <- gsub("[[:space:]]+", " ", heading)
      letters <- strsplit(heading, "", fixed = TRUE)[[1L]]
      punctuation <- letters %in% c("\\", "`", "*", "_", "[", "]", "<", ">", "&", "$", "~", "!")
      letters[punctuation] <- sprintf("\\%s", letters[punctuation])
      lines <<- c(lines, "", sprintf("**%s**", paste(letters, collapse = "")), "",
        knitr::kable(table, format = format, digits = digits, row.names = FALSE, escape = TRUE))
    } else if (is.list(table)) {
      for (i in seq_along(table)) {
        label <- names(table)[i]
        if (!length(label) || is.na(label) || !nzchar(label)) label <- as.character(i)
        add_table(table[[i]], sprintf("%s (%s)", heading, label))
      }
    }
    invisible(NULL)
  }
  for (i in seq_along(sections)) add_table(sections[[i]], names(sections)[i])
  knitr::asis_output(paste(c("", "", lines, "", ""), collapse = "\n"))
}

# Give saved table names readable headings and omit separately stored priors.
.summary_knit_sections <- function(tables, titles = character()) {
  keys <- setdiff(names(tables), "priors")
  sections <- tables[keys]
  headings <- unname(titles[keys])
  missing <- is.na(headings)
  headings[missing] <- tools::toTitleCase(gsub("_", " ", keys[missing], fixed = TRUE))
  names(sections) <- headings
  sections
}

# Scalar model and diagnostic entries are displayed in a two-column table.
summary_knit_fields <- function(values) {
  scalar <- vapply(values, function(value) is.atomic(value) && length(value) == 1L, logical(1))
  values <- values[scalar]
  data.frame(Measure = gsub("_", " ", names(values), fixed = TRUE),
    Value = vapply(values, as.character, character(1)), row.names = NULL)
}

# Select the regression and family tables from the fitted backend's summary.
dipmix_knit_parameters <- function(model) {
  list("Regression coefficients" = model$fixed,
    "Group-level standard deviations and correlations" = model$random,
    "Family-specific parameters" = if (is.null(model$dispersion)) model$spec_pars else model$dispersion,
    "Residual correlations" = model$rescor_pars,
    "Autocorrelation parameters" = model$cor_pars,
    "Spline standard deviations" = model$splines,
    "Monotonic effects" = model$mo,
    "Gaussian process parameters" = model$gp)
}

#' @exportS3Method knitr::knit_print
knit_print.summary.dipmix <- function(x, ..., digits = 3L) {
  model <- x$model
  diagnostics <- if (identical(x$backend, "TMB")) summary_knit_fields(list(
    convergence_code = model$convergence, positive_definite_Hessian = model$positive_definite,
    largest_absolute_gradient = model$gradient)) else summary_knit_fields(list(
      sampler = model$sampler, chains = model$chains, retained_draws = model$total_ndraws))
  knit_summary("Double inverse probability weighted mixed model", c(list(
    "Estimation diagnostics" = diagnostics, "Model information" = summary_knit_fields(list(
      backend = x$backend, formula = paste(deparse(x$formula), collapse = " "),
      subjects = x$subjects, measurements = x$observations, family = model$family,
      link = model$link, mean_subject_weight = x$mean_subject_weight)),
    "Effective sample sizes" = summary_knit_fields(as.list(x$ess))),
    dipmix_knit_parameters(model)), digits)
}

#' @exportS3Method knitr::knit_print
knit_print.summary.dipmix_combined <- function(x, ..., digits = 3L) {
  variance <- x$variance
  if (is.null(variance)) variance <- rubin_variance_table(list(within = x$within,
    between = x$between, total = x$total, m = x$m,
    estimate = stats::setNames(x$coefficients[, "Estimate"], rownames(x$coefficients))))
  parameters <- if (is.null(x$model)) list("Pooled coefficients" = x$coefficients) else
    dipmix_knit_parameters(x$model)
  knit_summary("Combined bootstrap model summary", c(list(
    "Bootstrap diagnostics" = summary_knit_fields(list(successful_fits = x$m,
      failed_fits = if (!is.null(x$bootstrap$failed)) nrow(x$bootstrap$failed),
      centring = x$centring))), parameters,
    list("Variance components on fitted parameter scales" = variance)), digits)
}

#' Show coefficient and covariance tables in knitted reports
#'
#' Wrap an extracted object, such as `fixef(fit)`, `ranef(fit)` or
#' `vcov(fit)`, in the last expression of a Quarto or R Markdown chunk.
#' The result renders as tables with ordinary chunk options. Named lists
#' form separate tables, and three-dimensional summary arrays are split
#' along the third dimension. Pass summary estimates for a compact report.
#'
#' Summaries and coefficient estimates calculated directly in a chunk already
#' render as tables. Use this wrapper for values prepared before knitting.
#'
#' @param x A coefficient vector, table, summary array or named list of these.
#' @param digits Number of decimal places in the report.
#' @return An object containing the supplied values and display precision.
#' @examples
#' knit_table(c(intercept = 1.23, time = 0.45))
#' @export
knit_table <- function(x, digits = 3L) {
  structure(list(values = x, digits = digits), class = "dipmix_knit_table")
}

#' @export
print.dipmix_knit_table <- function(x, ...) {
  print(x$values, ...)
  invisible(x)
}

#' @exportS3Method knitr::knit_print
knit_print.dipmix_knit_table <- function(x, ...) {
  knit_summary("Statistical estimates", list(Estimates = x$values,
    Uncertainty = attr(x$values, "uncertainty", exact = TRUE)), x$digits)
}

# Give numerical summaries a print method only while knitting. Ordinary R
# calls and unsummarised draws retain their original classes.
knit_extraction <- function(x, title, enabled = TRUE) {
  if (!isTRUE(enabled) || !isTRUE(getOption("knitr.in.progress")) || is.null(x)) return(x)
  structure(x, class = unique(c("dipmix_knit_extraction", class(x))), knit_title = title)
}

#' @export
print.dipmix_knit_extraction <- function(x, ...) {
  display <- x
  class(display) <- class(display)[-1L]
  attr(display, "knit_title") <- NULL
  print(display, ...)
  invisible(x)
}

#' @exportS3Method knitr::knit_print
knit_print.dipmix_knit_extraction <- function(x, ..., inline = FALSE, digits = 3L) {
  if (isTRUE(inline)) return(NextMethod())
  knit_summary(attr(x, "knit_title", exact = TRUE), list(
    Estimates = x, Uncertainty = attr(x, "uncertainty", exact = TRUE)), digits)
}
