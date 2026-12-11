# Shared display for statistical declarations. Keep this file identical in the
# four packages so S3 registration and package loading order give the same report.

#' Print portable statistical specifications
#' @param x A prior, prior collection, response family or transformation.
#' @param ... Further arguments, unused.
#' @return The declaration, invisibly.
#' @name print_specifications
NULL

#' @rdname print_specifications
#' @export
print.prior_spec <- function(x, ...) {
  cat(spec_prior_text(x), "\n", sep = "")
  invisible(x)
}

spec_prior_text <- function(x) {
  family <- x[["family", exact = TRUE]]
  if (is.null(family) && inherits(x, "stick_breaking_prior_spec")) family <- "stick_breaking"
  fields <- switch(family,
    normal =, laplace =, logistic = c("mu", "scale"),
    student_t = c("df", "mu", "scale"),
    horseshoe = c("df", "global_df", "global_scale", "slab_df", "slab_scale"),
    lkj = "eta", gamma = c("shape", "rate"), exponential = "rate",
    beta =, stick_breaking = c("alpha", "beta"), empty = character(),
    setdiff(names(x), "family"))
  values <- vapply(fields, function(field) {
    if (field == "df" && isTRUE(x$estimate_df)) return("fitted df")
    sprintf("%s = %s", field, spec_value(x[[field, exact = TRUE]]))
  }, character(1))
  sprintf("prior_%s(%s)", family, paste(values, collapse = ", "))
}

spec_value <- function(value) {
  if (is.null(value)) return("default")
  if (!is.numeric(value) || !is.null(dim(value))) return(deparse1(value))
  printed <- format(as.numeric(value), trim = TRUE, digits = 8)
  if (!is.null(names(value))) printed <- sprintf("%s = %s", names(value), printed)
  if (length(printed) == 1L && is.null(names(value))) return(printed)
  sprintf("c(%s)", paste(printed, collapse = ", "))
}

#' @rdname print_specifications
#' @export
print.priors_spec <- function(x, ...) {
  rows <- list()
  add <- function(component, role, value, condition = "") {
    rows[[length(rows) + 1L]] <<- c(component, role, value, condition)
  }
  describe <- function(value) {
    if (inherits(value, "prior_spec")) sub("^prior_", "", spec_prior_text(value))
    else if (is.character(value) && length(value) == 1L) value
    else spec_value(value)
  }
  walk <- function(value, path) {
    if (is.null(value)) return(invisible(NULL))
    role <- utils::tail(path, 1L)
    component <- paste(utils::head(path, -1L), collapse = ".")
    if (length(path) == 1L) {
      component <- if (role %in% c("intercept", "slope")) "global" else role
    }
    if (identical(path, "vcov_diag_link")) {
      add("vcov", "diagonal link", describe(value))
    } else if (identical(path, c("class", "baseline_prob"))) {
      label <- if (inherits(value, c("beta_prior_spec", "stick_breaking_prior_spec"))) {
        sprintf("Stick-breaking Beta(%s, %s)", spec_value(value$alpha), spec_value(value$beta))
      } else sprintf("Dirichlet(%s)", paste(value, collapse = ", "))
      add(component, role, label)
    } else if (identical(path, "cluster_scale") && !is.null(names(value))) {
      for (key in names(value)) add("cluster_scale", key,
        sprintf("half_normal(scale = %s)", spec_value(value[[key]])))
    } else if (identical(path, "re_family") && is.character(value)) {
      for (i in seq_along(value)) {
        label <- if (is.null(names(value))) sprintf("burden[%d]", i) else names(value)[i]
        add("re_family", label, value[[i]])
      }
    } else if (inherits(value, "prior_spec") || !is.list(value) || is.data.frame(value)) {
      add(component, role, describe(value))
    } else if (is.null(names(value))) {
      for (i in seq_along(value)) add(component, role, describe(value[[i]]), sprintf("class %d", i))
    } else {
      for (key in names(value)) walk(value[[key]], c(path, key))
    }
    invisible(NULL)
  }
  for (component in setdiff(names(x), c("distributional", "imported"))) walk(x[[component]], component)
  distributional <- x[["distributional", exact = TRUE]]
  for (parameter in names(distributional)) {
    specification <- distributional[[parameter]]
    walk(specification[setdiff(names(specification), c("by_family", "by_marker"))], parameter)
    for (scope in c("family", "marker")) {
      choices <- specification[[sprintf("by_%s", scope)]]
      for (label in names(choices)) {
        walk(choices[[label]], sprintf("%s[%s=%s]", parameter, scope, label))
      }
    }
  }
  # A selector describes prospective data. Display its original formula
  # without evaluating its condition or right-hand side.
  for (formula in attr(distributional, "conditional_source", exact = TRUE)) {
    if (!inherits(formula, "formula") || length(formula) != 3L) next
    lhs <- formula[[2L]]
    while (is.call(lhs) && identical(lhs[[1L]], as.name("("))) lhs <- lhs[[2L]]
    condition <- is.call(lhs) && identical(lhs[[1L]], as.name("|")) && length(lhs) == 3L
    add(deparse1(if (condition) lhs[[2L]] else lhs), "", deparse1(formula[[3L]]),
      if (condition) deparse1(lhs[[3L]]) else "")
  }
  table <- if (length(rows)) do.call(rbind, rows) else matrix(character(), ncol = 4L)
  headings <- c("Component", "Parameter", "Prior / setting", "Condition")
  columns <- lapply(seq_along(headings), function(i) format(c(headings[i], table[, i]), justify = "left"))
  cat("Prior declarations\n")
  writeLines(trimws(do.call(sprintf, c(list("%s  %s  %s  %s"), columns)), which = "right"))
  loading <- attr(x, "burden_loadings", exact = TRUE)
  if (!is.null(loading)) {
    cat("\nBurden loading priors and restrictions\n")
    print(loading, row.names = FALSE)
  }
  invisible(x)
}

#' @rdname print_specifications
#' @export
print.family_spec <- function(x, ...) {
  link <- x[["link", exact = TRUE]]
  if (length(link) != 1L || is.na(link)) link <- "custom"
  inverse <- x[["inverse_expression", exact = TRUE]]
  if (is.null(inverse)) {
    inverse <- switch(link, identity = "x", log = "exp(x)", logit = "inv_logit(x)",
      probit = "Phi(x)", cloglog = "1 - exp(-exp(x))", "custom")
  } else inverse <- deparse1(inverse)
  cat("Response family specification\n", "  Family: ", x$family, "\n",
    "  Link: ", link, "\n", "  Inverse link: ", inverse, "\n", sep = "")
  if (length(x$tau) && !is.na(x$tau)) cat("  Quantile: ", x$tau, "\n", sep = "")
  if (!is.null(x$categories)) {
    cat("  Categories: ", paste(if (is.null(x$category_labels)) x$categories else x$category_labels, collapse = ", "), "\n", sep = "")
  }
  invisible(x)
}

#' @rdname print_specifications
#' @export
print.transformations_spec <- function(x, ...) {
  cat(if (identical(attr(x, "transform_scope"), "burden"))
    "Specification of burden transformations\n" else "Transformation specification\n")
  if (!length(x)) cat("  No explicit transforms; identity defaults apply.\n")
  for (label in names(x)) {
    cat("  ", label, ": ", sep = "")
    spec_print_transform(x[[label]])
  }
  invisible(x)
}

#' @rdname print_specifications
#' @export
print.transformation_spec <- function(x, ...) {
  spec_print_transform(x)
  invisible(x)
}

spec_print_transform <- function(x) {
  type <- if (is.null(x$type)) "identity" else x$type
  cat(type)
  expr <- if (is.null(x$declared_expr)) x$expr else x$declared_expr
  if (!is.null(expr)) cat(" (", deparse1(expr), ")", sep = "")
  if (!is.null(x$knots)) cat(", knots=", length(x$knots), sep = "")
  if (!is.null(x$degree)) cat(", degree=", x$degree, sep = "")
  if (!is.null(x$direction)) {
    direction <- x$direction
    if (identical(direction, 1L) || identical(direction, 1)) direction <- "increasing"
    if (identical(direction, -1L) || identical(direction, -1)) direction <- "decreasing"
    cat(", ", direction, sep = "")
  }
  if (!is.null(x$lambda)) cat(", penalty=", x$lambda, sep = "")
  if (isTRUE(x$standardised) || !is.null(x$reference)) {
    if (is.null(x$reference)) cat("; reference learnt from training fit")
    else cat("; reference mean = ", x$reference$mean, ", reference SD = ", x$reference$sd, sep = "")
  }
  cat("\n")
  if (length(x$bytecode)) cat("  bytecode: ", paste(x$bytecode, collapse = " "), "\n", sep = "")
  invisible(NULL)
}

# A receiving fitter may use its own inverse of a named link only after
# checking that the incoming declaration denotes that very function.
spec_named_link <- function(x) {
  link <- x[["link", exact = TRUE]]
  if (!is.character(link) || length(link) != 1L || is.na(link)) {
    cli::cli_abort("This fitter requires a supported named link; custom response links are not supported.")
  }
  inverse <- x[["inv_link", exact = TRUE]]
  if (is.null(inverse)) return(link)
  if (is.function(inverse)) {
    standard <- switch(link, identity = identity, log = exp,
      logit = stats::plogis, probit = stats::pnorm, NULL)
    valid <- identical(inverse, standard)
  } else {
    operations <- switch(link, identity = 0L, log = c(0L, 7L),
      logit = c(0L, 9L), probit = c(0L, 26L), exp = c(0L, 6L), NULL)
    valid <- is.list(inverse) && length(operations) &&
      identical(inverse$bytecode, operations) && !length(inverse$const_data)
  }
  if (!valid) cli::cli_abort("The inverse must be the standard inverse of its named link; custom response links are not supported.")
  link
}
