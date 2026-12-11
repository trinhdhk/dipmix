#' Prepare a brms formula with double weights
#' @param formula Ordinary or univariate brms formula.
#' @param weights Prepared double weights.
#' @param id Subject column name.
#' @param family Response family.
#' @param prior Parameter priors.
#' @param stan_backend Stan interface.
#' @param dots Further fitting arguments.
#' @param trials Optional binomial trial counts in analysis row order.
#' @return brms arguments, generated Stan code, Stan data and an unfitted brms model.
#' @keywords internal
brms_spec <- function(formula, weights, id, family, prior, stan_backend, dots, trials) {
  if (inherits(prior, c("coefficient_prior_spec", "joinme_prior_spec")))
    dipmix_abort("Assign a portable prior with as_dipmix_prior() and an explicit parameter class.")
  f <- brms::bf(formula)
  if (!inherits(f, "brmsformula") || isTRUE(attr(f$formula, "nl")))
    dipmix_abort("Use a univariate, linear brms formula.")
  main <- f$formula
  components <- c(list(main), Filter(function(x) inherits(x, "formula"), f$pforms))
  bars <- unlist(lapply(components, function(x)
    reformulas::findbars(stats::as.formula(call("~", x[[length(x)]]), env = environment(x)))), recursive = FALSE)
  if (!length(bars) || any(!vapply(bars, function(x)
      is.symbol(x[[3L]]) && as.character(x[[3L]]) == id, logical(1))))
    dipmix_abort("All brms subject terms must be grouped by id, with at least one subject term.")
  # Preserve response additions; only the measurement weights are added here.
  lhs <- main[[2L]]
  additions <- if (is.call(lhs) && identical(lhs[[1L]], as.name("|"))) lhs[[3L]] else NULL
  response <- if (is.null(additions)) lhs else lhs[[2L]]
  if ("weights" %in% all.names(additions)) dipmix_abort("Supply observation weights through dipmix, not the formula.")
  if (!is.null(trials)) {
    if ("trials" %in% all.names(additions)) dipmix_abort("Supply trials in the formula or the argument, not both.")
    term <- call("trials", as.name(".dipmix_trials"))
    additions <- if (is.null(additions)) term else call("+", additions, term)
  }
  term <- call("weights", as.name(".dipmix_weight"))
  additions <- if (is.null(additions)) term else call("+", additions, term)
  f$formula[[2L]] <- call("|", response, additions)
  reserved <- c("formula", "data", "family", "prior", "empty", "backend", "threads",
                "normalize", "sample_prior", "data2", "fit", "file", "knots", "autocor")
  if (length(intersect(names(dots), reserved)))
    dipmix_abort("Unsupported brms arguments: ", collapse_text(intersect(names(dots), reserved), ", "))
  user_stanvars <- dots$stanvars
  dots$stanvars <- NULL
  d <- weights$data
  d[[id]] <- factor(as.character(d[[id]]), levels = weights$labels)
  if (!is.null(trials)) d$.dipmix_trials <- trials
  # Refuse missing values before brms can omit a visit and change recruitment.
  variables <- unique(unlist(lapply(components, all.vars)))
  variables <- intersect(variables, names(d))
  if (anyNA(d[variables])) dipmix_abort("Model variables must be observed; remove missing rows before constructing weights.")
  args <- c(list(formula = f, data = d, family = family, prior = prior,
                 backend = stan_backend, stanvars = user_stanvars), dots)
  base <- do.call(brms::brm, c(args, list(empty = TRUE)))
  sd <- brms::standata(base)
  # Family-specific models may create several Gaussian vectors, for example
  # one per response category. Check and weight every generated vector. Each
  # block has the same subjects, so mean-one weights cancel its determinant.
  lines <- strsplit(base$model, "\n", fixed = TRUE)[[1L]]
  normal <- grep("target += std_normal_lpdf(", lines, fixed = TRUE, value = TRUE)
  if (!length(normal)) dipmix_abort("The brms Gaussian subject-effect code is unsupported.")
  correction <- character()
  groups <- character()
  for (line in normal) {
    expression <- sub(".*std_normal_lpdf\\((.*)\\);.*", "\\1", line)
    group <- regmatches(expression, regexpr("z_[0-9]+", expression))
    if (!length(group) || !nzchar(group)) dipmix_abort("Unsupported standard normal contribution in brms code.")
    number <- sub("z_", "", group, fixed = TRUE)
    if (!identical(as.integer(sd[[sprintf("J_%s", label_text(number))]]), as.integer(weights$subject)) ||
        sd[[sprintf("N_%s", label_text(number))]] != length(weights$labels))
      dipmix_abort("The brms subject ordering is unsupported.")
    scalar <- if (identical(expression, sprintf("to_vector(%s)", label_text(group))))
      sprintf("%s[:, i]", label_text(group)) else if (grepl(sprintf(
        "^%s\\[[0-9]+\\]$",
        label_text(group)
      ), expression))
        sprintf("%s[i]", label_text(expression)) else dipmix_abort("Unsupported brms subject-effect representation.")
    correction <- c(correction, sprintf(
      "  target += (dipmix_subject_weight[i] - 1) * std_normal_lpdf(%s);",
      label_text(scalar)
    ))
    groups <- c(groups, number)
  }
  if (sd$N != nrow(d)) dipmix_abort("brms changed the analysis rows; check response and predictor values.")
  addition <- brms::stanvar(x = weights$subject_weight, name = "dipmix_subject_weight") +
    brms::stanvar(x = weights$normalisation, name = "dipmix_mean_subject_weight") +
    brms::stanvar(scode = .stan_prior_scaling(base$model),
                  block = "tparameters", position = "end") +
    brms::stanvar(scode = collapse_text(
      c("// Add the difference from unit Gaussian subject weights.",
                                  "// Each shared covariance determinant cancels under mean-one weights.",
                                  sprintf("for (i in 1:%s) {", length(weights$labels)),
                                  correction, "}"),
      "\n"
    ), block = "model", position = "end")
  args$stanvars <- if (is.null(user_stanvars)) addition else user_stanvars + addition
  empty <- do.call(brms::brm, c(args, list(empty = TRUE)))
  list(code = empty$model, stan_data = brms::standata(empty), brms = empty,
       arguments = args, subject_blocks = unique(groups))
}

#' Normalise brms parameter priors while retaining the LKJ density
#' @param code Generated brms Stan code, including parameter priors.
#' @return Stan statements for the end of the transformed parameters block.
#' @details The non-LKJ log prior is divided by the mean subject weight.
#'   The Cholesky LKJ density and Stan's automatic parameter Jacobians retain
#'   their original coefficients. Custom model-block additions are not scaled.
#' @keywords internal
.stan_prior_scaling <- function(code) {
  if (!grepl("real lprior = 0;", code, fixed = TRUE) ||
      !grepl("target += lprior;", code, fixed = TRUE))
    dipmix_abort("The brms parameter-prior contribution is unsupported.")
  # brms collects fixed-effect, scale and family-parameter priors in lprior.
  # Keep each complete statement, including any truncation normaliser. This
  # avoids changing only the kernel of a prior whose normaliser varies with
  # another parameter.
  statements <- regmatches(code, gregexpr("lprior\\s*\\+=\\s*[^;]*;", code, perl = TRUE))[[1L]]
  lkj <- statements[grepl("\\blk[jJ]_corr", statements, perl = TRUE)]
  # Ordinary brms LKJ priors are single density calls. Refuse an unfamiliar
  # expression rather than silently scaling its change-of-variables terms.
  pattern <- "^lprior\\s*\\+=\\s*(lkj_corr(?:_cholesky)?_lpdf\\([^;]*\\))\\s*;$"
  if (length(lkj) && any(!grepl(pattern, lkj, perl = TRUE)))
    dipmix_abort("The brms LKJ prior contribution is unsupported.")
  expressions <- sub(pattern, "\\1", lkj, perl = TRUE)
  # The LKJ Cholesky density includes the change from correlations to their
  # Cholesky factor. Retaining the whole density preserves the stated LKJ
  # prior. With several subject blocks, retain all of their LKJ contributions.
  correlation_prior <- if (length(expressions)) collapse_text(expressions, " + ") else "0"
  # Normalise only explicitly specified probability densities. In particular,
  # never divide target(): it may contain automatic transformation Jacobians.
  # A local variable avoids adding a further saved posterior parameter.
  collapse_text(
    c("// Divide non-LKJ parameter log priors by the mean subject weight.",
          "// Retain the LKJ Cholesky density and automatic parameter Jacobians.",
          "{", sprintf("  real dipmix_lkj_prior = %s;", label_text(correlation_prior)),
          "  lprior = (lprior - dipmix_lkj_prior) / dipmix_mean_subject_weight",
          "           + dipmix_lkj_prior;", "}"),
    "\n"
  )
}

#' Find a simple binomial trial column in a brms response formula
#' @param formula An ordinary or brms formula.
#' @return The column name, or NULL when no simple trials(column) addition exists.
#' @keywords internal
formula_trial_column <- function(formula) {
  if (inherits(formula, "brmsformula")) formula <- formula$formula
  if (!inherits(formula, "formula") || length(formula) != 3L) return(NULL)
  lhs <- formula[[2L]]
  if (!is.call(lhs) || !identical(lhs[[1L]], as.name("|"))) return(NULL)
  # Traverse additions such as trials(n) + cens(status), retaining the name
  # only for a simple column. brms evaluates more general trial expressions.
  pending <- list(lhs[[3L]])
  while (length(pending)) {
    term <- pending[[1L]]
    pending <- pending[-1L]
    if (!is.call(term)) next
    if (identical(term[[1L]], as.name("trials")) && is.symbol(term[[2L]]))
      return(as.character(term[[2L]]))
    pending <- c(pending, as.list(term)[-1L])
  }
  NULL
}

# Keep the wrapped brms prior table available on saved and current models.
dipmix_saved_priors <- function(object) {
  if (object$backend != "brms") return(NULL)
  if (!is.null(object$priors)) return(object$priors)
  if (!is.null(object$fit)) return(object$fit$prior)
  object$specification$brms$prior
}

#' Default priors for dipmix models
#' @param object A prepared or fitted dipmix model.
#' @param ... Further arguments to the brms default prior method.
#' @return A brms prior table, a list of tables for combined Bayesian fits,
#'   or NULL for a likelihood model.
#' @details Inspect `object$priors` for the priors saved with the model.
#' @export
default_prior <- function(object, ...) UseMethod("default_prior")

#' @exportS3Method brms::default_prior
#' @export
default_prior.dipmix <- function(object, ...) {
  if (object$backend != "brms") {
    cli::cli_text("The RTMB model is fitted by maximum likelihood and has no priors.")
    return(invisible(NULL))
  }
  if (inherits(object, "dipmix_combined")) {
    return(lapply(object$fits, default_prior, ...))
  }
  model <- if (is.null(object$fit)) object$specification$brms else object$fit
  if (is.null(model)) dipmix_abort("Supply observations and prepare or fit the model before inspecting its default priors.")
  brms::default_prior(model, ...)
}

#' @exportS3Method brms::default_prior
#' @export
default_prior.dipmix_spec <- default_prior.dipmix
