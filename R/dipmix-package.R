#' Double inverse probability weighted mixed models
#'
#' Separately weights measurements and the distribution of subject effects.
#' See [dipme()] for fitting and the theory and usage vignettes for assumptions.
#' @useDynLib dipmix, .registration = TRUE
#' @importFrom stats coef confint nobs predict vcov
#' @importFrom rlang .data
#' @keywords internal
"_PACKAGE"
