#' Represent fitted draws using posterior formats
#'
#' Bayesian fits use their MCMC samples. TMB fits require stored normal draws,
#' obtained with `dipme(..., draw_hessian = TRUE)` or [draw_hessian()]. These draws
#' approximate the weighted likelihood; they are not MCMC samples. Approximation
#' information is retained as an attribute. Numerical MCMC diagnostics calculated
#' on these draws cannot assess convergence of a fitted TMB model.
#' @param x A dipmix fit with available draws.
#' @param ... Arguments to [posterior_draws()], including `variables`.
#' @return Draws in the requested posterior format.
#' @name dipmix_draw_formats
NULL

#' @rdname dipmix_draw_formats
#' @exportS3Method posterior::as_draws_matrix
as_draws_matrix.dipmix <- function(x, ...) posterior_draws(x, ...)

#' @rdname dipmix_draw_formats
#' @exportS3Method posterior::as_draws_df
as_draws_df.dipmix <- function(x, ...) {
  d <- posterior_draws(x, ...)
  result <- posterior::as_draws_df(d)
  attr(result, "dipmix_approximation") <- attr(d, "dipmix_approximation")
  attr(result, "rubin") <- attr(d, "rubin")
  result
}

#' @rdname dipmix_draw_formats
#' @exportS3Method posterior::as_draws_array
as_draws_array.dipmix <- function(x, ...) {
  d <- posterior_draws(x, ...)
  result <- posterior::as_draws_array(d)
  attr(result, "dipmix_approximation") <- attr(d, "dipmix_approximation")
  attr(result, "rubin") <- attr(d, "rubin")
  result
}

#' @rdname dipmix_draw_formats
#' @exportS3Method posterior::as_draws_list
as_draws_list.dipmix <- function(x, ...) {
  d <- posterior_draws(x, ...)
  result <- posterior::as_draws_list(d)
  attr(result, "dipmix_approximation") <- attr(d, "dipmix_approximation")
  attr(result, "rubin") <- attr(d, "rubin")
  result
}

#' @rdname dipmix_draw_formats
#' @exportS3Method posterior::as_draws_rvars
as_draws_rvars.dipmix <- function(x, ...) {
  d <- posterior_draws(x, ...)
  result <- posterior::as_draws_rvars(d)
  attr(result, "dipmix_approximation") <- attr(d, "dipmix_approximation")
  attr(result, "rubin") <- attr(d, "rubin")
  result
}
