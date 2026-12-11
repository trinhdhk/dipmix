#' Simulate a small longitudinal example with survival selection
#'
#' Gaussian measurements follow a random intercept and slope model. A baseline
#' proxy associated with the subject intercept affects the survival hazard.
#' Sampling starts at `entry`; only measurements before death are retained.
#' Supplied probabilities are the known survival probabilities given that proxy.
#' This illustrates selection and positivity; it is not a calibration study of
#' unbiased estimation or confidence interval coverage.
#' @param n Number of subjects before selection, at least two.
#' @param visits Number of scheduled measurements, at least two.
#' @param entry Time of the first scheduled measurement, non-negative.
#' @param association Effect of the baseline proxy on the log hazard.
#' @param seed Optional random seed; restores the previous random state.
#' @return Observed data with id, time, outcome, proxy, survival probability and
#'   death time. The `population` attribute stores the complete generated data.
#' @export
#' @examples
#' d <- simulate_dipmix(seed = 1)
#' head(d)
simulate_dipmix <- function(n = 100, visits = 4, entry = 1,
                            association = .5, seed = NULL) {
  if (length(n) != 1L || !is.finite(n) || n < 2 || n != floor(n) ||
      length(visits) != 1L || !is.finite(visits) || visits < 2 || visits != floor(visits))
    dipmix_abort("n and visits must be integers of at least two.")
  if (length(entry) != 1L || !is.finite(entry) || entry < 0 ||
      length(association) != 1L || !is.finite(association)) dipmix_abort("Check entry and association.")
  if (!is.null(seed)) {
    # A reproducible example must not change the user's later random draws.
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv) else NULL
    on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv) else
      rm(list = ".Random.seed", envir = .GlobalEnv), add = TRUE)
    set.seed(seed)
  }
  proxy <- stats::rnorm(n)
  intercept <- .7 * proxy + stats::rnorm(n, sd = .7)
  slope <- stats::rnorm(n, sd = .2)
  rate <- .08 * exp(association * proxy)
  death <- stats::rexp(n, rate)
  id <- rep(seq_len(n), each = visits)
  time <- rep(entry + seq_len(visits) - 1, times = n)
  d <- data.frame(id = id, time = time,
                  y = 2 - .3 * time + intercept[id] + slope[id] * time +
                    stats::rnorm(n * visits, sd = .5),
                  proxy = proxy[id], probability = exp(-rate[id] * time),
                  death = death[id])
  observed <- d[d$time < d$death, , drop = FALSE]
  rownames(observed) <- NULL
  attr(observed, "population") <- d
  observed
}
