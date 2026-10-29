test_that("earliest visits and subject means are used", {
  d <- data.frame(id = c("b", "a", "a", "b"), time = c(2, 3, 1, 1),
                  w = c(9, 8, 2, 4), s = c(6, 3, 3, 6), p = c(.2, .4, .5, .8))
  w <- dipmix_weights(d, "id", "time", weights = "w")
  expect_equal(w$order, c(3L, 2L, 4L, 1L))
  expect_equal(w$subject_raw, c(2, 4))
  expect_equal(w$normalisation, 3)
  expect_equal(sum(w$subject_weight), 2)
  expect_equal(w$observation, c(2, 8, 4, 9) / 3)
  s <- dipmix_weights(d, "id", "time", "w", "s")
  expect_equal(s$normalisation, 4.5)
  expect_equal(dipmix_weights(d, "id", "time", d$w, d$s)$observation, s$observation)
  p <- dipmix_weights(d, "id", "time", probability = "p", numerator = rep(.8, 4))
  expect_equal(p$observation_raw, .8 / d$p[p$order])
  expect_equal(dipmix_weights(d, "id", "time", weights = 10*d$w)$observation, w$observation)
  expect_equal(dipmix_weights(d, "id", "time", probability = "p")$observation_raw, 1 / d$p[w$order])
  raw <- dipmix_weights(d,"id","time","w",normalise=FALSE)
  expect_equal(raw$normalisation,1)
  expect_equal(raw$mean_subject_weight,3)
  expect_equal(raw$observation,raw$observation_raw)
  expect_equal(raw$subject_weight,raw$subject_raw)
  expect_equal(raw$data$.dipmix_weight,c(2,8,4,9))
  expect_equal(raw$data$.dipmix_subject_weight,c(2,2,4,4))
})

test_that("invalid weights and missing times are refused", {
  d <- data.frame(id = c(1, 1, 2), time = c(0, 1, 0), w = c(1, 2, 3))
  expect_error(dipmix_weights(d, "id", "time"), "Supply")
  expect_error(dipmix_weights(d, "id", "time", "w", probability = "w"), "not both")
  expect_error(dipmix_weights(d, "id", "time", "missing"), "not found")
  expect_error(dipmix_weights(d, "id", "time", 1), "per row")
  expect_error(dipmix_weights(d, "id", "time", c(1, 0, 2)), "positive")
  expect_error(dipmix_weights(d, "id", "time", c(1, NA, 2)), "positive")
  expect_error(dipmix_weights(d, "id", "time", "w", numerator = "w"), "requires")
  expect_error(dipmix_weights(d, "id", "time", probability = "w"), "at most")
  expect_error(dipmix_weights(d, "id", "time", "w", "w"), "constant")
  for (invalid in list(NA,1,c(TRUE,FALSE),NULL))
    expect_error(dipmix_weights(d,"id","time","w",normalise=invalid),"TRUE or FALSE")
  expect_error(dipmix_weights(d[FALSE, ], "id", "time", "w"), "non-empty")
  expect_error(dipmix_weights(d, "unknown", "time", "w"), "columns")
  d$time[2] <- 0
  expect_equal(dipmix_weights(d, "id", "time", "w")$subject_raw, c(1,3))
  d$time[2] <- NA
  expect_error(dipmix_weights(d, "id", "time", "w"), "observed")
  d$time <- c(0, Inf, 0)
  expect_error(dipmix_weights(d, "id", "time", "w"), "finite")
  d$time <- c(0, 1, 0); d$.dipmix_test <- 1
  expect_error(dipmix_weights(d, "id", "time", "w"), "reserved")
})

test_that("the covariance determinant cancels only after normalisation", {
  # Compare densities at the same b = A z. The difference must be precisely
  # sum(1-a_i) log|A|. Correlation is included in A, not just its scales.
  A <- matrix(c(1.7, .4, 0, .8), 2)
  z <- matrix(c(.3, -.2, 1, .4, -.7, .5), 2)
  raw <- c(2, 3, 7)
  a <- raw / mean(raw)
  ld <- as.numeric(determinant(A, logarithm = TRUE)$modulus)
  log_phi <- colSums(matrix(dnorm(z, log = TRUE), 2))
  centred <- sum(a * (log_phi - ld))
  jacobian <- ncol(z) * ld
  expect_equal(centred + jacobian, sum(a * log_phi), tolerance = 1e-12)
  expect_equal(sum(raw * (log_phi - ld)) + jacobian - sum(raw * log_phi),
               sum(1 - raw) * ld)
})


test_that("processing methods can share times and earliest ties follow input order", {
  d <- data.frame(id=c("b","a","a","b","a"),time=c(1,0,0,0,1),
                  method=c("A","B","A","A","A"),w=c(5,3,2,4,6))
  w <- dipmix_weights(d,"id","time","w")
  expect_equal(w$order,c(2L,3L,5L,4L,1L))
  expect_equal(nrow(w$data),nrow(d))
  expect_equal(w$data$method,d$method[w$order])
  expect_equal(w$subject_raw,c(3,4))
  expect_equal(w$normalisation,3.5)
  expect_equal(sum(w$subject_weight),2)
  d$s <- ifelse(d$id=="a",7,8)
  explicit <- dipmix_weights(d,"id","time","w","s")
  shuffled <- dipmix_weights(d[c(3,2,1,4,5),],"id","time","w","s")
  expect_equal(explicit$subject_raw,shuffled$subject_raw)
  expect_equal(explicit$normalisation,7.5)
})
