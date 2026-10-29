test_that("simulation is reproducible and retains selection information", {
  set.seed(71)
  before <- .Random.seed
  d <- simulate_dipmix(seed=3)
  expect_equal(.Random.seed,before)
  expect_equal(d,simulate_dipmix(seed=3))
  expect_true(all(d$time < d$death))
  expect_true(all(d$probability > 0 & d$probability <= 1))
  expect_equal(nrow(attr(d,"population")),400L)
  expect_error(simulate_dipmix(n=1),"at least two")
  expect_error(simulate_dipmix(visits=1.5),"at least two")
  expect_error(simulate_dipmix(entry=-1),"Check")
})
