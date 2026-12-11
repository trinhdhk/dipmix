test_that("observation weights retain every measurement and selected subjects", {
  d <- simulate_dipmix(35, 4, seed = 31)
  d$w <- 1 / d$probability
  d$subject_w <- 2 + d$id/100
  f <- dipme(y ~ time + (1 | id), d, "id", "time", weights = "w",
           subject_weights = "subject_w", backend = "TMB")
  tab <- weight_data(f)
  expect_equal(nrow(tab), nrow(d))
  expect_equal(tab$.weight, f$weights$observation_raw)
  expect_false(isTRUE(all.equal(tab$.weight, f$data$.dipmix_subject_weight)))
  expect_equal(weight_data(f, scale = "normalised")$.weight,
               f$weights$observation)
  ids <- head(unique(d$id), 3)
  chosen <- weight_data(f, subjects = ids[1:2])
  expect_equal(sort(unique(chosen$id)), sort(ids[1:2]))
  expect_equal(chosen$.weight, tab$.weight[tab$id %in% ids[1:2]])
  expect_error(weight_data(f, subjects = 999), "Unknown subject")
  expect_error(weight_data(f, subjects = NA), "subjects")
  expect_error(weight_data(f, observation = "missing"), "observation columns")
  expect_error(weight_data(f, observation = "id"), "other than")
  expect_error(weight_data(f, observation = c("w", "w")), "distinct")
  expect_error(weight_data(f, level = 1), "between")
  expect_error(weight_data(1), "fitted")
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    p <- plot_weights(f, subjects = ids, facet = TRUE)
    expect_s3_class(p, "ggplot")
    expect_equal(p$data$.weight, tab$.weight[tab$id %in% ids])
    expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
    expect_error(plot_weights(f, facet = NA), "TRUE or FALSE")
  }
})

test_that("combined weight intervals use paired measurement weights and finite-repeat correction", {
  d <- simulate_dipmix(40, 4, seed = 21)
  d$w <- 1 / d$probability
  main <- dipme(y ~ time + (1 | id), d, "id", "time", weights = "w", backend = "TMB")
  a <- b <- d
  a$w <- d$w * (1 + .04*d$time)
  b$w <- d$w * (1 - .03*d$time)
  # Reorder observations in one repeat; identifiers, not row positions, must
  # determine which measurement contributes to each variance estimate.
  b <- b[rev(seq_len(nrow(b))), ]
  boot <- mix(main, list(a, b))
  expect_s3_class(boot, "dipmix_combined")
  expect_s3_class(boot, "dipmix")
  result <- weight_data(boot)
  key <- sprintf("%s %s", as.character(result$id), as.character(result$time))
  a_w <- a$w[match(key, sprintf("%s %s", as.character(a$id), as.character(a$time)))]
  b_w <- b$w[match(key, sprintf("%s %s", as.character(b$id), as.character(b$time)))]
  original <- d$w[match(key, sprintf("%s %s", as.character(d$id), as.character(d$time)))]
  between <- (a_w-original)^2 + (b_w-original)^2
  total <- 1.5*between
  expect_equal(result$.weight, original)
  expect_equal(result$.within, rep(0, nrow(result)))
  expect_equal(result$.between, between)
  expect_equal(result$.finite_repeat, between/2)
  expect_equal(result$.total, total)
  expect_equal(result$.se, sqrt(total))
  expect_equal(result$.df[between > 0], rep(1, sum(between > 0)))
  expect_true(all(is.infinite(result$.df[between == 0])))
  expect_equal(result$.upper, original + qt(.975, result$.df)*sqrt(total))
  sub <- weight_data(boot, subjects = 1:2)
  expect_equal(attr(sub, "rubin")$total, sub$.total)
  expect_equal(sub$.weight, result$.weight[result$id %in% 1:2])
  unanchored <- combine(boot$fits)
  mean_result <- weight_data(unanchored)
  expect_equal(mean_result$.weight, (a_w+b_w)/2)
  expect_equal(mean_result$.between, ((a_w-b_w)^2)/2)
  normal <- weight_data(boot, scale = "normalised")
  expect_equal(normal$.weight, main$weights$observation)
  expect_equal(normal$.between,
    (boot$fits[[1]]$weights$observation-main$weights$observation)^2 +
    (boot$fits[[2]]$weights$observation-main$weights$observation)^2)
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    p <- plot_weights(boot, subjects = 1:2)
    expect_s3_class(p, "ggplot")
    expect_equal(p$data$.lower, sub$.lower)
    expect_true(any(vapply(p$layers, function(layer)
      inherits(layer$geom, "GeomRibbon"), logical(1))))
    expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
  }
  bad <- boot; bad$fits[[2]]$data$id[1] <- 999
  expect_error(weight_data(bad), "same subject")
  bad <- boot; bad$fits[[2]]$data <- bad$fits[[2]]$data[-1,,drop=FALSE]
  expect_error(weight_data(bad), "same measurements")
})

test_that("repeated time points are aligned using their processing method", {
  d <- simulate_dipmix(35, 4, seed = 36)
  d$method <- "A"; d$w <- 1 / d$probability
  duplicate <- d[seq_len(10), ]; duplicate$method <- "B"; duplicate$w <- 1.3*duplicate$w
  d <- rbind(d, duplicate)
  main <- dipme(y ~ time + (1 | id), d, "id", "time", weights = "w", backend = "TMB")
  a <- b <- d
  a$w <- a$w * ifelse(a$method == "A", 1.1, .8)
  b$w <- b$w * ifelse(b$method == "A", .9, 1.2)
  b <- b[rev(seq_len(nrow(b))), ]
  boot <- mix(main, list(a,b))
  expect_equal(nrow(weight_data(main)),nrow(d))
  expect_error(weight_data(boot), "require observation")
  tab <- weight_data(boot, observation = "method")
  key <- sprintf("%s %s %s", as.character(tab$id), as.character(tab$time), as.character(tab$method))
  wa <- a$w[match(key, sprintf("%s %s %s", as.character(a$id), as.character(a$time), as.character(a$method)))]
  wb <- b$w[match(key, sprintf("%s %s %s", as.character(b$id), as.character(b$time), as.character(b$method)))]
  expect_equal(tab$.between,(wa-tab$.weight)^2+(wb-tab$.weight)^2)
  bad <- boot; bad$fits[[1]]$data$method[1] <- NA_character_
  expect_error(weight_data(bad, observation = "method"), "missing")
  if (requireNamespace("ggplot2",quietly=TRUE)) {
    p <- plot_weights(boot, observation = "method", facet = TRUE)
    expect_s3_class(p,"ggplot")
    expect_s3_class(ggplot2::ggplot_build(p),"ggplot_built")
  }
})
