test_that("k-means matches stats::kmeans from the same starting centres", {
  a <- lesson_at("kmeans-profiles")
  for (k in 2:4) {
    r <- build_trace(a, list(k = k, n = 300, seed = 6))
    fr <- frame_at(a, r$data, r$input, r$steps, r$n_steps)
    ref <- stats::kmeans(r$data$X, centers = r$data$start,
                         algorithm = "Lloyd", iter.max = 60)
    expect_equal(fr$state$assign, ref$cluster, info = paste("k =", k))
    expect_equal(fr$state$wcss, ref$tot.withinss, tolerance = 1e-10,
                 info = paste("k =", k))
  }
})

test_that("the within-cluster sum of squares never rises", {
  a <- lesson_at("kmeans-profiles")
  r <- build_trace(a, list(k = 4, n = 400, seed = 15))
  w <- vapply(Filter(function(s) s$type == "assign", r$steps),
              function(s) s$patch$wcss, numeric(1))
  expect_gt(length(w), 1)
  expect_true(all(diff(w) <= 1e-9))
})

test_that("k-means stops only when no participant changes cluster", {
  a <- lesson_at("kmeans-profiles")
  r <- build_trace(a, list(k = 3, n = 250, seed = 21))
  last <- r$steps[[r$n_steps]]
  expect_equal(last$type, "converged")
  assigns <- Filter(function(s) s$type == "assign", r$steps)
  expect_equal(assigns[[length(assigns)]]$patch$moved, 0)
})

test_that("Kaplan-Meier matches survfit(), estimate and band", {
  a <- lesson_at("kaplan-meier")
  r <- build_trace(a, list(n = 300, seed = 5, strata = "none", min_age = 65))
  fr <- frame_at(a, r$data, r$input, r$steps, r$n_steps)

  ref <- survival::survfit(survival::Surv(time, event) ~ 1, data = r$data$d,
                           conf.type = "log")
  keep <- ref$n.event > 0
  ours <- fr$state$curve[fr$state$curve$time > 0, ]
  ours <- ours[order(ours$time), ]

  expect_equal(nrow(ours), sum(keep))
  expect_equal(ours$surv, ref$surv[keep], tolerance = 1e-12)
  expect_equal(ours$lower, ref$lower[keep], tolerance = 1e-10)
  expect_equal(ours$upper, ref$upper[keep], tolerance = 1e-10)
})

test_that("Kaplan-Meier matches survfit() within each stratum", {
  a <- lesson_at("kaplan-meier")
  r <- build_trace(a, list(n = 400, seed = 9, strata = "sex", min_age = 65))
  fr <- frame_at(a, r$data, r$input, r$steps, r$n_steps)
  ref <- survival::survfit(survival::Surv(time, event) ~ strata,
                           data = r$data$d, conf.type = "log")
  ref_df <- data.frame(time = ref$time, surv = ref$surv, n.event = ref$n.event,
                       stratum = rep(sub(".*=", "", names(ref$strata)),
                                     ref$strata))
  ref_df <- ref_df[ref_df$n.event > 0, ]

  for (s in r$data$levels) {
    ours <- fr$state$curve[fr$state$curve$stratum == s &
                             fr$state$curve$time > 0, ]
    ours <- ours[order(ours$time), ]
    theirs <- ref_df[ref_df$stratum == s, ]
    expect_equal(nrow(ours), nrow(theirs), info = s)
    expect_equal(ours$surv, theirs$surv, tolerance = 1e-12, info = s)
  }
})

test_that("the sweep accounts for every death and every censoring", {
  a <- lesson_at("kaplan-meier")
  r <- build_trace(a, list(n = 250, seed = 31, strata = "none"))
  fr <- frame_at(a, r$data, r$input, r$steps, r$n_steps)
  expect_equal(fr$stats$events, sum(r$data$d$event))
  expect_equal(fr$stats$censored, sum(r$data$d$event == 0))
})

test_that("survival is non-increasing and starts at one", {
  a <- lesson_at("kaplan-meier")
  r <- build_trace(a, list(n = 200, seed = 44, strata = "none"))
  f0 <- frame_at(a, r$data, r$input, r$steps, 0)
  expect_equal(f0$state$curve$surv, 1)
  fr <- frame_at(a, r$data, r$input, r$steps, r$n_steps)
  s <- fr$state$curve$surv[order(fr$state$curve$time)]
  expect_true(all(diff(s) <= 1e-12))
  expect_true(all(s >= 0 & s <= 1))
})
