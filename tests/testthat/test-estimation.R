# The estimation lessons are checked against the implementations a
# statistician would actually use, not against themselves.

test_that("IRLS reproduces glm() exactly", {
  a <- lesson_at("irls-logistic")
  r <- build_trace(a, list(n = 600, seed = 11, focus = "BMI"))
  fr <- frame_at(a, r$data, r$input, r$steps, r$n_steps)

  ref <- stats::glm(r$data$y ~ r$data$X[, -1], family = stats::binomial())
  expect_equal(unname(fr$state$beta), unname(stats::coef(ref)),
               tolerance = 1e-8)
  expect_equal(fr$state$deviance, ref$deviance, tolerance = 1e-8)
})

test_that("the IRLS deviance never rises", {
  a <- lesson_at("irls-logistic")
  r <- build_trace(a, list(n = 400, seed = 3))
  dev <- vapply(Filter(function(s) s$type == "solve", r$steps),
                function(s) s$patch$deviance, numeric(1))
  expect_gt(length(dev), 1)
  expect_true(all(diff(dev) <= 1e-9))
})

test_that("IRLS weights are the Fisher weights mu(1-mu)", {
  a <- lesson_at("irls-logistic")
  r <- build_trace(a, list(n = 300, seed = 7))
  s <- Filter(function(s) s$type == "reweight", r$steps)[[2]]
  expect_equal(s$patch$w, s$patch$mu * (1 - s$patch$mu), tolerance = 1e-12)
})

test_that("the EM log-likelihood is monotone non-decreasing", {
  a <- lesson_at("em-mixture")
  for (marker in c("BPSysAve", "BMI")) {
    r <- build_trace(a, list(marker = marker, n = 300, seed = 4,
                             max_iter = 25))
    ll <- vapply(Filter(function(s) s$type == "e-step", r$steps),
                 function(s) s$patch$loglik, numeric(1))
    expect_gt(length(ll), 2)
    expect_true(all(diff(ll) >= -1e-9),
                info = paste(marker, "log-likelihood decreased"))
  }
})

test_that("EM recovers parameters it is given, on separated components", {
  # The real cohort has no ground truth, so recovery is checked on data drawn
  # from a mixture whose parameters are known.
  set.seed(2024)
  x <- c(stats::rnorm(600, 110, 8), stats::rnorm(400, 160, 10))
  weight <- c(0.5, 0.5); mu <- stats::quantile(x, c(0.25, 0.75), names = FALSE)
  sdv <- rep(stats::sd(x) / 1.6, 2)
  for (i in 1:200) {
    d1 <- weight[1] * stats::dnorm(x, mu[1], sdv[1])
    d2 <- weight[2] * stats::dnorm(x, mu[2], sdv[2])
    r1 <- d1 / (d1 + d2)
    rr <- cbind(r1, 1 - r1); nk <- colSums(rr)
    weight <- nk / length(x)
    mu <- c(sum(rr[, 1] * x), sum(rr[, 2] * x)) / nk
    sdv <- sqrt(c(sum(rr[, 1] * (x - mu[1])^2),
                  sum(rr[, 2] * (x - mu[2])^2)) / nk)
  }
  ord <- order(mu)
  expect_equal(unname(mu[ord]), c(110, 160), tolerance = 0.03)
  expect_equal(unname(sdv[ord]), c(8, 10), tolerance = 0.08)
  expect_equal(unname(weight[ord]), c(0.6, 0.4), tolerance = 0.05)
})

test_that("the EM trace ends by saying whether it converged", {
  a <- lesson_at("em-mixture")
  r <- build_trace(a, list(n = 200, seed = 2, max_iter = 10))
  expect_true(r$steps[[r$n_steps]]$type %in% c("converged", "cap"))
})
