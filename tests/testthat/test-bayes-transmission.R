test_that("the sampler recovers the posterior computed on a grid", {
  a <- lesson_at("metropolis-hastings")
  r <- build_trace(a, list(iters = 400, step = 0.35, n = 400, seed = 17))
  fr <- frame_at(a, r$data, r$input, r$steps, r$n_steps)
  chain <- fr$state$chain
  kept <- chain[-seq_len(round(0.25 * length(chain)))]

  # Tolerances are set by Monte Carlo error, not by hope. Roughly 300 retained
  # draws at an acceptance rate near a third leave an effective sample size of
  # order 50, so the relative error on the mean is a few percent and the
  # relative error on a standard deviation -- which converges at 1/sqrt(2 ESS)
  # -- is around ten. Tightening these would make the test flaky, not stricter.
  expect_equal(mean(kept), r$data$post_mean, tolerance = 0.06)
  expect_equal(stats::sd(kept), r$data$post_sd, tolerance = 0.12)
})

test_that("the chain records a value for every iteration, accepted or not", {
  a <- lesson_at("metropolis-hastings")
  r <- build_trace(a, list(iters = 120, step = 0.25, seed = 2))
  fr <- frame_at(a, r$data, r$input, r$steps, r$n_steps)
  expect_equal(length(fr$state$chain), 121)   # the start plus one per iteration
  expect_equal(r$n_steps, 240)                # propose and decide, each logged
})

test_that("a rejected proposal leaves the chain where it was", {
  a <- lesson_at("metropolis-hastings")
  r <- build_trace(a, list(iters = 150, step = 0.6, seed = 8))
  rejects <- which(vapply(r$steps, function(s) s$type == "reject",
                          logical(1)))
  expect_gt(length(rejects), 0)
  k <- rejects[1]
  before <- frame_at(a, r$data, r$input, r$steps, k - 2)  # previous decision
  after <- frame_at(a, r$data, r$input, r$steps, k)
  expect_equal(before$state$theta, after$state$theta)
  expect_equal(tail(after$state$chain, 1), after$state$theta)
})

test_that("a larger proposal step lowers the acceptance rate", {
  a <- lesson_at("metropolis-hastings")
  rate <- function(s) {
    r <- build_trace(a, list(iters = 300, step = s, seed = 4))
    fr <- frame_at(a, r$data, r$input, r$steps, r$n_steps)
    fr$state$acc_rate
  }
  expect_gt(rate(0.05), rate(1.2))
})

test_that("the log posterior is the binomial likelihood times the prior", {
  y <- 120; n <- 200; th <- 0.3
  expect_equal(
    algoscope:::mh_logpost(th, y, n),
    y * th - n * log1p(exp(th)) + stats::dnorm(th, 0, 2.5, log = TRUE))
})

# ---------------------------------------------------------------- SEIR

test_that("nobody is lost: compartments sum to the population at every step", {
  a <- lesson_at("seir-care-home")
  r <- build_trace(a, list(vax = 0.3, beta = 0.2, days = 20, seed = 5))
  for (i in seq(0, r$n_steps)) {
    fr <- frame_at(a, r$data, r$input, r$steps, i)
    expect_equal(fr$state$n_sus + fr$state$n_exp + fr$state$n_inf +
                   fr$state$n_rec, r$data$N, info = paste("step", i))
    expect_equal(sum(fr$state$status %in% c("S", "E", "I", "R")), r$data$N)
  }
})

test_that("compartment moves only ever go forwards", {
  a <- lesson_at("seir-care-home")
  r <- build_trace(a, list(vax = 0, beta = 0.25, days = 25, seed = 12))
  rank <- c(S = 1L, E = 2L, I = 3L, R = 4L)
  prev <- rank[frame_at(a, r$data, r$input, r$steps, 0)$state$status]
  for (i in seq_len(r$n_steps)) {
    now <- rank[frame_at(a, r$data, r$input, r$steps, i)$state$status]
    expect_true(all(now >= prev), info = paste("step", i))
    prev <- now
  }
})

test_that("the cumulative count is everyone who ever left susceptible", {
  a <- lesson_at("seir-care-home")
  r <- build_trace(a, list(vax = 0.2, beta = 0.3, days = 20, seed = 6))
  fr <- frame_at(a, r$data, r$input, r$steps, r$n_steps)
  expect_equal(fr$state$cum, sum(fr$state$status != "S"))
  expect_equal(fr$state$attack, 100 * fr$state$cum / r$data$N)
})

test_that("higher vaccination coverage lowers the mean attack rate", {
  # A single run is one draw and proves nothing; the ensemble is what the
  # lesson reports, so the ensemble is what is tested.
  a <- lesson_at("seir-care-home")
  att <- vapply(c(0, 0.4, 0.8), function(v) {
    build_trace(a, list(vax = v, beta = 0.18, days = 25, seed = 3))$data$ensemble$mean
  }, numeric(1))
  expect_true(all(diff(att) < 0),
              info = paste("attack rates:", paste(round(att, 1), collapse = " ")))
})

test_that("the trace and the ensemble run the same simulation", {
  a <- lesson_at("seir-care-home")
  r <- build_trace(a, list(vax = 0.5, beta = 0.2, days = 18, seed = 7))
  d <- r$data
  direct <- algoscope:::seir_simulate(
    d, beta = 0.2, ve = r$input$ve, days = 18, seed = 7, vax = d$vax,
    index_case = d$index_case, record = FALSE)
  fr <- frame_at(a, d, r$input, r$steps, r$n_steps)
  expect_equal(direct$cum, fr$state$cum)
  expect_equal(direct$attack, fr$state$attack)
})
