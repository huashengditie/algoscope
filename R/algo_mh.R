# ---------------------------------------------------------------------------
# Lesson 5 -- random-walk Metropolis-Hastings.
#
# Public-health reading: the quantity here is the prevalence of hypertension
# among older adults, on the log-odds scale. With a single parameter the
# posterior could be integrated on a grid -- which is exactly why it makes a
# good instrument: the sampler's answer can be checked against the truth drawn
# on the same axes. What the trace shows is the mechanism every Bayesian model
# too large to integrate relies on: propose a move, compare posterior
# densities, accept or stay put, and let the time the chain spends somewhere
# stand in for the probability it belongs there.
# ---------------------------------------------------------------------------

metropolis_hastings <- function() {
  new_algorithm(
    slug = "metropolis-hastings",
    name = "Random-walk Metropolis-Hastings",
    chapter = "Bayesian computation",
    question = "How common is hypertension in older adults, with honest uncertainty?",
    blurb = paste(
      "A random-walk sampler proposes a small move from where it stands,",
      "computes the log posterior at both points, and accepts the move with",
      "probability min(1, r). Because the proposal is symmetric, r is just the",
      "ratio of posterior densities, and the normalising constant never has to",
      "be computed. Reject, and the chain records its current position again --",
      "staying put is a sample too. The step size is the thing to play with:",
      "too small and the chain crawls, too large and almost every proposal is",
      "refused."),
    stage = "data",
    complexity = list(time = "O(1) per iteration", space = "O(iterations)"),
    pseudocode = c(
      "theta <- 0",
      "repeat for each iteration:",
      "  propose theta* ~ Normal(theta, step^2)",
      "  log r <- log post(theta*) - log post(theta)",
      "  draw u ~ Uniform(0, 1)",
      "  if log u < log r:  theta <- theta*      # accept",
      "  else:              keep theta           # reject, and record it again",
      "  append theta to the chain"
    ),
    stats = list(
      list(key = "iter",     label = "Iter",     fmt = "%d",   source = "state"),
      list(key = "theta",    label = "theta",    fmt = "%.4f", source = "state"),
      list(key = "acc_rate", label = "Accept %", fmt = "%.1f", source = "state"),
      list(key = "accepted", label = "Accepted", fmt = "%d",   source = "count"),
      list(key = "proposed", label = "Proposed", fmt = "%d",   source = "count")
    ),
    legend = list(
      list(state = "settled", label = "chain"),
      list(state = "proposal", label = "proposal"),
      list(state = "accept", label = "accepted"),
      list(state = "reject", label = "rejected")
    ),
    controls = list(
      list(key = "step", label = "Proposal step size", type = "slider",
           min = 0.02, max = 1.2, value = 0.25, step = 0.02),
      list(key = "iters", label = "Iterations", type = "slider",
           min = 50, max = 400, value = 150, step = 25),
      list(key = "n", label = "Participants", type = "slider",
           min = 100, max = 839, value = 400, step = 50),
      list(key = "seed", label = "Chain seed", type = "slider",
           min = 1, max = 99, value = 21, step = 1)
    ),
    source_note = paste(
      "NHANES 2011-2012, aged 60+. Hypertension defined as averaged systolic",
      ">= 130 mmHg or diastolic >= 80 mmHg (2017 ACC/AHA). Prior on the",
      "log-odds: Normal(0, 2.5). No survey weights are applied."),
    prepare = mh_prepare,
    initial_state = mh_initial,
    trace = mh_trace,
    view = mh_view
  )
}

mh_prepare <- function(input) {
  d <- cohort_nhanes(min_age = 60)
  src <- attr(d, "source")
  n <- min(as.integer(input$n %||% 400), nrow(d))
  rng <- local_rng(input$seed %||% 21)
  on.exit(rng$restore(), add = TRUE)
  d <- d[sample.int(nrow(d), n), , drop = FALSE]
  y <- sum(d$hypertension)

  # One parameter, so the posterior can be integrated on a grid and the
  # sampler checked against it rather than against another sampler.
  grid <- seq(-4, 4, length.out = 8001)
  lp <- mh_logpost(grid, y, n)
  w <- exp(lp - max(lp)); w <- w / sum(w)
  post_mean <- sum(grid * w)
  post_sd <- sqrt(sum((grid - post_mean)^2 * w))
  cw <- cumsum(w)
  q <- stats::approx(cw, grid, xout = c(0.025, 0.5, 0.975), ties = "ordered")$y

  list(y = y, n = n, d = d, grid = grid, post_mean = post_mean,
       post_sd = post_sd, q025 = q[1], q50 = q[2], q975 = q[3],
       source = src)
}

#' Log posterior of the log-odds of hypertension, up to a constant
#'
#' Binomial likelihood with a weakly informative Normal(0, 2.5) prior on the
#' log-odds -- the prior conventionally used to keep a logistic parameter in a
#' plausible range without pulling it anywhere in particular.
#' @noRd
mh_logpost <- function(theta, y, n) {
  y * theta - n * log1p(exp(theta)) + stats::dnorm(theta, 0, 2.5, log = TRUE)
}

mh_initial <- function(data, input) {
  list(theta = 0, chain = 0, prop = NA_real_, logr = NA_real_,
       accepted_flag = NA, iter = 0L, acc_rate = NA_real_, phase = "init")
}

mh_trace <- function(data, input) {
  iters <- as.integer(input$iters %||% 150)
  step_sd <- as.numeric(input$step %||% 0.25)
  rng <- local_rng(input$seed %||% 21)
  on.exit(rng$restore(), add = TRUE)

  theta <- 0
  chain <- 0
  n_acc <- 0L
  steps <- list()
  lp_cur <- mh_logpost(theta, data$y, data$n)

  for (i in seq_len(iters)) {
    prop <- stats::rnorm(1, theta, step_sd)
    lp_prop <- mh_logpost(prop, data$y, data$n)
    logr <- lp_prop - lp_cur
    u <- stats::runif(1)

    steps[[length(steps) + 1L]] <- new_step(
      type = "propose", line = 3L,
      note = sprintf(paste("Iteration %d: propose %.4f from %.4f. The log",
                           "posterior ratio is %.3f, so the move is accepted",
                           "with probability %.3f."),
                     i, prop, theta, logr, min(1, exp(logr))),
      summary = sprintf("propose %.4f (log r %.3f)", prop, logr),
      detail = sprintf("iter %d", i),
      patch = list(prop = prop, logr = logr, iter = i, phase = "propose"),
      stats = list(proposed = 1))

    accept <- log(u) < logr
    if (accept) {
      theta <- prop
      lp_cur <- lp_prop
      n_acc <- n_acc + 1L
    }
    chain <- c(chain, theta)
    acc_rate <- 100 * n_acc / i

    steps[[length(steps) + 1L]] <- new_step(
      type = if (accept) "accept" else "reject", line = if (accept) 6L else 7L,
      note = sprintf(paste("u = %.3f, so the proposal is %s. The chain is at",
                           "%.4f (prevalence %.1f%%); %.1f%% of proposals have",
                           "been accepted."),
                     u, if (accept) "accepted" else "refused, and the current value recorded again",
                     theta, 100 / (1 + exp(-theta)), acc_rate),
      summary = sprintf("%s -> theta %.4f", if (accept) "accept" else "reject",
                        theta),
      detail = sprintf("iter %d", i),
      patch = list(theta = theta, chain = chain, acc_rate = acc_rate,
                   accepted_flag = accept, phase = "decide"),
      stats = if (accept) list(accepted = 1) else list())
  }
  steps
}

mh_view <- function(frame, data, input) {
  st <- frame$state
  iters <- as.integer(input$iters %||% 150)
  chain <- st$chain
  ch <- data.frame(x = seq_along(chain) - 1, y = chain, state = "settled",
                   alpha = 0.9)

  layers <- list(
    lyr_hline(data$post_mean, colour = "#5F7A61", linetype = "solid"),
    lyr_hline(data$q025, colour = "#B9B1A3", linetype = "dashed"),
    lyr_hline(data$q975, colour = "#B9B1A3", linetype = "dashed"),
    lyr_path(ch, linewidth = 0.55),
    lyr_points(data.frame(x = length(chain) - 1, y = st$theta,
                          state = "current", size = 2.8, alpha = 1))
  )

  # The proposal is drawn one tick ahead of the chain: a dashed reach out to
  # where the sampler is asking to go, then its colour says what happened.
  if (!is.na(st$prop)) {
    xn <- length(chain) - 1 + if (identical(st$phase, "propose")) 1 else 0
    pstate <- if (identical(st$phase, "propose")) "proposal"
              else if (isTRUE(st$accepted_flag)) "accept" else "reject"
    layers <- c(layers, list(
      lyr_segment(data.frame(x = xn - 1, y = chain[length(chain)],
                             xend = xn, yend = st$prop, state = pstate,
                             size = 0.5, alpha = 0.8)),
      lyr_points(data.frame(x = xn, y = st$prop, state = pstate, size = 2.6,
                            alpha = 1), shape = 1, stroke = 1.3)))
  }

  sub <- sprintf(paste("%d of %d participants hypertensive | chain at %.4f\n",
                       "grid posterior: mean %.4f (95%% %.3f to %.3f),",
                       "prevalence %.1f%%"),
                 data$y, data$n, st$theta, data$post_mean, data$q025,
                 data$q975, 100 / (1 + exp(-data$post_mean)))
  new_view(layers, x_label = "Iteration",
           y_label = "Log-odds of hypertension",
           x_limits = c(0, iters), subtitle = sub)
}
