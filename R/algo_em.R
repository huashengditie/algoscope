# ---------------------------------------------------------------------------
# Lesson 1 -- the EM algorithm on a two-component Gaussian mixture.
#
# Public-health reading: a single marker measured across older adults often
# looks like one broad, skewed distribution. EM asks whether it is better read
# as two overlapping sub-populations -- say treated and untreated hypertension,
# or a frailer group separating from the rest -- without anyone ever observing
# which group a participant belongs to. The latent label is exactly what the E
# step estimates, and the alternation between "who probably belongs where" and
# "given that, what are the groups" is the whole algorithm.
# ---------------------------------------------------------------------------

MARKERS <- list(
  BPSysAve = list(label = "Systolic blood pressure (mmHg)",
                  short = "Systolic BP"),
  BMI      = list(label = "Body mass index (kg/m2)", short = "BMI"),
  TotChol  = list(label = "Total cholesterol (mmol/L)", short = "Total cholesterol")
)

em_mixture <- function() {
  new_algorithm(
    slug = "em-mixture",
    name = "EM for a latent two-group mixture",
    chapter = "Estimation",
    question = "Is this marker one population of older adults, or two?",
    blurb = paste(
      "Expectation-maximisation fits a mixture of two normal distributions to a",
      "single marker. The E step computes each participant's responsibility --",
      "the posterior probability that they belong to each component, given the",
      "current parameters. The M step then refits the two components as a",
      "weighted problem, using those responsibilities as the weights. The",
      "observed-data log-likelihood cannot decrease, which is why the curve on",
      "the rail only ever climbs."),
    stage = "data",
    complexity = list(time = "O(n k) per iteration", space = "O(n)"),
    pseudocode = c(
      "initialise weights, means and standard deviations",
      "repeat:",
      "  E step: r[i] <- P(component 1 | x[i], current parameters)",
      "  M step: weight <- mean(r)",
      "          mu[k]  <- weighted mean of x with weights r[, k]",
      "          sd[k]  <- weighted sd of x with weights r[, k]",
      "  record the observed-data log-likelihood",
      "until the log-likelihood changes by less than the tolerance"
    ),
    stats = list(
      list(key = "iter",   label = "Iter",    fmt = "%d",   source = "state"),
      list(key = "loglik", label = "Log-lik", fmt = "%.3f", source = "state"),
      list(key = "delta",  label = "Change",  fmt = "%.5f", source = "state"),
      list(key = "esteps", label = "E steps", fmt = "%d",   source = "count")
    ),
    legend = list(
      list(state = "k1", label = "component 1"),
      list(state = "k2", label = "component 2"),
      list(state = "muted", label = "observed")
    ),
    controls = list(
      list(key = "marker", label = "Marker", type = "select",
           choices = names(MARKERS), value = "BPSysAve"),
      list(key = "n", label = "Participants", type = "slider",
           min = 100, max = 800, value = 400, step = 50),
      list(key = "seed", label = "Sample seed", type = "slider",
           min = 1, max = 99, value = 7, step = 1),
      list(key = "max_iter", label = "Iteration cap", type = "slider",
           min = 5, max = 80, value = 40, step = 5)
    ),
    source_note = paste(
      "NHANES 2011-2012, aged 60+ (CRAN NHANES package). Resampled to a simple",
      "random sample, so no survey weights are applied; estimates are",
      "illustrative, not nationally representative."),
    prepare = em_prepare,
    initial_state = em_initial,
    trace = em_trace,
    view = em_view
  )
}

em_prepare <- function(input) {
  d <- cohort_nhanes(min_age = 60)
  marker <- input$marker %||% "BPSysAve"
  x <- d[[marker]]
  x <- x[is.finite(x)]
  n <- min(as.integer(input$n %||% 400), length(x))
  rng <- local_rng(input$seed %||% 7)
  on.exit(rng$restore(), add = TRUE)
  idx <- sample.int(length(x), n)
  x <- sort(x[idx])
  grid <- seq(min(x) - 2 * stats::sd(x), max(x) + 2 * stats::sd(x),
              length.out = 220)
  h <- graphics::hist(x, breaks = "FD", plot = FALSE)
  list(x = x, n = n, grid = grid,
       hist = data.frame(x = h$mids, y = h$density,
                         width = diff(h$breaks)[1]),
       marker = marker,
       label = MARKERS[[marker]]$label,
       short = MARKERS[[marker]]$short,
       source = attr(d, "source"))
}

em_initial <- function(data, input) {
  q <- stats::quantile(data$x, c(0.25, 0.75), names = FALSE)
  s <- stats::sd(data$x)
  list(weight = c(0.5, 0.5), mu = q, sd = c(s / 1.6, s / 1.6),
       r1 = NULL, loglik = NA_real_, delta = NA_real_, iter = 0L,
       phase = "init")
}

#' Observed-data log-likelihood of the two-component mixture
#' @noRd
em_loglik <- function(x, weight, mu, sd) {
  dens <- weight[1] * stats::dnorm(x, mu[1], sd[1]) +
          weight[2] * stats::dnorm(x, mu[2], sd[2])
  sum(log(pmax(dens, .Machine$double.xmin)))
}

em_trace <- function(data, input) {
  x <- data$x
  st <- em_initial(data, input)
  weight <- st$weight; mu <- st$mu; sdv <- st$sd
  steps <- list()
  prev_ll <- -Inf
  # In log-likelihood units: tight enough that the components have stopped
  # moving visibly, loose enough to be reached inside the iteration cap.
  tol <- 1e-4
  max_iter <- as.integer(input$max_iter %||% 40)

  for (it in seq_len(max_iter)) {
    # ---- E step: responsibilities under the current parameters -------------
    d1 <- weight[1] * stats::dnorm(x, mu[1], sdv[1])
    d2 <- weight[2] * stats::dnorm(x, mu[2], sdv[2])
    denom <- pmax(d1 + d2, .Machine$double.xmin)
    r1 <- d1 / denom
    ll <- em_loglik(x, weight, mu, sdv)
    delta <- if (is.finite(prev_ll)) ll - prev_ll else NA_real_
    hard1 <- sum(r1 > 0.5)

    steps[[length(steps) + 1L]] <- new_step(
      type = "e-step", line = 3L,
      note = sprintf(paste("E step %d: responsibilities recomputed.",
                           "%d of %d participants now lean to component 1;",
                           "log-likelihood %.3f."),
                     it, hard1, length(x), ll),
      summary = sprintf("responsibilities; log-lik %.3f", ll),
      detail = sprintf("iter %d", it),
      patch = list(r1 = r1, loglik = ll, delta = delta, phase = "E",
                   iter = it),
      mark = list(highlight = "responsibility"),
      stats = list(esteps = 1)
    )

    if (is.finite(delta) && abs(delta) < tol) {
      steps[[length(steps) + 1L]] <- new_step(
        type = "converged", line = 8L,
        note = sprintf(paste("Converged: the log-likelihood moved by %.2e,",
                             "below the tolerance of %.0e."), delta, tol),
        summary = "converged",
        detail = sprintf("iter %d", it),
        patch = list(phase = "done"))
      break
    }

    # ---- M step: refit both components as a weighted problem ---------------
    r <- cbind(r1, 1 - r1)
    nk <- colSums(r)
    weight <- nk / length(x)
    mu <- c(sum(r[, 1] * x), sum(r[, 2] * x)) / nk
    sdv <- sqrt(c(sum(r[, 1] * (x - mu[1])^2),
                  sum(r[, 2] * (x - mu[2])^2)) / nk)
    sdv <- pmax(sdv, 1e-8)

    steps[[length(steps) + 1L]] <- new_step(
      type = "m-step", line = 4L,
      note = sprintf(paste("M step %d: component 1 is %.0f%% of the sample at",
                           "%.1f (sd %.1f); component 2 is %.0f%% at %.1f",
                           "(sd %.1f)."),
                     it, 100 * weight[1], mu[1], sdv[1],
                     100 * weight[2], mu[2], sdv[2]),
      summary = sprintf("mu = (%.1f, %.1f)", mu[1], mu[2]),
      detail = sprintf("iter %d", it),
      patch = list(weight = weight, mu = mu, sd = sdv, phase = "M"),
      mark = list(highlight = "parameters")
    )
    prev_ll <- ll
  }

  # Two heavily overlapping components leave the likelihood almost flat along
  # a ridge, and EM's convergence is only linear, so the cap is often reached
  # with the log-likelihood still creeping upward. That is a property of the
  # algorithm worth seeing rather than hiding behind a loose tolerance.
  last <- steps[[length(steps)]]
  if (!identical(last$type, "converged")) {
    steps[[length(steps) + 1L]] <- new_step(
      type = "cap", line = 8L,
      note = sprintf(paste("Iteration cap reached with the log-likelihood",
                           "still rising by %.2e per iteration. EM converges",
                           "linearly, and slows down when the two components",
                           "overlap this much."),
                     abs(last$patch$delta %||% NA_real_)),
      summary = "iteration cap reached",
      detail = sprintf("iter %d", max_iter),
      patch = list(phase = "capped"))
  }
  steps
}

em_view <- function(frame, data, input) {
  st <- frame$state
  g <- data$grid
  c1 <- st$weight[1] * stats::dnorm(g, st$mu[1], st$sd[1])
  c2 <- st$weight[2] * stats::dnorm(g, st$mu[2], st$sd[2])

  layers <- list(
    lyr_bar(data.frame(x = data$hist$x, y = data$hist$y, state = "muted",
                       alpha = 0.55),
            width = data$hist$width[1]),
    lyr_path(data.frame(x = g, y = c1 + c2, state = "ink", alpha = 0.85),
             linewidth = 1.1),
    lyr_path(data.frame(x = g, y = c1, state = "k1",
                        alpha = if (identical(st$phase, "M")) 1 else 0.8),
             linewidth = 1.0),
    lyr_path(data.frame(x = g, y = c2, state = "k2",
                        alpha = if (identical(st$phase, "M")) 1 else 0.8),
             linewidth = 1.0),
    lyr_vline(st$mu[1], colour = stage_palette()[["k1"]]),
    lyr_vline(st$mu[2], colour = stage_palette()[["k2"]])
  )

  # The rug carries the E step: every participant, coloured by the component
  # they currently lean to, faded by how uncertain that is.
  ymax <- max(data$hist$y, c1 + c2, na.rm = TRUE)
  if (!is.null(st$r1)) {
    conf <- pmax(st$r1, 1 - st$r1)
    layers <- c(layers, list(lyr_points(data.frame(
      x = data$x,
      y = -0.08 * ymax,
      state = ifelse(st$r1 > 0.5, "k1", "k2"),
      alpha = 0.25 + 0.65 * (conf - 0.5) / 0.5,
      size = 1.5))))
  } else {
    layers <- c(layers, list(lyr_points(data.frame(
      x = data$x, y = -0.08 * ymax, state = "muted", alpha = 0.5,
      size = 1.5))))
  }

  sub <- if (is.na(st$loglik)) {
    sprintf("%d participants, starting values from the quartiles",
            length(data$x))
  } else {
    sprintf("%d participants | mixture: %.0f%% at %.1f and %.0f%% at %.1f | log-likelihood %.3f",
            length(data$x), 100 * st$weight[1], st$mu[1],
            100 * st$weight[2], st$mu[2], st$loglik)
  }
  new_view(layers, x_label = data$label, y_label = "Density", subtitle = sub)
}
