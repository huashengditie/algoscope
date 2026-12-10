# ---------------------------------------------------------------------------
# Lesson 2 -- iteratively reweighted least squares.
#
# Public-health reading: logistic regression is the workhorse for a binary
# outcome such as diagnosed diabetes in older adults, and `glm()` returns its
# coefficients in a blink. What it does in that blink is this: repeatedly build
# a weighted least-squares problem whose solution is the next guess at the
# coefficients. The weights are mu(1 - mu) -- largest for participants whose
# predicted risk sits near one half, which is where the data are most
# informative about where the curve should go.
# ---------------------------------------------------------------------------

irls_logistic <- function() {
  new_algorithm(
    slug = "irls-logistic",
    name = "Iteratively reweighted least squares",
    chapter = "Estimation",
    question = "How does a logistic regression actually find its coefficients?",
    blurb = paste(
      "Logistic regression has no closed-form solution, so it is fitted by",
      "Fisher scoring, which for a generalised linear model takes the form of",
      "iteratively reweighted least squares. Each iteration linearises the",
      "model around the current fit to get a working response, weights each",
      "participant by the variance of their predicted outcome, and solves the",
      "resulting weighted least-squares problem. The deviance falls at every",
      "step and the coefficients are the ones `glm()` reports."),
    stage = "data",
    complexity = list(time = "O(n p^2) per iteration", space = "O(n p)"),
    pseudocode = c(
      "beta <- 0",
      "repeat:",
      "  eta <- X beta;  mu <- 1 / (1 + exp(-eta))",
      "  w   <- mu (1 - mu)                      # Fisher weights",
      "  z   <- eta + (y - mu) / w               # working response",
      "  beta <- solve(t(X) W X, t(X) W z)       # weighted least squares",
      "  deviance <- -2 sum(y log mu + (1-y) log(1-mu))",
      "until the deviance stops moving"
    ),
    stats = list(
      list(key = "iter",     label = "Iter",     fmt = "%d",    source = "state"),
      list(key = "deviance", label = "Deviance", fmt = "%.4f",  source = "state"),
      list(key = "max_db",   label = "max|dB|",  fmt = "%.2e",  source = "state"),
      list(key = "b_focus",  label = "B(focus)", fmt = "%.4f",  source = "state"),
      list(key = "solves",   label = "Solves",   fmt = "%d",    source = "count")
    ),
    legend = list(
      list(state = "event", label = "diagnosed"),
      list(state = "atrisk", label = "not diagnosed"),
      list(state = "active", label = "fitted risk")
    ),
    controls = list(
      list(key = "focus", label = "Curve drawn over", type = "select",
           choices = c("BMI", "BPSysAve", "Age"), value = "BMI"),
      list(key = "n", label = "Participants", type = "slider",
           min = 200, max = 839, value = 600, step = 50),
      list(key = "seed", label = "Sample seed", type = "slider",
           min = 1, max = 99, value = 11, step = 1),
      list(key = "max_iter", label = "Iteration cap", type = "slider",
           min = 3, max = 25, value = 12, step = 1)
    ),
    source_note = paste(
      "NHANES 2011-2012, aged 60+. Outcome: self-reported diagnosed diabetes.",
      "Predictors: age, body mass index, averaged systolic blood pressure.",
      "No survey weights; illustrative, not nationally representative."),
    prepare = irls_prepare,
    initial_state = irls_initial,
    trace = irls_trace,
    view = irls_view
  )
}

IRLS_LABELS <- c(BMI = "Body mass index (kg/m2)",
                 BPSysAve = "Systolic blood pressure (mmHg)",
                 Age = "Age (years, top-coded at 80)")

irls_prepare <- function(input) {
  d <- cohort_nhanes(min_age = 60)
  src <- attr(d, "source")
  n <- min(as.integer(input$n %||% 600), nrow(d))
  rng <- local_rng(input$seed %||% 11)
  on.exit(rng$restore(), add = TRUE)
  d <- d[sample.int(nrow(d), n), , drop = FALSE]
  # Jitter is drawn once, here, so the dots never twitch between frames.
  jitter <- stats::runif(n, -0.035, 0.035)

  X <- cbind(`(Intercept)` = 1, Age = d$Age, BMI = d$BMI, BPSysAve = d$BPSysAve)
  y <- d$diabetes
  focus <- input$focus %||% "BMI"
  grid <- seq(min(d[[focus]]), max(d[[focus]]), length.out = 150)
  list(X = X, y = y, d = d, n = n, jitter = jitter, focus = focus,
       focus_label = unname(IRLS_LABELS[focus]), grid = grid,
       means = colMeans(X), source = src)
}

irls_initial <- function(data, input) {
  b <- rep(0, ncol(data$X))
  names(b) <- colnames(data$X)
  list(beta = b, mu = rep(0.5, data$n), w = rep(0.25, data$n),
       deviance = NA_real_, max_db = NA_real_, iter = 0L,
       b_focus = 0, phase = "init")
}

#' Binomial deviance
#' @noRd
irls_deviance <- function(y, mu) {
  mu <- pmin(pmax(mu, 1e-10), 1 - 1e-10)
  -2 * sum(y * log(mu) + (1 - y) * log(1 - mu))
}

irls_trace <- function(data, input) {
  X <- data$X; y <- data$y
  beta <- rep(0, ncol(X)); names(beta) <- colnames(X)
  steps <- list()
  prev_dev <- Inf
  tol <- 1e-8
  max_iter <- as.integer(input$max_iter %||% 12)
  focus <- data$focus

  for (it in seq_len(max_iter)) {
    # ---- linearise: weights and working response at the current beta -------
    eta <- as.vector(X %*% beta)
    mu <- 1 / (1 + exp(-eta))
    w <- pmax(mu * (1 - mu), 1e-10)
    z <- eta + (y - mu) / w
    dev <- irls_deviance(y, mu)

    steps[[length(steps) + 1L]] <- new_step(
      type = "reweight", line = 4L,
      note = sprintf(paste("Iteration %d: each participant is reweighted by",
                           "mu(1-mu). Weights run from %.4f to %.4f -- the",
                           "heaviest sit nearest a predicted risk of one half."),
                     it, min(w), max(w)),
      summary = sprintf("weights %.4f to %.4f", min(w), max(w)),
      detail = sprintf("iter %d", it),
      patch = list(mu = mu, w = w, deviance = dev, iter = it,
                   phase = "reweight"),
      mark = list(highlight = "weights")
    )

    # ---- solve the weighted least-squares problem --------------------------
    XtW <- t(X * w)
    new_beta <- tryCatch(
      as.vector(solve(XtW %*% X, XtW %*% z)),
      error = function(e) beta)
    names(new_beta) <- colnames(X)
    max_db <- max(abs(new_beta - beta))
    beta <- new_beta
    eta2 <- as.vector(X %*% beta)
    mu2 <- 1 / (1 + exp(-eta2))
    dev2 <- irls_deviance(y, mu2)

    steps[[length(steps) + 1L]] <- new_step(
      type = "solve", line = 6L,
      note = sprintf(paste("Weighted least squares gives a new coefficient",
                           "vector; deviance %.4f (down %.4f). The %s",
                           "coefficient is now %.4f."),
                     dev2, dev - dev2, focus, beta[[focus]]),
      summary = sprintf("deviance %.4f", dev2),
      detail = sprintf("iter %d", it),
      patch = list(beta = beta, mu = mu2, deviance = dev2, max_db = max_db,
                   b_focus = unname(beta[[focus]]), phase = "solve"),
      mark = list(highlight = "curve"),
      stats = list(solves = 1)
    )

    if (abs(prev_dev - dev2) < tol) {
      steps[[length(steps) + 1L]] <- new_step(
        type = "converged", line = 8L,
        note = sprintf(paste("Converged: the deviance moved by less than %.0e.",
                             "These are the coefficients glm() reports."), tol),
        summary = "converged", detail = sprintf("iter %d", it),
        patch = list(phase = "done"))
      break
    }
    prev_dev <- dev2
  }
  steps
}

#' Fitted probability over the focus variable, other covariates at their means
#' @noRd
irls_curve <- function(data, beta) {
  mm <- data$means
  eta <- rep(0, length(data$grid))
  for (nm in names(mm)) {
    v <- if (nm == data$focus) data$grid else rep(mm[[nm]], length(data$grid))
    eta <- eta + beta[[nm]] * v
  }
  1 / (1 + exp(-eta))
}

irls_view <- function(frame, data, input) {
  st <- frame$state
  xv <- data$d[[data$focus]]
  wt <- st$w %||% rep(0.25, data$n)
  # Point area tracks the Fisher weight: the participants the next solve will
  # listen to hardest are the ones drawn largest.
  size <- 1.1 + 5.5 * (wt / max(wt))
  pts <- data.frame(
    x = xv,
    y = data$y + data$jitter,
    state = ifelse(data$y == 1, "event", "atrisk"),
    size = if (identical(st$phase, "reweight")) size else 1.8,
    alpha = 0.55)

  curve <- data.frame(x = data$grid, y = irls_curve(data, st$beta),
                      state = "active",
                      alpha = if (identical(st$phase, "solve")) 1 else 0.75)

  layers <- list(
    lyr_hline(0, colour = "#D6CFC2", linetype = "solid"),
    lyr_hline(1, colour = "#D6CFC2", linetype = "solid"),
    lyr_hline(0.5, colour = "#B9B1A3", linetype = "dotted"),
    lyr_points(pts),
    lyr_path(curve, linewidth = 1.4)
  )

  b <- st$beta
  sub <- if (is.na(st$deviance)) {
    sprintf("%d participants, %d diagnosed | all coefficients start at zero",
            data$n, sum(data$y))
  } else {
    sprintf(paste("%d participants, %d diagnosed | deviance %.3f\n",
                  "log-odds per unit: age %.3f, BMI %.3f, systolic %.3f"),
            data$n, sum(data$y), st$deviance, b[["Age"]], b[["BMI"]],
            b[["BPSysAve"]])
  }
  new_view(layers, x_label = data$focus_label,
           y_label = "Diagnosed diabetes (0/1) and fitted risk",
           y_limits = c(-0.12, 1.12), subtitle = sub)
}
