# ---------------------------------------------------------------------------
# Lesson 4 -- the Kaplan-Meier product-limit estimator.
#
# Public-health reading: follow-up studies of older adults end with most people
# still alive and a few lost along the way, so the average survival time is not
# something you can simply average. The product-limit estimator works instead
# in conditional pieces: at each death it asks what fraction of those still
# being watched survived that instant, and multiplies. Censored participants
# are not deleted -- they count in the risk set right up to the moment they
# leave it, which is the whole trick.
# ---------------------------------------------------------------------------

Z95 <- stats::qnorm(0.975)

kaplan_meier <- function() {
  new_algorithm(
    slug = "kaplan-meier",
    name = "The Kaplan-Meier risk-set sweep",
    chapter = "Time to event",
    question = "How long do older adults survive, when most are still alive?",
    blurb = paste(
      "The estimator sweeps forward through the distinct death times. At each",
      "one it reads off the risk set -- everyone still alive and still being",
      "followed an instant before -- and multiplies the running survival",
      "estimate by the fraction of them who survived. Participants censored",
      "between two deaths never appear as a drop in the curve; they simply",
      "shrink the next risk set. Greenwood's formula accumulates the variance",
      "of the log survival alongside, giving the band."),
    stage = "data",
    complexity = list(time = "O(n log n) to sort, O(m) to sweep",
                      space = "O(m) for m distinct death times"),
    pseudocode = c(
      "sort the distinct death times t[1] < t[2] < ...",
      "S <- 1;  V <- 0",
      "at each death time t:",
      "  n <- number still at risk just before t",
      "  d <- deaths at t",
      "  S <- S * (1 - d / n)                 # product limit",
      "  V <- V + d / (n * (n - d))           # Greenwood",
      "  band <- S * exp(+/- 1.96 sqrt(V))",
      "censored participants leave the risk set without a drop"
    ),
    stats = list(
      list(key = "time",    label = "t (yr)",  fmt = "%.3f", source = "state"),
      list(key = "n_risk",  label = "At risk", fmt = "%d",   source = "state"),
      list(key = "surv",    label = "S(t)",    fmt = "%.4f", source = "state"),
      list(key = "events",  label = "Deaths",  fmt = "%d",   source = "count"),
      list(key = "censored", label = "Censored", fmt = "%d", source = "count")
    ),
    legend = function(data, input) {
      lv <- levels(data$strata_levels)
      c(lapply(seq_along(lv), function(i) list(state = lv[i], label = lv[i])),
        list(list(state = "current", label = "this death time")))
    },
    controls = list(
      list(key = "strata", label = "Compare", type = "select",
           choices = c("none", "sex", "flc_group", "mgus"), value = "none"),
      list(key = "min_age", label = "Minimum age", type = "slider",
           min = 65, max = 80, value = 65, step = 5),
      list(key = "n", label = "Participants", type = "slider",
           min = 100, max = 600, value = 300, step = 50),
      list(key = "seed", label = "Sample seed", type = "slider",
           min = 1, max = 99, value = 5, step = 1)
    ),
    source_note = paste(
      "Mayo Clinic free light chain study (survival::flchain), Olmsted County",
      "residents, restricted by age. All-cause mortality, follow-up in years.",
      "A random subsample is drawn so the sweep is short enough to watch."),
    prepare = km_prepare,
    initial_state = km_initial,
    trace = km_trace,
    view = km_view
  )
}

km_prepare <- function(input) {
  strata_by <- input$strata %||% "none"
  d <- cohort_flchain(min_age = as.integer(input$min_age %||% 65),
                      strata_by = strata_by)
  src <- attr(d, "source")
  n <- min(as.integer(input$n %||% 300), nrow(d))
  rng <- local_rng(input$seed %||% 5)
  on.exit(rng$restore(), add = TRUE)
  d <- d[sample.int(nrow(d), n), , drop = FALSE]
  d$strata <- droplevels(d$strata)
  lv <- levels(d$strata)

  # The sweep plan: one row per (stratum, distinct death time), carrying the
  # risk set, the deaths, and how many were censored since the previous death.
  plan <- do.call(rbind, lapply(lv, function(s) {
    sub <- d[d$strata == s, ]
    et <- sort(unique(sub$time[sub$event == 1]))
    if (!length(et)) return(NULL)
    prev <- c(0, et[-length(et)])
    data.frame(
      stratum = s,
      time = et,
      n_risk = vapply(et, function(t) sum(sub$time >= t), numeric(1)),
      n_event = vapply(et, function(t) sum(sub$time == t & sub$event == 1),
                       numeric(1)),
      n_cens = vapply(seq_along(et), function(i)
        sum(sub$event == 0 & sub$time >= prev[i] & sub$time < et[i]),
        numeric(1)),
      stringsAsFactors = FALSE)
  }))
  plan <- plan[order(plan$time, plan$stratum), , drop = FALSE]
  rownames(plan) <- NULL

  list(d = d, plan = plan, n = n, strata_by = strata_by,
       strata_levels = d$strata, levels = lv,
       max_time = max(d$time), source = src)
}

km_initial <- function(data, input) {
  lv <- data$levels
  S <- stats::setNames(rep(1, length(lv)), lv)
  V <- stats::setNames(rep(0, length(lv)), lv)
  list(S = S, V = V,
       curve = data.frame(time = rep(0, length(lv)), surv = 1, lower = 1,
                          upper = 1, stratum = lv, stringsAsFactors = FALSE),
       time = 0, n_risk = NA_integer_, surv = 1, cur_stratum = NA_character_,
       phase = "init")
}

km_trace <- function(data, input) {
  plan <- data$plan
  S <- stats::setNames(rep(1, length(data$levels)), data$levels)
  V <- stats::setNames(rep(0, length(data$levels)), data$levels)
  curve <- km_initial(data, input)$curve
  steps <- vector("list", nrow(plan))

  for (i in seq_len(nrow(plan))) {
    s <- plan$stratum[i]; n <- plan$n_risk[i]
    dd <- plan$n_event[i]; t <- plan$time[i]
    factor_i <- 1 - dd / n
    S[[s]] <- S[[s]] * factor_i
    # Greenwood's variance of log S; the term is undefined when a death time
    # empties the risk set, in which case the band closes on zero.
    V[[s]] <- V[[s]] + if (n > dd) dd / (n * (n - dd)) else 0
    se <- sqrt(V[[s]])
    lo <- if (S[[s]] > 0) S[[s]] * exp(-Z95 * se) else 0
    hi <- if (S[[s]] > 0) min(1, S[[s]] * exp(Z95 * se)) else 0
    curve <- rbind(curve, data.frame(time = t, surv = S[[s]], lower = lo,
                                     upper = hi, stratum = s,
                                     stringsAsFactors = FALSE))

    steps[[i]] <- new_step(
      type = "death", line = 6L,
      note = sprintf(paste("t = %.3f yr%s: %d still at risk, %d died, so",
                           "survival is multiplied by %.4f and stands at",
                           "%.4f. %d were censored since the previous death."),
                     t, if (data$strata_by == "none") "" else sprintf(" (%s)", s),
                     n, dd, factor_i, S[[s]], plan$n_cens[i]),
      summary = sprintf("x %.4f -> S = %.4f", factor_i, S[[s]]),
      detail = sprintf("t=%.2f", t),
      patch = list(S = S, V = V, curve = curve, time = t, n_risk = n,
                   surv = S[[s]], cur_stratum = s, phase = "death"),
      mark = list(at = c(t, S[[s]])),
      stats = list(events = dd, censored = plan$n_cens[i]))
  }

  # Participants censored after the last death in their stratum never enter the
  # sweep, so they are counted here; otherwise the censored total on the rail
  # would not reconcile with the cohort.
  tail_cens <- sum(data$d$event == 0) - sum(plan$n_cens)
  steps[[length(steps) + 1L]] <- new_step(
    type = "end", line = 9L,
    note = sprintf(paste("End of follow-up. %d participants were still being",
                         "followed after the last death and are censored",
                         "there; the curve stays flat to the right of its",
                         "last drop."), tail_cens),
    summary = "end of follow-up", detail = sprintf("t=%.2f", data$max_time),
    patch = list(phase = "end"),
    stats = list(censored = tail_cens))
  steps
}

#' Expand a curve into step-shaped coordinates, so a band drawn under a
#' step function has square corners rather than sloped ones.
#' @noRd
step_expand <- function(df) {
  if (nrow(df) < 2) return(df)
  idx <- rep(seq_len(nrow(df)), each = 2)[-1]
  out <- df[idx, , drop = FALSE]
  out$time <- c(df$time[1], rep(df$time[-1], each = 2))
  out
}

km_view <- function(frame, data, input) {
  st <- frame$state
  curve <- st$curve
  layers <- list()

  for (s in data$levels) {
    sc <- curve[curve$stratum == s, , drop = FALSE]
    if (!nrow(sc)) next
    band <- step_expand(sc[order(sc$time), ])
    layers <- c(layers, list(lyr_ribbon(data.frame(
      x = band$time, ymin = band$lower, ymax = band$upper,
      state = s, group = s, alpha = 0.13))))
  }
  for (s in data$levels) {
    sc <- curve[curve$stratum == s, , drop = FALSE]
    if (!nrow(sc)) next
    sc <- sc[order(sc$time), ]
    layers <- c(layers, list(lyr_step(data.frame(
      x = sc$time, y = sc$surv, state = s, group = s, alpha = 0.95),
      linewidth = 1.1)))
  }
  if (!is.na(st$cur_stratum)) {
    layers <- c(layers,
      list(lyr_vline(st$time, colour = "#C8761B", linetype = "dotted"),
           lyr_points(data.frame(x = st$time, y = st$surv, state = "current",
                                 size = 3.4, alpha = 1))))
  }

  sub <- if (identical(st$phase, "init")) {
    sprintf("%d participants, %d deaths to sweep | everyone starts at S = 1",
            data$n, sum(data$plan$n_event))
  } else {
    sprintf(paste("%d participants | at t = %.2f yr: %d at risk, S = %.4f%s |",
                  "%d of %d death times swept"),
            data$n, st$time, st$n_risk, st$surv,
            if (data$strata_by == "none") ""
            else sprintf(" (%s)", st$cur_stratum),
            frame$index, nrow(data$plan))
  }
  new_view(layers, x_label = "Years since enrolment",
           y_label = "Probability of surviving", y_limits = c(0, 1),
           x_limits = c(0, data$max_time), subtitle = sub)
}
