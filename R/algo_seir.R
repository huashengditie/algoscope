# ---------------------------------------------------------------------------
# Lesson 6 -- a stochastic SEIR process on a care-home contact network.
#
# Public-health reading: long-term care is where respiratory outbreaks do the
# most damage, because the people are the most vulnerable and the contacts are
# dense and repeated. A compartmental model written as differential equations
# assumes everyone mixes with everyone; a network model does not, and the
# difference shows -- outbreaks travel room by room, and staff are the bridges
# between wards. The vaccination control is the point of the lesson: coverage
# changes the shape of the outbreak, not merely its size.
#
# The network is simulated and the parameters are illustrative. Nothing here
# estimates the course of a real outbreak in a real facility.
# ---------------------------------------------------------------------------

seir_care_home <- function() {
  new_algorithm(
    slug = "seir-care-home",
    name = "SEIR on a care-home contact network",
    chapter = "Transmission",
    question = "How does one introduction move through a care home?",
    blurb = paste(
      "Each day, every infectious resident or staff member has a chance of",
      "infecting each susceptible contact, scaled by how much contact that",
      "edge represents: room-mates most, ward-mates less, staff with everyone",
      "on their ward. Newly infected people are exposed but not yet infectious",
      "-- the latent period is why an outbreak is always further along than it",
      "looks. Exposed people become infectious and infectious people recover,",
      "each with a fixed daily probability. Everything is stochastic, so the",
      "seed matters as much as the parameters."),
    stage = "network",
    complexity = list(time = "O(edges) per day", space = "O(nodes + edges)"),
    pseudocode = c(
      "seed one index case as infectious",
      "each day, using the state at the start of the day:",
      "  for each infectious i and susceptible contact j:",
      "    infect j with probability 1 - exp(-beta w[i,j] s[j])",
      "    where s[j] = 1 - VE if j is vaccinated",
      "  each exposed becomes infectious with probability 1 - exp(-sigma)",
      "  each infectious recovers with probability 1 - exp(-gamma)",
      "until no one is exposed or infectious"
    ),
    stats = list(
      list(key = "day",    label = "Day",       fmt = "%d",   source = "state"),
      list(key = "n_inf",  label = "Infectious", fmt = "%d",  source = "state"),
      list(key = "n_exp",  label = "Exposed",   fmt = "%d",   source = "state"),
      list(key = "cum",    label = "Ever infected", fmt = "%d", source = "state"),
      list(key = "attack", label = "Attack %",  fmt = "%.1f", source = "state"),
      list(key = "infections", label = "Transmissions", fmt = "%d",
           source = "count")
    ),
    legend = list(
      list(state = "S", label = "susceptible"),
      list(state = "E", label = "exposed"),
      list(state = "I", label = "infectious"),
      list(state = "R", label = "recovered"),
      list(state = "active", label = "transmission")
    ),
    controls = list(
      list(key = "beta", label = "Transmission per contact-day", type = "slider",
           min = 0.02, max = 0.5, value = 0.12, step = 0.02),
      list(key = "vax", label = "Vaccination coverage", type = "slider",
           min = 0, max = 0.9, value = 0, step = 0.1),
      list(key = "ve", label = "Vaccine effect on susceptibility", type = "slider",
           min = 0.2, max = 0.9, value = 0.55, step = 0.05),
      list(key = "days", label = "Days to simulate", type = "slider",
           min = 10, max = 45, value = 25, step = 5),
      list(key = "index", label = "Index case", type = "select",
           choices = c("staff", "resident"), value = "staff"),
      list(key = "seed", label = "Outbreak seed", type = "slider",
           min = 1, max = 99, value = 8, step = 1)
    ),
    source_note = paste(
      "Simulated care home: 3 wards, 24 residents in shared rooms, 6 staff.",
      "Latent period 3 days, infectious period 7 days. Not measured contact",
      "data; no estimate here describes a real facility."),
    prepare = seir_prepare,
    initial_state = seir_initial,
    trace = seir_trace,
    view = seir_view
  )
}

SEIR_SIGMA <- 1 / 3   # mean latent period, days
SEIR_GAMMA <- 1 / 7   # mean infectious period, days

#' Draw who is vaccinated and who brings the infection in
#'
#' Kept on its own random stream so that the epidemic's draws do not shift
#' merely because coverage changed the number of people to sample.
#' @noRd
seir_assign <- function(nodes, coverage, index_role, seed) {
  rng <- local_rng(seed + 7919L)
  on.exit(rng$restore(), add = TRUE)
  vax <- stats::setNames(rep(FALSE, nrow(nodes)), nodes$id)
  n_v <- round(coverage * nrow(nodes))
  if (n_v > 0) vax[sample.int(nrow(nodes), n_v)] <- TRUE
  candidates <- nodes$id[nodes$role == index_role]
  list(vax = vax, index_case = candidates[sample.int(length(candidates), 1)])
}

seir_prepare <- function(input) {
  g <- care_home_network(seed = 42)
  nodes <- g$nodes
  coverage <- as.numeric(input$vax %||% 0)
  index_role <- input$index %||% "staff"
  asg <- seir_assign(nodes, coverage, index_role, input$seed %||% 8)

  # Adjacency as a list of (neighbour, weight) pairs, built once.
  nb <- lapply(nodes$id, function(id) {
    e1 <- g$edges[g$edges$a == id, c("b", "w")]
    e2 <- g$edges[g$edges$b == id, c("a", "w")]
    names(e1) <- names(e2) <- c("id", "w")
    rbind(e1, e2)
  })
  names(nb) <- nodes$id

  data <- list(nodes = nodes, edges = g$edges, nb = nb, vax = asg$vax,
               role = stats::setNames(nodes$role, nodes$id),
               index_case = asg$index_case, meta = g$meta, N = nrow(nodes),
               coverage = coverage, index_role = index_role,
               source = g$meta$source)

  # One run is one realisation, and a single realisation cannot tell you what
  # coverage does: a lucky seed at 40% coverage can infect more people than an
  # unlucky one at zero. The ensemble below repeats the whole experiment --
  # new vaccinees, new index case, new epidemic -- so the readout under the
  # stage compares distributions rather than anecdotes.
  data$ensemble <- seir_ensemble(data, input)
  data
}

#' Attack rate across independent replications at these settings
#' @noRd
seir_ensemble <- function(data, input, reps = 60L) {
  beta <- as.numeric(input$beta %||% 0.12)
  ve <- as.numeric(input$ve %||% 0.55)
  days <- as.integer(input$days %||% 25)
  att <- vapply(seq_len(reps), function(s) {
    asg <- seir_assign(data$nodes, data$coverage, data$index_role, s)
    seir_simulate(data, beta, ve, days, seed = s, vax = asg$vax,
                  index_case = asg$index_case, record = FALSE)$attack
  }, numeric(1))
  list(reps = reps, mean = mean(att), median = stats::median(att),
       lo = unname(stats::quantile(att, 0.1)),
       hi = unname(stats::quantile(att, 0.9)))
}

#' Compartment counts from a status vector
#' @noRd
seir_counts <- function(status, N) {
  n_e <- sum(status == "E"); n_i <- sum(status == "I")
  n_r <- sum(status == "R")
  cum <- n_e + n_i + n_r
  list(n_exp = n_e, n_inf = n_i, n_rec = n_r, n_sus = sum(status == "S"),
       cum = cum, attack = 100 * cum / N)
}

seir_initial <- function(data, input) {
  status <- stats::setNames(rep("S", data$N), data$nodes$id)
  c(list(status = status, day = 0L, active_edge = NULL,
         used_edges = character(0), phase = "init"),
    seir_counts(status, data$N))
}

#' Undirected key for an edge
#' @noRd
edge_key <- function(a, b) paste(pmin(a, b), pmax(a, b), sep = "|")

seir_trace <- function(data, input) {
  seir_simulate(data,
                beta = as.numeric(input$beta %||% 0.12),
                ve = as.numeric(input$ve %||% 0.55),
                days = as.integer(input$days %||% 25),
                seed = input$seed %||% 8,
                vax = data$vax, index_case = data$index_case,
                record = TRUE)
}

#' The simulation core
#'
#' Called twice with the same code path: `record = TRUE` emits the trace the
#' interface plays, `record = FALSE` returns only the final compartment counts
#' for the ensemble. One implementation, so the summary under the stage can
#' never drift away from the run on it.
#' @noRd
seir_simulate <- function(data, beta, ve, days, seed, vax, index_case,
                          record = TRUE) {
  rng <- local_rng(seed)
  on.exit(rng$restore(), add = TRUE)

  status <- stats::setNames(rep("S", data$N), data$nodes$id)
  status[index_case] <- "I"
  used <- character(0)
  steps <- list()
  emit <- function(...) if (record) steps[[length(steps) + 1L]] <<- new_step(...)

  emit(
    type = "seed", line = 1L,
    note = sprintf(paste("Day 0: %s %s arrives infectious. %d of %d people",
                         "are vaccinated."),
                   data$role[[index_case]], index_case, sum(vax), data$N),
    summary = sprintf("index case %s", index_case),
    detail = "day 0",
    patch = c(list(status = status, day = 0L, phase = "seed"),
              seir_counts(status, data$N)))

  for (d in seq_len(days)) {
    # Every event for the day is drawn from the state at the START of the day,
    # then applied; emitting them one at a time is a presentation choice and
    # does not let an infection on day d go on to infect someone else on day d.
    infectious <- names(status)[status == "I"]
    exposures <- list()
    for (i in infectious) {
      nbi <- data$nb[[i]]
      if (!nrow(nbi)) next
      for (r in seq_len(nrow(nbi))) {
        j <- nbi$id[r]
        if (status[[j]] != "S") next
        if (any(vapply(exposures, function(e) e$to == j, logical(1)))) next
        s_j <- if (vax[[j]]) 1 - ve else 1
        p <- 1 - exp(-beta * nbi$w[r] * s_j)
        if (stats::runif(1) < p) {
          exposures[[length(exposures) + 1L]] <- list(from = i, to = j, p = p)
        }
      }
    }
    becoming <- names(status)[status == "E"][
      stats::runif(sum(status == "E")) < 1 - exp(-SEIR_SIGMA)]
    recovering <- names(status)[status == "I"][
      stats::runif(sum(status == "I")) < 1 - exp(-SEIR_GAMMA)]

    cnt <- seir_counts(status, data$N)
    emit(
      type = "day", line = 2L,
      note = sprintf(paste("Day %d begins: %d susceptible, %d exposed, %d",
                           "infectious, %d recovered."),
                     d, cnt$n_sus, cnt$n_exp, cnt$n_inf, cnt$n_rec),
      summary = sprintf("day %d opens", d), detail = sprintf("day %d", d),
      patch = c(list(day = d, active_edge = NULL, phase = "day"), cnt))

    for (ev in exposures) {
      status[[ev$to]] <- "E"
      used <- union(used, edge_key(ev$from, ev$to))
      cnt <- seir_counts(status, data$N)
      emit(
        type = "infect", line = 4L,
        note = sprintf(paste("%s infects %s (daily probability %.3f on that",
                             "contact)%s. %s is exposed, not yet infectious."),
                       ev$from, ev$to, ev$p,
                       if (vax[[ev$to]]) ", despite vaccination" else "",
                       ev$to),
        summary = sprintf("%s -> %s", ev$from, ev$to),
        detail = sprintf("day %d", d),
        patch = c(list(status = status, active_edge = c(ev$from, ev$to),
                       used_edges = used, phase = "infect"), cnt),
        stats = list(infections = 1))
    }

    if (length(becoming) || length(recovering)) {
      status[becoming] <- "I"
      status[recovering] <- "R"
      cnt <- seir_counts(status, data$N)
      emit(
        type = "progress", line = 6L,
        note = sprintf(paste("End of day %d: %d became infectious, %d",
                             "recovered. %d infectious remain."),
                       d, length(becoming), length(recovering), cnt$n_inf),
        summary = sprintf("%d to I, %d to R", length(becoming),
                          length(recovering)),
        detail = sprintf("day %d", d),
        patch = c(list(status = status, active_edge = NULL,
                       phase = "progress"), cnt))
    }

    if (!any(status %in% c("E", "I"))) {
      cnt <- seir_counts(status, data$N)
      emit(
        type = "over", line = 8L,
        note = sprintf(paste("Outbreak over on day %d: no one is exposed or",
                             "infectious. %d of %d people were infected",
                             "(%.1f%%)."),
                       d, cnt$cum, data$N, cnt$attack),
        summary = "outbreak over", detail = sprintf("day %d", d),
        patch = c(list(phase = "over"), cnt))
      break
    }
  }
  if (record) steps else seir_counts(status, data$N)
}

seir_view <- function(frame, data, input) {
  st <- frame$state
  nodes <- data$nodes
  status <- st$status

  # Edges: grey by default, darkened once they have carried an infection, lit
  # amber for the transmission the playhead is sitting on.
  ek <- edge_key(data$edges$a, data$edges$b)
  estate <- ifelse(ek %in% st$used_edges, "settled", "idle")
  esize <- ifelse(estate == "settled", 0.7, 0.22)
  ealpha <- ifelse(estate == "settled", 0.85, 0.3)
  if (!is.null(st$active_edge)) {
    hit <- ek == edge_key(st$active_edge[1], st$active_edge[2])
    estate[hit] <- "active"; esize[hit] <- 1.8; ealpha[hit] <- 1
  }
  ex <- nodes$x[match(data$edges$a, nodes$id)]
  ey <- nodes$y[match(data$edges$a, nodes$id)]
  exend <- nodes$x[match(data$edges$b, nodes$id)]
  eyend <- nodes$y[match(data$edges$b, nodes$id)]
  edges <- data.frame(x = ex, y = ey, xend = exend, yend = eyend,
                      state = estate, size = esize, alpha = ealpha)

  vax <- data$vax[nodes$id]
  nd <- data.frame(x = nodes$x, y = nodes$y,
                   state = unname(status[nodes$id]),
                   size = ifelse(nodes$role == "staff", 4.6, 3.4),
                   alpha = 1, label = nodes$label, stringsAsFactors = FALSE)

  layers <- list(lyr_network(nd[!vax, , drop = FALSE], edges, labels = FALSE))
  if (any(vax)) {
    # Vaccinated people are drawn as triangles: same compartment colours, a
    # different mark, so coverage is visible at a glance.
    layers <- c(layers, list(lyr_points(nd[vax, , drop = FALSE], shape = 17)))
  }

  ens <- data$ensemble
  sub <- sprintf(paste("Day %d | S %d, E %d, I %d, R %d | this run: %d of %d",
                       "infected (%.1f%%)\n%d runs at %.0f%% coverage:",
                       "mean %.1f%% infected (10th-90th pct %.1f-%.1f%%)",
                       "| SIMULATED network"),
                 st$day, st$n_sus, st$n_exp, st$n_inf, st$n_rec, st$cum,
                 data$N, st$attack, ens$reps, 100 * data$coverage,
                 ens$mean, ens$lo, ens$hi)
  v <- new_view(layers, x_label = "", y_label = "", subtitle = sub)
  v$equal_axes <- TRUE
  v$blank_axes <- TRUE
  v
}
