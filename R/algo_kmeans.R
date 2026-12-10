# ---------------------------------------------------------------------------
# Lesson 3 -- Lloyd's algorithm for k-means.
#
# Public-health reading: cardiometabolic risk in older adults is usually
# reported one marker at a time, but people arrive as profiles. k-means asks
# whether those profiles fall into a small number of recognisable types. The
# algorithm itself is two moves repeated: every participant joins the nearest
# centre, then every centre moves to the mean of whoever joined it. Both moves
# can only lower the within-cluster sum of squares, which is why it always
# stops -- and why where it stops depends on where it started.
# ---------------------------------------------------------------------------

KM_PAIRS <- list(
  "BMI + systolic BP"    = c("BMI", "BPSysAve"),
  "BMI + cholesterol"    = c("BMI", "TotChol"),
  "Systolic BP + cholesterol" = c("BPSysAve", "TotChol")
)
KM_AXIS <- c(BMI = "Body mass index", BPSysAve = "Systolic blood pressure",
             TotChol = "Total cholesterol")

kmeans_profiles <- function() {
  new_algorithm(
    slug = "kmeans-profiles",
    name = "Lloyd's algorithm for k-means",
    chapter = "Pattern",
    question = "Do older adults' risk-factor profiles fall into types?",
    blurb = paste(
      "k-means partitions participants into k groups by alternating two",
      "steps. The assignment step sends every participant to the nearest",
      "centre; the update step moves every centre to the mean of its members.",
      "Neither step can raise the within-cluster sum of squares, so the",
      "algorithm converges -- but only to a local optimum, which is why the",
      "starting seed changes the answer. Markers are standardised first, so",
      "that distance is not dominated by whichever variable has the larger",
      "units."),
    stage = "data",
    complexity = list(time = "O(n k) per iteration", space = "O(n + k)"),
    pseudocode = c(
      "choose k participants at random as starting centres",
      "repeat:",
      "  assign: cluster[i] <- argmin_k || x[i] - centre[k] ||",
      "  update: centre[k] <- mean of the x[i] assigned to k",
      "  WCSS <- sum of squared distances to assigned centres",
      "until no assignment changes"
    ),
    stats = list(
      list(key = "iter",  label = "Iter",  fmt = "%d",    source = "state"),
      list(key = "wcss",  label = "WCSS",  fmt = "%.3f",  source = "state"),
      list(key = "moved", label = "Moved", fmt = "%d",    source = "state"),
      list(key = "assigns", label = "Assigns", fmt = "%d", source = "count")
    ),
    legend = list(
      list(state = "c1", label = "cluster 1"),
      list(state = "c2", label = "cluster 2"),
      list(state = "c3", label = "cluster 3"),
      list(state = "c4", label = "cluster 4"),
      list(state = "c5", label = "cluster 5")
    ),
    controls = list(
      list(key = "pair", label = "Markers", type = "select",
           choices = names(KM_PAIRS), value = "BMI + systolic BP"),
      list(key = "k", label = "Clusters (k)", type = "slider",
           min = 2, max = 5, value = 3, step = 1),
      list(key = "n", label = "Participants", type = "slider",
           min = 100, max = 800, value = 400, step = 50),
      list(key = "seed", label = "Start seed", type = "slider",
           min = 1, max = 99, value = 3, step = 1)
    ),
    source_note = paste(
      "NHANES 2011-2012, aged 60+. Markers standardised to z-scores before",
      "clustering. Clusters are descriptive groupings, not diagnoses."),
    prepare = kmeans_prepare,
    initial_state = kmeans_initial,
    trace = kmeans_trace,
    view = kmeans_view
  )
}

kmeans_prepare <- function(input) {
  d <- cohort_nhanes(min_age = 60)
  src <- attr(d, "source")
  pair <- KM_PAIRS[[input$pair %||% "BMI + systolic BP"]]
  d <- d[stats::complete.cases(d[, pair]), , drop = FALSE]
  n <- min(as.integer(input$n %||% 400), nrow(d))
  k <- as.integer(input$k %||% 3)
  rng <- local_rng(input$seed %||% 3)
  on.exit(rng$restore(), add = TRUE)
  d <- d[sample.int(nrow(d), n), , drop = FALSE]
  X <- scale(as.matrix(d[, pair]))
  start <- X[sample.int(n, k), , drop = FALSE]
  list(X = unname(X), raw = d[, pair], n = n, k = k, pair = pair,
       start = unname(start),
       x_label = sprintf("%s (z-score)", KM_AXIS[[pair[1]]]),
       y_label = sprintf("%s (z-score)", KM_AXIS[[pair[2]]]),
       source = src)
}

kmeans_initial <- function(data, input) {
  list(centres = data$start, assign = NULL, prev_centres = NULL,
       wcss = NA_real_, moved = NA_integer_, iter = 0L, phase = "init")
}

#' Squared distance of every row of X to every centre
#' @noRd
dist2 <- function(X, C) {
  out <- matrix(0, nrow(X), nrow(C))
  for (j in seq_len(nrow(C))) {
    diff <- sweep(X, 2, C[j, ], "-")
    out[, j] <- rowSums(diff * diff)
  }
  out
}

kmeans_trace <- function(data, input) {
  X <- data$X; k <- data$k
  centres <- data$start
  assign <- rep(NA_integer_, nrow(X))
  steps <- list()
  max_iter <- 50L

  steps[[1L]] <- new_step(
    type = "seed", line = 1L,
    note = sprintf(paste("%d participants standardised; %d of them picked at",
                         "random as starting centres."), nrow(X), k),
    summary = "starting centres chosen", detail = "init",
    patch = list(centres = centres, phase = "seed"))

  for (it in seq_len(max_iter)) {
    # ---- assignment step ---------------------------------------------------
    D <- dist2(X, centres)
    new_assign <- max.col(-D, ties.method = "first")
    moved <- if (all(is.na(assign))) nrow(X) else sum(new_assign != assign)
    assign <- new_assign
    wcss <- sum(D[cbind(seq_len(nrow(X)), assign)])
    sizes <- tabulate(assign, nbins = k)

    steps[[length(steps) + 1L]] <- new_step(
      type = "assign", line = 3L,
      note = sprintf(paste("Iteration %d, assignment: %d participants changed",
                           "cluster. Sizes are %s; within-cluster sum of",
                           "squares %.3f."),
                     it, moved, paste(sizes, collapse = "/"), wcss),
      summary = sprintf("%d moved, WCSS %.3f", moved, wcss),
      detail = sprintf("iter %d", it),
      patch = list(assign = assign, wcss = wcss, moved = moved, iter = it,
                   phase = "assign"),
      stats = list(assigns = 1))

    if (moved == 0L) {
      steps[[length(steps) + 1L]] <- new_step(
        type = "converged", line = 6L,
        note = paste("No participant changed cluster, so the centres cannot",
                     "move either. This partition is a local optimum."),
        summary = "converged", detail = sprintf("iter %d", it),
        patch = list(phase = "done"))
      break
    }

    # ---- update step -------------------------------------------------------
    prev <- centres
    for (j in seq_len(k)) {
      members <- which(assign == j)
      # An emptied cluster keeps its previous centre rather than vanishing.
      if (length(members)) {
        centres[j, ] <- colMeans(X[members, , drop = FALSE])
      }
    }
    shift <- sqrt(rowSums((centres - prev)^2))

    steps[[length(steps) + 1L]] <- new_step(
      type = "update", line = 4L,
      note = sprintf(paste("Iteration %d, update: each centre moves to the",
                           "mean of its members. Largest move %.4f."),
                     it, max(shift)),
      summary = sprintf("centres move up to %.4f", max(shift)),
      detail = sprintf("iter %d", it),
      patch = list(centres = centres, prev_centres = prev, phase = "update"))
  }
  steps
}

kmeans_view <- function(frame, data, input) {
  st <- frame$state
  X <- data$X
  cl <- st$assign
  pts <- data.frame(
    x = X[, 1], y = X[, 2],
    state = if (is.null(cl)) "muted" else paste0("c", cl),
    size = 1.9, alpha = 0.7)

  layers <- list()
  # The assignment step is the one worth seeing drawn: every participant
  # tethered to the centre they just joined.
  if (identical(st$phase, "assign") && !is.null(cl)) {
    layers <- c(layers, list(lyr_segment(data.frame(
      x = X[, 1], y = X[, 2],
      xend = st$centres[cl, 1], yend = st$centres[cl, 2],
      state = paste0("c", cl), size = 0.25, alpha = 0.22))))
  }
  if (identical(st$phase, "update") && !is.null(st$prev_centres)) {
    layers <- c(layers, list(lyr_segment(data.frame(
      x = st$prev_centres[, 1], y = st$prev_centres[, 2],
      xend = st$centres[, 1], yend = st$centres[, 2],
      state = "active", size = 1.0, alpha = 0.9))))
  }
  layers <- c(layers, list(
    lyr_points(pts),
    lyr_points(data.frame(
      x = st$centres[, 1], y = st$centres[, 2],
      state = paste0("c", seq_len(nrow(st$centres))),
      size = 6, alpha = 1), shape = 4, stroke = 1.6)))

  sub <- if (is.na(st$wcss)) {
    sprintf("%d participants, k = %d, centres drawn at random", data$n, data$k)
  } else {
    sprintf("%d participants, k = %d | WCSS %.3f | %s changed cluster this pass",
            data$n, data$k, st$wcss, st$moved)
  }
  new_view(layers, x_label = data$x_label, y_label = data$y_label,
           subtitle = sub)
}
