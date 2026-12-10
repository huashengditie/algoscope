# ---------------------------------------------------------------------------
# trace -> telemetry. The rail shows three things, all derived here and never
# recomputed by the interface: running counters at each step, which pseudocode
# line is live, and a scrollable table of every step taken.
# ---------------------------------------------------------------------------

#' Derive per-step telemetry from a trace
#'
#' Accumulates the counter increments carried by each step, so row `k` holds
#' the counters *after* step `k`. The result is the single source of truth for
#' the rail, the trace table and the tests.
#'
#' @param algo An algorithm from [new_algorithm()].
#' @param steps A trace.
#' @return A list of rows, each with `index`, `action`, `detail`, `summary`,
#'   `note`, `line` and `stats`.
#' @export
derive_steps <- function(algo, steps) {
  stats <- zero_stats(algo)
  skeys <- state_keys(algo)
  statev <- stats::setNames(vector("list", length(skeys)), skeys)
  out <- vector("list", length(steps))
  for (k in seq_along(steps)) {
    step <- steps[[k]]
    for (nm in names(step$stats)) {
      stats[[nm]] <- (stats[[nm]] %||% 0) + step$stats[[nm]]
    }
    # A state readout is whatever the most recent patch set it to, carried
    # forward until a later step changes it.
    for (nm in skeys) {
      if (nm %in% names(step$patch)) statev[[nm]] <- step$patch[[nm]]
    }
    out[[k]] <- list(index = k, action = step$type, detail = step$detail,
                     summary = step$summary, note = step$note,
                     line = step$line, stats = c(stats, statev))
  }
  out
}

#' Format the derived steps as a table
#'
#' @param algo An algorithm from [new_algorithm()].
#' @param derived Output of [derive_steps()].
#' @return A data frame with one row per step and one column per counter.
#' @export
trace_table <- function(algo, derived) {
  if (!length(derived)) {
    return(data.frame(Step = integer(), Action = character(),
                      Detail = character(), stringsAsFactors = FALSE))
  }
  base <- data.frame(
    Step   = vapply(derived, function(d) d$index, integer(1)),
    Action = vapply(derived, function(d) d$action, character(1)),
    Detail = vapply(derived, function(d) as.character(d$detail %||% NA), character(1)),
    Note   = vapply(derived, function(d) as.character(d$summary %||% ""), character(1)),
    stringsAsFactors = FALSE
  )
  for (sd in algo$stats) {
    vals <- vapply(derived, function(d) as.numeric(d$stats[[sd$key]] %||% NA_real_),
                   numeric(1))
    base[[sd$label]] <- format_stat(vals, sd$fmt %||% "%d")
  }
  base
}

#' Format a counter for display
#' @noRd
format_stat <- function(x, fmt = "%d") {
  if (identical(fmt, "%d")) return(formatC(x, format = "d", big.mark = ","))
  vapply(x, function(v) if (is.na(v)) "" else sprintf(fmt, v), character(1))
}

#' Counter readouts for the rail at one frame
#' @noRd
stat_readouts <- function(algo, frame) {
  lapply(algo$stats, function(sd) {
    raw <- if (stat_source(sd) == "state") frame$state[[sd$key]]
           else frame$stats[[sd$key]]
    list(key = sd$key, label = sd$label,
         value = format_stat(as.numeric(raw %||% NA_real_), sd$fmt %||% "%d"))
  })
}

#' Pseudocode with the live line flagged
#' @noRd
pseudocode_rows <- function(algo, frame) {
  lapply(seq_along(algo$pseudocode), function(i) {
    list(n = i, text = algo$pseudocode[i],
         active = !is.na(frame$line) && frame$line == i)
  })
}
