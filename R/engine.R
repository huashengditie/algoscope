# ---------------------------------------------------------------------------
# Shared frame reconstruction for every lesson. Replays steps[1..index] onto
# the algorithm's initial state, so each algorithm only has to supply `trace`.
#
# Persistent fields (parameter values, assignments, compartment states) are
# carried in `patch` and survive until something overwrites them. Transient
# highlighting lives in `mark` and belongs to the current step only -- which is
# exactly the distinction that makes scrubbing backwards give the same picture
# as stepping backwards.
# ---------------------------------------------------------------------------

apply_patch <- function(state, patch) {
  # `state[nm] <- patch[nm]` rather than `modifyList`, so a field can be
  # patched to NULL (meaning "clear this overlay") instead of being dropped.
  for (nm in names(patch)) state[nm] <- patch[nm]
  state
}

# Counters come in two kinds. A "count" accumulates the increments carried by
# each step (events seen, iterations taken, proposals accepted). A "state"
# readout is not a count at all -- a log-likelihood, a deviance, an acceptance
# rate -- and is read from the folded state at the playhead. Declaring which is
# which in the stat definition keeps both kinds on the same rail.
stat_source <- function(sd) sd$source %||% "count"

count_keys <- function(algo) {
  keys <- vapply(algo$stats, function(s) s$key, character(1))
  keys[vapply(algo$stats, stat_source, character(1)) == "count"]
}

state_keys <- function(algo) {
  keys <- vapply(algo$stats, function(s) s$key, character(1))
  keys[vapply(algo$stats, stat_source, character(1)) == "state"]
}

zero_stats <- function(algo) {
  keys <- count_keys(algo)
  stats <- as.list(rep(0, length(keys)))
  names(stats) <- keys
  stats
}

#' Replay a trace into a drawable frame
#'
#' @param algo An algorithm from [new_algorithm()].
#' @param data Prepared data, i.e. `algo$prepare(input)`.
#' @param input The control values used to prepare `data`.
#' @param steps The trace, i.e. `algo$trace(data, input)`.
#' @param index Playhead position; 0 is the initial frame, before any step.
#' @return A frame: a list with `state`, `mark`, `stats`, `caption`, `line`,
#'   `action` and `index`.
#' @export
frame_at <- function(algo, data, input, steps, index) {
  index <- max(0L, min(as.integer(index), length(steps)))
  state <- algo$initial_state(data, input)
  stats <- zero_stats(algo)
  mark <- list()
  caption <- "Initial state, before the first update."
  line <- NA_integer_
  action <- "init"

  if (index >= 1L) {
    for (k in seq_len(index)) {
      step <- steps[[k]]
      state <- apply_patch(state, step$patch)
      for (nm in names(step$stats)) {
        stats[[nm]] <- (stats[[nm]] %||% 0) + step$stats[[nm]]
      }
      if (k == index) {
        mark <- step$mark
        caption <- step$note
        line <- step$line
        action <- step$type
      }
    }
  }

  list(index = index, state = state, mark = mark, stats = stats,
       caption = caption, line = line, action = action,
       n_steps = length(steps))
}

#' Run a lesson end to end
#'
#' Prepares the data, generates the trace once, and derives the telemetry rows.
#' Frames are not materialised: [frame_at()] reconstructs any one of them in a
#' single pass, which keeps memory flat however long the trace runs.
#'
#' @param algo An algorithm from [new_algorithm()].
#' @param input Named list of control values; defaults are filled in from
#'   `algo$controls`.
#' @return A list with `algo`, `input`, `data`, `steps` and `derived`.
#' @export
build_trace <- function(algo, input = list()) {
  input <- fill_defaults(algo, input)
  data <- algo$prepare(input)
  steps <- algo$trace(data, input)
  stopifnot(is.list(steps))
  derived <- derive_steps(algo, steps)
  list(algo = algo, input = input, data = data, steps = steps,
       derived = derived, n_steps = length(steps))
}

#' Fill unset controls with their declared defaults
#' @noRd
fill_defaults <- function(algo, input = list()) {
  for (ctl in algo$controls) {
    if (is.null(input[[ctl$key]])) input[[ctl$key]] <- ctl$value
  }
  input
}

#' Convenience: the view for one playhead position
#' @noRd
view_at <- function(run, index) {
  fr <- frame_at(run$algo, run$data, run$input, run$steps, index)
  list(frame = fr, view = run$algo$view(fr, run$data, run$input))
}
