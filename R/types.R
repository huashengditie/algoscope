# ---------------------------------------------------------------------------
# The whole simulator rests on one idea: instrument, don't animate.
#
# An algorithm runs once and emits a flat list of steps (a *trace*). A frame is
# then a pure function of (prepared data, steps[1..k]) -- which is what makes
# play / pause / rewind / scrub fall out for free, and what lets a change of
# cohort, sample size or seed produce a new, correct visualisation: the trace
# simply regenerates.
#
#   input --> prepare() --> data --> trace() --> steps --> frame_at() --> frame
#                                                              |
#                                                    scrubber / transport
#
# Two families share that contract:
#   * data algorithms (EM, IRLS, k-means, Kaplan-Meier, Metropolis-Hastings)
#     draw observations, fitted curves and convergence paths;
#   * network algorithms (SEIR on a contact graph) draw nodes and edges.
# Each algorithm turns a frame into a view -- a list of drawing primitives --
# so the stage, rail and transport never need to know which lesson is playing.
# ---------------------------------------------------------------------------

`%||%` <- function(x, y) if (is.null(x)) y else x

#' One recorded event in a trace
#'
#' A step is a *delta*, not a snapshot. `patch` carries the persistent state it
#' changes (parameter values, cluster assignments, compartment states); `mark`
#' carries transient highlighting that belongs to this step alone and is drawn
#' only when the playhead is sitting on it; `stats` carries counter increments
#' for the telemetry rail.
#'
#' @param type Short machine-readable action, e.g. "e-step", "accept", "infect".
#' @param note Sentence shown as the frame caption.
#' @param line 1-based index into the algorithm's pseudocode.
#' @param patch Named list of persistent state fields to overwrite.
#' @param mark Named list of transient highlights (current index, active edge).
#' @param stats Named list of numeric increments, keyed by `StatDef$key`.
#' @param detail Short locator for the trace table, e.g. "iter 3" or "A to C".
#' @param summary Text for the trace-table row; defaults to `note`.
#' @return A step object (a plain list).
#' @export
new_step <- function(type, note = "", line = NA_integer_, patch = list(),
                     mark = list(), stats = list(), detail = NA_character_,
                     summary = NA_character_) {
  stopifnot(is.character(type), length(type) == 1L)
  stopifnot(is.list(patch), is.list(mark), is.list(stats))
  if (length(stats) && is.null(names(stats))) {
    stop("step `stats` must be a named list of increments", call. = FALSE)
  }
  structure(
    list(type = type, note = note, line = as.integer(line), patch = patch,
         mark = mark, stats = stats, detail = detail,
         summary = if (is.na(summary)) note else summary),
    class = "algoscope_step"
  )
}

#' Declare an algorithm lesson
#'
#' Every lesson supplies the same seven pieces, so the interface can play any of
#' them without special-casing. This is the R counterpart of the `Algorithm`
#' interface in the TypeScript original.
#'
#' @param slug URL-safe identifier, unique in the catalog.
#' @param name Display name.
#' @param chapter Chapter heading in the course sidebar.
#' @param blurb One-paragraph description of what the algorithm does.
#' @param question The public-health question this lesson answers.
#' @param stage Either "data" or "network"; selects the default axes treatment.
#' @param complexity List with `time` and `space` character entries.
#' @param pseudocode Character vector, one element per line.
#' @param stats List of `list(key=, label=, fmt=)` counter definitions.
#' @param legend List of `list(state=, label=)` entries keyed to the palette.
#' @param controls List of input-control specifications for the interface.
#' @param prepare `function(input)` turning control values into working data.
#' @param initial_state `function(data, input)` giving the state before step 1.
#' @param trace `function(data, input)` returning a list of steps.
#' @param view `function(frame, data, input)` returning drawing primitives.
#' @param source_note Provenance line shown under the stage.
#' @return An algorithm object (a plain list).
#' @export
new_algorithm <- function(slug, name, chapter, blurb, question,
                          stage = c("data", "network"), complexity,
                          pseudocode, stats, legend, controls = list(),
                          prepare, initial_state, trace, view,
                          source_note = "") {
  stage <- match.arg(stage)
  stopifnot(is.function(prepare), is.function(trace),
            is.function(initial_state), is.function(view))
  stopifnot(is.character(pseudocode), length(pseudocode) > 0L)
  keys <- vapply(stats, function(s) s$key, character(1))
  if (anyDuplicated(keys)) stop("duplicate stat keys in ", slug, call. = FALSE)
  structure(
    list(slug = slug, name = name, chapter = chapter, blurb = blurb,
         question = question, stage = stage, complexity = complexity,
         pseudocode = pseudocode, stats = stats, legend = legend,
         controls = controls, prepare = prepare,
         initial_state = initial_state, trace = trace, view = view,
         source_note = source_note),
    class = "algoscope_algorithm"
  )
}

#' @export
print.algoscope_algorithm <- function(x, ...) {
  cat("<algoscope lesson>", x$name, "\n")
  cat("  chapter    :", x$chapter, "\n")
  cat("  stage      :", x$stage, "\n")
  cat("  complexity :", x$complexity$time, "time,", x$complexity$space, "space\n")
  cat("  controls   :", paste(vapply(x$controls, function(c) c$key, ""),
                              collapse = ", "), "\n")
  invisible(x)
}

# ----------------------------------------------------------------- primitives
#
# A view is a list of layers. Each layer is a plain list with a `type` and a
# data frame using reserved column names (x, y, xend, yend, label, state,
# size, group). `render_stage()` is the only code that knows how to draw them,
# which keeps every lesson's `view()` free of plotting dependencies.

lyr <- function(type, data = NULL, ...) {
  c(list(type = type, data = data), list(...))
}

lyr_points  <- function(data, ...) lyr("points", data, ...)
lyr_path    <- function(data, ...) lyr("path", data, ...)
lyr_step    <- function(data, ...) lyr("step", data, ...)
lyr_segment <- function(data, ...) lyr("segment", data, ...)
lyr_ribbon  <- function(data, ...) lyr("ribbon", data, ...)
lyr_bar     <- function(data, ...) lyr("bar", data, ...)
lyr_text    <- function(data, ...) lyr("text", data, ...)
lyr_hline   <- function(yintercept, ...) lyr("hline", NULL, yintercept = yintercept, ...)
lyr_vline   <- function(xintercept, ...) lyr("vline", NULL, xintercept = xintercept, ...)
lyr_network <- function(nodes, edges, ...) lyr("network", nodes, edges = edges, ...)

new_view <- function(layers, x_label = "", y_label = "", x_limits = NULL,
                     y_limits = NULL, subtitle = "", facet = NULL) {
  list(layers = Filter(Negate(is.null), layers), x_label = x_label,
       y_label = y_label, x_limits = x_limits, y_limits = y_limits,
       subtitle = subtitle, facet = facet)
}
