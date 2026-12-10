# ---------------------------------------------------------------------------
# The stage. A lesson's `view()` returns drawing primitives, never a plot, and
# this is the only file that knows ggplot2 exists. Colours are resolved from
# the palette here and drawn with an identity scale, so layers never fight over
# a shared colour scale and the legend can be rendered as plain swatches beside
# the glass.
#
# Visual language follows the TypeScript original: a warm putty chassis, amber
# for what the algorithm is touching now, sage for what it has settled.
# ---------------------------------------------------------------------------

#' The state palette
#'
#' @return A named character vector mapping state labels to colours.
#' @export
stage_palette <- function() {
  c(
    # generic instrument states
    idle      = "#B9B1A3",
    muted     = "#D6CFC2",
    active    = "#C8761B",
    current   = "#C8761B",
    focus     = "#C8761B",
    settled   = "#5F7A61",
    ink       = "#2B2722",
    # decisions
    accept    = "#5F7A61",
    reject    = "#B4553F",
    proposal  = "#C8761B",
    # mixture components and clusters
    k1 = "#C8761B", k2 = "#5F7A61",
    c1 = "#C8761B", c2 = "#5F7A61", c3 = "#6E8CA0",
    c4 = "#9C5A7D", c5 = "#8A7B3F", c6 = "#B4553F",
    # outcome / risk
    event     = "#B4553F",
    censored  = "#8A8276",
    atrisk    = "#6E8CA0",
    # SEIR compartments
    S = "#A9A194", E = "#D9A441", I = "#B4553F", R = "#5F7A61", V = "#6E8CA0",
    # network roles
    resident  = "#2B2722",
    staff     = "#6E8CA0"
  )
}

#' Resolve state labels to colours, inventing stable colours for new labels
#' @noRd
resolve_colour <- function(state, fallback = "#8A8276") {
  pal <- stage_palette()
  state <- as.character(state)
  out <- unname(pal[state])
  unknown <- is.na(out) & !is.na(state)
  if (any(unknown)) {
    lv <- sort(unique(state[unknown]))
    ramp <- grDevices::colorRampPalette(
      c("#C8761B", "#5F7A61", "#6E8CA0", "#9C5A7D"))(max(length(lv), 2))
    out[unknown] <- ramp[match(state[unknown], lv)]
  }
  out[is.na(out)] <- fallback
  out
}

#' The instrument theme
#' @noRd
theme_algoscope <- function(base_size = 12) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      plot.background  = ggplot2::element_rect(fill = "#F4EFE6", colour = NA),
      panel.background = ggplot2::element_rect(fill = "#FBF8F2", colour = NA),
      panel.grid.major = ggplot2::element_line(colour = "#E3DCCE", linewidth = 0.3),
      panel.grid.minor = ggplot2::element_blank(),
      panel.border     = ggplot2::element_rect(fill = NA, colour = "#D6CFC2",
                                               linewidth = 0.8),
      axis.title = ggplot2::element_text(colour = "#5A5349", size = base_size - 1),
      axis.text  = ggplot2::element_text(colour = "#7A7267", size = base_size - 2,
                                         family = "mono"),
      plot.subtitle = ggplot2::element_text(colour = "#5A5349",
                                            size = base_size - 1),
      plot.title = ggplot2::element_text(colour = "#2B2722", size = base_size + 1),
      legend.position = "none",
      plot.margin = ggplot2::margin(10, 14, 8, 10)
    )
}

#' Draw a view
#'
#' Turns the drawing primitives returned by a lesson's `view()` into a plot.
#' Each layer carries a data frame with reserved column names (`x`, `y`, `xend`,
#' `yend`, `state`, `label`, `size`, `group`); anything else is ignored.
#'
#' @param view A view object produced by an algorithm's `view()` function.
#' @return A ggplot object.
#' @export
render_stage <- function(view) {
  p <- ggplot2::ggplot()
  for (ly in view$layers) {
    p <- add_layer(p, ly)
  }
  p <- p +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_fill_identity() +
    ggplot2::scale_linewidth_identity() +
    ggplot2::scale_alpha_identity() +
    ggplot2::scale_size_identity() +
    ggplot2::labs(x = view$x_label, y = view$y_label,
                  subtitle = view$subtitle) +
    theme_algoscope()
  if (!is.null(view$x_limits) || !is.null(view$y_limits)) {
    p <- p + ggplot2::coord_cartesian(xlim = view$x_limits,
                                      ylim = view$y_limits)
  }
  if (isTRUE(view$equal_axes)) p <- p + ggplot2::coord_equal()
  if (isTRUE(view$blank_axes)) {
    p <- p + ggplot2::theme(axis.text = ggplot2::element_blank(),
                            panel.grid = ggplot2::element_blank())
  }
  p
}

#' Prepare a layer's data: colour, size and alpha columns with defaults
#' @noRd
prep <- function(d, ly, default_colour = "#2B2722", default_size = 2,
                 default_alpha = 1) {
  if (is.null(d) || !nrow(d)) return(NULL)
  d$col <- if (!is.null(d$state)) resolve_colour(d$state, default_colour)
           else if (!is.null(ly$colour)) ly$colour
           else default_colour
  if (is.null(d$size)) d$size <- ly$size %||% default_size
  if (is.null(d$alpha)) d$alpha <- ly$alpha %||% default_alpha
  # Guaranteed so every aes() below can name it unconditionally.
  if (is.null(d$group)) d$group <- 1L
  d
}

# Columns are addressed by bare name inside aes(); declaring them here keeps
# R CMD check quiet without taking on an rlang dependency for `.data`.
utils::globalVariables(c("x", "y", "xend", "yend", "ymin", "ymax", "col",
                         "size", "alpha", "group", "label"))

#' @noRd
add_layer <- function(p, ly) {
  ty <- ly$type
  if (ty == "hline") {
    return(p + ggplot2::geom_hline(yintercept = ly$yintercept,
                                   colour = ly$colour %||% "#8A8276",
                                   linetype = ly$linetype %||% "dashed",
                                   linewidth = ly$linewidth %||% 0.5))
  }
  if (ty == "vline") {
    return(p + ggplot2::geom_vline(xintercept = ly$xintercept,
                                   colour = ly$colour %||% "#C8761B",
                                   linetype = ly$linetype %||% "dashed",
                                   linewidth = ly$linewidth %||% 0.5))
  }
  d <- prep(ly$data, ly)
  if (is.null(d)) return(p)
  # A line through a single point draws nothing and warns; the point itself is
  # always drawn by its own layer, so skip quietly.
  if (ty %in% c("path", "step", "ribbon") && nrow(d) < 2) return(p)

  switch(ty,
    points = p + ggplot2::geom_point(
      data = d,
      ggplot2::aes(x = x, y = y, colour = col, size = size, alpha = alpha),
      shape = ly$shape %||% 16, stroke = ly$stroke %||% 0.5),

    path = p + ggplot2::geom_path(
      data = d,
      ggplot2::aes(x = x, y = y, colour = col, alpha = alpha, group = group),
      linewidth = ly$linewidth %||% 0.8),

    step = p + ggplot2::geom_step(
      data = d,
      ggplot2::aes(x = x, y = y, colour = col, alpha = alpha, group = group),
      linewidth = ly$linewidth %||% 1.0, direction = ly$direction %||% "hv"),

    segment = p + ggplot2::geom_segment(
      data = d,
      ggplot2::aes(x = x, y = y, xend = xend, yend = yend, colour = col,
                   alpha = alpha, linewidth = size)),

    ribbon = p + ggplot2::geom_ribbon(
      data = d,
      ggplot2::aes(x = x, ymin = ymin, ymax = ymax, fill = col,
                   alpha = alpha, group = group),
      colour = NA),

    bar = p + ggplot2::geom_col(
      data = d,
      ggplot2::aes(x = x, y = y, fill = col, alpha = alpha),
      width = ly$width %||% 0.8),

    text = p + ggplot2::geom_text(
      data = d,
      ggplot2::aes(x = x, y = y, label = label, colour = col, size = size),
      family = ly$family %||% "mono", hjust = ly$hjust %||% 0.5,
      vjust = ly$vjust %||% 0.5, fontface = ly$fontface %||% "plain"),

    network = add_network(p, d, ly),

    p)
}

#' Nodes and edges on one pass
#' @noRd
add_network <- function(p, nodes, ly) {
  edges <- ly$edges
  if (!is.null(edges) && nrow(edges)) {
    edges <- prep(edges, ly, default_colour = "#D6CFC2")
    p <- p + ggplot2::geom_segment(
      data = edges,
      ggplot2::aes(x = x, y = y, xend = xend, yend = yend, colour = col,
                   alpha = alpha, linewidth = size))
  }
  p <- p + ggplot2::geom_point(
    data = nodes,
    ggplot2::aes(x = x, y = y, colour = col, size = size, alpha = alpha),
    shape = 16)
  if (!is.null(nodes$label) && isTRUE(ly$labels)) {
    p <- p + ggplot2::geom_text(
      data = nodes,
      ggplot2::aes(x = x, y = y, label = label),
      colour = "#2B2722", size = 2.1, vjust = -1.25, family = "mono")
  }
  p
}
