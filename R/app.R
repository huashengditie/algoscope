#' Launch the simulator
#'
#' Opens the course in a browser. Works from an installed package, and from a
#' checkout of the source tree when the working directory is the package root.
#'
#' @param ... Passed to [shiny::runApp()], e.g. `port` or `launch.browser`.
#' @return Invisibly, the result of [shiny::runApp()].
#' @examples
#' \dontrun{
#' algoscope_app()
#' }
#' @export
algoscope_app <- function(...) {
  if (!requireNamespace("shiny", quietly = TRUE)) {
    stop("shiny is required to run the interface: install.packages('shiny')",
         call. = FALSE)
  }
  app_dir <- system.file("app", package = "algoscope")
  if (!nzchar(app_dir) || !file.exists(file.path(app_dir, "app.R"))) {
    app_dir <- file.path("inst", "app")
  }
  if (!file.exists(file.path(app_dir, "app.R"))) {
    stop("cannot find the app directory; run from the package root or ",
         "install the package first", call. = FALSE)
  }
  invisible(shiny::runApp(app_dir, ...))
}
