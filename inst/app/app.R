# ---------------------------------------------------------------------------
# The interface. It owns exactly one piece of state that matters -- the
# playhead index -- and everything on screen is a pure function of it. Play,
# pause, step and scrub all just move that integer, which is why none of them
# needed any animation code to be written.
# ---------------------------------------------------------------------------

library(shiny)

# Works both from an installed package and from a checkout of the source tree.
if (requireNamespace("algoscope", quietly = TRUE)) {
  library(algoscope)
} else {
  src <- normalizePath(file.path("..", "..", "R"), mustWork = FALSE)
  if (!dir.exists(src)) src <- normalizePath(file.path("R"), mustWork = FALSE)
  for (f in list.files(src, pattern = "[.]R$", full.names = TRUE)) source(f)
  library(ggplot2); library(survival)
}

`%or%` <- function(x, y) if (is.null(x)) y else x

KEY_JS <- "
document.addEventListener('keydown', function(e) {
  var tag = document.activeElement ? document.activeElement.tagName : '';
  if (tag === 'INPUT' || tag === 'TEXTAREA' || tag === 'SELECT') return;
  if (e.code === 'Space')      { e.preventDefault(); Shiny.setInputValue('key_space', Math.random()); }
  if (e.code === 'ArrowRight') { e.preventDefault(); Shiny.setInputValue('key_right', Math.random()); }
  if (e.code === 'ArrowLeft')  { e.preventDefault(); Shiny.setInputValue('key_left',  Math.random()); }
});
"

# ----------------------------------------------------------------------- ui

ui <- fluidPage(
  tags$head(
    tags$link(rel = "stylesheet", href = "styles.css"),
    tags$script(HTML(KEY_JS)),
    tags$title("algoscope")
  ),
  div(class = "chassis",
    div(class = "topbar",
        span(class = "brand", "algoscope"),
        span(class = "brand-sub",
             "biostatistical algorithms, one update at a time"),
        span(class = "chip", textOutput("chapter_chip", inline = TRUE))),
    div(class = "layout",
      div(class = "sidebar",
          div(class = "rail-head", "COURSE"),
          uiOutput("course"),
          div(class = "rail-head", "INPUT"),
          uiOutput("controls")),
      div(class = "main",
          uiOutput("lesson_head"),
          div(class = "glass", plotOutput("stage", height = "430px")),
          div(class = "caption", textOutput("caption")),
          div(class = "transport",
              actionButton("prev_step", "<", class = "key"),
              actionButton("play", "PLAY", class = "key key-play"),
              actionButton("next_step", ">", class = "key"),
              div(class = "scrub",
                  sliderInput("idx", NULL, min = 0, max = 1, value = 0,
                              step = 1, width = "100%", ticks = FALSE)),
              div(class = "speed",
                  selectInput("speed", NULL,
                              choices = c("slow" = 700, "normal" = 320,
                                          "fast" = 130),
                              selected = 320, width = "92px"))),
          div(class = "hint",
              "space plays and pauses, left and right arrows step")),
      div(class = "rail",
          div(class = "rail-head", "TELEMETRY"),
          uiOutput("stats"),
          div(class = "rail-head", "PSEUDOCODE"),
          uiOutput("pseudocode"),
          div(class = "rail-head", "LEGEND"),
          uiOutput("legend"),
          div(class = "rail-head", "STEP TRACE"),
          div(class = "trace-wrap", DT::DTOutput("trace")),
          div(class = "rail-head", "SOURCE"),
          div(class = "source-note", textOutput("source"))))
  )
)

# ------------------------------------------------------------------- server

server <- function(input, output, session) {
  catalog <- algo_catalog()
  rv <- reactiveValues(slug = names(catalog)[1], index = 0L, playing = FALSE,
                       done = character(0))

  algo <- reactive(lesson_at(rv$slug))

  # Control values, falling back to each lesson's declared defaults while the
  # inputs for a newly selected lesson have not been rendered yet.
  control_input <- reactive({
    a <- algo()
    out <- list()
    for (ctl in a$controls) {
      v <- input[[paste0("ctl_", ctl$key)]]
      out[[ctl$key]] <- if (is.null(v)) ctl$value else v
    }
    out
  })

  run <- reactive({
    withProgress(message = "running the algorithm", value = 0.5, {
      build_trace(algo(), control_input())
    })
  })

  # Changing lesson rewinds immediately, without waiting for the new trace.
  observeEvent(rv$slug, {
    rv$index <- 0L
    rv$playing <- FALSE
  }, ignoreInit = TRUE)

  # A new trace means a new playhead: back to the initial frame, paused.
  observeEvent(run(), {
    rv$index <- 0L
    rv$playing <- FALSE
    updateSliderInput(session, "idx", min = 0, max = run()$n_steps, value = 0)
  })

  frame <- reactive({
    r <- run()
    frame_at(r$algo, r$data, r$input, r$steps, rv$index)
  })

  # ---- playback ----------------------------------------------------------
  observe({
    if (!isTRUE(rv$playing)) return()
    invalidateLater(as.numeric(input$speed %or% 320), session)
    isolate({
      if (rv$index >= run()$n_steps) {
        rv$playing <- FALSE
        rv$done <- union(rv$done, rv$slug)
      } else {
        rv$index <- rv$index + 1L
      }
    })
  })

  step_by <- function(k) {
    n <- run()$n_steps
    rv$index <- max(0L, min(as.integer(rv$index + k), n))
    if (rv$index >= n) rv$done <- union(rv$done, rv$slug)
  }
  toggle <- function() {
    if (rv$index >= run()$n_steps) rv$index <- 0L
    rv$playing <- !isTRUE(rv$playing)
  }

  observeEvent(input$next_step, step_by(1L))
  observeEvent(input$prev_step, step_by(-1L))
  observeEvent(input$play, toggle())
  observeEvent(input$key_right, step_by(1L))
  observeEvent(input$key_left, step_by(-1L))
  observeEvent(input$key_space, toggle())

  observeEvent(input$idx, {
    if (!identical(as.integer(input$idx), as.integer(rv$index))) {
      rv$index <- as.integer(input$idx)
      rv$playing <- FALSE
    }
  })
  observeEvent(rv$index, {
    if (!identical(as.integer(input$idx), as.integer(rv$index))) {
      updateSliderInput(session, "idx", value = rv$index)
    }
  })

  observe({
    updateActionButton(session, "play",
                       label = if (isTRUE(rv$playing)) "PAUSE" else "PLAY")
  })

  # ---- course sidebar ----------------------------------------------------
  for (s in names(catalog)) local({
    ss <- s
    observeEvent(input[[paste0("lesson_", ss)]], {
      rv$slug <- ss
      rv$playing <- FALSE
    }, ignoreInit = TRUE)
  })

  output$course <- renderUI({
    chapters <- course_chapters()
    tagList(lapply(chapters, function(ch) {
      div(class = "chapter",
          div(class = "chapter-title", ch$title),
          lapply(ch$lessons, function(ls) {
            cls <- paste("lesson", if (ls$slug == rv$slug) "lesson-on" else "")
            div(class = cls,
                actionLink(paste0("lesson_", ls$slug), ls$name),
                span(class = "tick",
                     if (ls$slug %in% rv$done) "done" else ""),
                div(class = "lesson-q", ls$question))
          }))
    }))
  })

  output$controls <- renderUI({
    a <- algo()
    tagList(lapply(a$controls, function(ctl) {
      id <- paste0("ctl_", ctl$key)
      if (identical(ctl$type, "select")) {
        selectInput(id, ctl$label, choices = ctl$choices, selected = ctl$value)
      } else {
        sliderInput(id, ctl$label, min = ctl$min, max = ctl$max,
                    value = ctl$value, step = ctl$step, ticks = FALSE)
      }
    }))
  })

  # ---- header, stage, caption -------------------------------------------
  output$chapter_chip <- renderText({
    nb <- lesson_neighbours(rv$slug)
    sprintf("CH %02d/%02d - %s", nb$position, nb$total, toupper(algo()$name))
  })

  output$lesson_head <- renderUI({
    a <- algo()
    div(class = "lesson-head",
        h2(a$name),
        div(class = "question", a$question),
        div(class = "blurb", a$blurb),
        div(class = "complexity",
            sprintf("time %s  |  space %s", a$complexity$time,
                    a$complexity$space)))
  })

  output$stage <- renderPlot({
    r <- run()
    render_stage(r$algo$view(frame(), r$data, r$input))
  }, res = 104)

  output$caption <- renderText({
    fr <- frame()
    sprintf("[%d/%d] %s", fr$index, run()$n_steps, fr$caption)
  })

  output$source <- renderText(algo()$source_note)

  # ---- telemetry rail ----------------------------------------------------
  output$stats <- renderUI({
    a <- algo()
    rows <- stat_readouts(a, frame())
    div(class = "stats",
        lapply(rows, function(r) {
          div(class = "stat",
              div(class = "stat-label", r$label),
              div(class = "stat-value", r$value))
        }))
  })

  output$pseudocode <- renderUI({
    rows <- pseudocode_rows(algo(), frame())
    div(class = "code",
        lapply(rows, function(r) {
          div(class = paste("code-line", if (r$active) "code-on" else ""),
              span(class = "code-n", sprintf("%2d", r$n)),
              span(class = "code-t", r$text))
        }))
  })

  output$legend <- renderUI({
    a <- algo()
    r <- run()
    items <- if (is.function(a$legend)) a$legend(r$data, r$input) else a$legend
    pal <- stage_palette()
    div(class = "legend",
        lapply(items, function(it) {
          col <- unname(pal[it$state])
          if (is.na(col)) col <- "#8A8276"
          div(class = "legend-item",
              span(class = "swatch",
                   style = sprintf("background:%s", col)),
              span(it$label))
        }))
  })

  output$trace <- DT::renderDT({
    tb <- trace_table(algo(), run()$derived)
    DT::datatable(tb, rownames = FALSE, selection = "single",
                  options = list(pageLength = 8, dom = "tp", scrollX = TRUE,
                                 columnDefs = list(list(
                                   targets = "_all", className = "dt-left"))))
  })

  # Clicking a row in the trace jumps the playhead to that step.
  observeEvent(input$trace_rows_selected, {
    s <- input$trace_rows_selected
    if (length(s) == 1 && !is.na(s)) {
      rv$playing <- FALSE
      rv$index <- as.integer(s)
    }
  })
}

shinyApp(ui, server)
