# The engine is the claim the whole project rests on: a frame is a pure
# function of (data, steps[1..k]). If that holds, scrubbing and stepping can
# never disagree, and no playback bug can exist in the interface.

toy <- function() {
  new_algorithm(
    slug = "toy", name = "Toy", chapter = "Test", blurb = "", question = "",
    stage = "data", complexity = list(time = "O(1)", space = "O(1)"),
    pseudocode = c("a", "b"),
    stats = list(list(key = "hits", label = "Hits", fmt = "%d"),
                 list(key = "level", label = "Level", fmt = "%.1f",
                      source = "state")),
    legend = list(list(state = "idle", label = "idle")),
    controls = list(list(key = "n", label = "N", type = "slider",
                         min = 1, max = 10, value = 4, step = 1)),
    prepare = function(input) list(n = input$n),
    initial_state = function(data, input) list(level = 0, tag = "start"),
    trace = function(data, input) {
      lapply(seq_len(data$n), function(i) {
        new_step(type = "tick", note = paste("tick", i), line = 1L,
                 patch = list(level = i, tag = paste0("t", i)),
                 mark = list(now = i), stats = list(hits = 1),
                 detail = paste0("[", i, "]"))
      })
    },
    view = function(frame, data, input) {
      new_view(list(lyr_points(data.frame(x = 1, y = frame$state$level,
                                          state = "idle"))))
    })
}

test_that("the initial frame is the state before any step", {
  r <- build_trace(toy())
  f0 <- frame_at(r$algo, r$data, r$input, r$steps, 0)
  expect_equal(f0$state$level, 0)
  expect_equal(f0$action, "init")
  expect_equal(f0$stats$hits, 0)
  expect_length(f0$mark, 0)
})

test_that("scrubbing to a step gives the same frame as stepping to it", {
  r <- build_trace(toy(), list(n = 9))
  for (k in c(1, 4, 7, 9)) {
    direct <- frame_at(r$algo, r$data, r$input, r$steps, k)
    # "Stepping" in this engine is simply asking for each index in turn; the
    # point is that the k-th answer does not depend on how you arrived.
    walked <- NULL
    for (i in 0:k) walked <- frame_at(r$algo, r$data, r$input, r$steps, i)
    expect_identical(direct, walked)
  }
})

test_that("persistent patches accumulate and transient marks do not", {
  r <- build_trace(toy(), list(n = 5))
  f3 <- frame_at(r$algo, r$data, r$input, r$steps, 3)
  expect_equal(f3$state$level, 3)
  expect_equal(f3$state$tag, "t3")
  expect_equal(f3$mark$now, 3)      # only the current step's mark
  expect_equal(f3$stats$hits, 3)    # counters accumulate
})

test_that("the playhead is clamped to the trace", {
  r <- build_trace(toy(), list(n = 3))
  expect_equal(frame_at(r$algo, r$data, r$input, r$steps, -5)$index, 0)
  expect_equal(frame_at(r$algo, r$data, r$input, r$steps, 99)$index, 3)
})

test_that("derived telemetry carries running counts and state readouts", {
  r <- build_trace(toy(), list(n = 6))
  d <- derive_steps(r$algo, r$steps)
  expect_length(d, 6)
  expect_equal(vapply(d, function(x) x$stats$hits, numeric(1)), 1:6)
  expect_equal(d[[4]]$stats$level, 4)   # state readout, carried from the patch
  tb <- trace_table(r$algo, d)
  expect_equal(nrow(tb), 6)
  expect_true(all(c("Step", "Action", "Hits", "Level") %in% names(tb)))
})

test_that("unset controls fall back to their declared defaults", {
  r <- build_trace(toy())
  expect_equal(r$input$n, 4)
  expect_equal(r$n_steps, 4)
})

test_that("a patch can clear a field rather than dropping it", {
  st <- list(a = 1, b = 2)
  out <- algoscope:::apply_patch(st, list(b = NULL))
  expect_true("b" %in% names(out))
  expect_null(out$b)
})
