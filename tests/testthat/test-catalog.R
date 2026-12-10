# Every lesson has to satisfy the same contract, because the interface plays
# all of them through the same code path. These run over the whole catalog, so
# a new lesson is covered the moment it is added to it.

test_that("the catalog is well formed and navigable", {
  cat_ <- algo_catalog()
  expect_gte(length(cat_), 6)
  expect_equal(names(cat_),
               unname(vapply(cat_, function(a) a$slug, character(1))))
  expect_false(anyDuplicated(names(cat_)) > 0)

  chapters <- course_chapters()
  n_lessons <- sum(vapply(chapters, function(ch) length(ch$lessons), integer(1)))
  expect_equal(n_lessons, length(cat_))

  first <- lesson_neighbours(names(cat_)[1])
  last <- lesson_neighbours(names(cat_)[length(cat_)])
  expect_null(first$prev)
  expect_null(last$nxt)
  expect_equal(first$nxt, names(cat_)[2])
  expect_error(lesson_at("no-such-lesson"))
})

test_that("every lesson declares what the interface needs", {
  for (a in algo_catalog()) {
    info <- a$slug
    expect_true(nzchar(a$name), info = info)
    expect_true(nzchar(a$question), info = info)
    expect_true(nzchar(a$blurb), info = info)
    expect_true(nzchar(a$source_note), info = info)
    expect_true(a$stage %in% c("data", "network"), info = info)
    expect_true(length(a$pseudocode) > 0, info = info)
    expect_true(length(a$stats) > 0, info = info)
    for (ctl in a$controls) {
      expect_true(!is.null(ctl$value), info = paste(info, ctl$key))
      expect_true(ctl$type %in% c("slider", "select"), info = info)
    }
  }
})

test_that("every lesson produces a trace whose steps obey the contract", {
  for (a in algo_catalog()) {
    r <- build_trace(a)
    info <- a$slug
    expect_gt(r$n_steps, 0)
    keys <- vapply(a$stats, function(s) s$key, character(1))
    for (s in r$steps) {
      expect_s3_class(s, "algoscope_step")
      expect_true(nzchar(s$note), info = info)
      # A step may only point at a line that exists, and may only increment a
      # counter the rail knows how to display.
      if (!is.na(s$line)) {
        expect_true(s$line >= 1 && s$line <= length(a$pseudocode),
                    info = paste(info, s$type))
      }
      expect_true(all(names(s$stats) %in% keys), info = paste(info, s$type))
    }
  }
})

test_that("every lesson renders at the ends and in the middle of its trace", {
  for (a in algo_catalog()) {
    r <- build_trace(a)
    for (i in unique(c(0L, 1L, as.integer(r$n_steps %/% 2), r$n_steps))) {
      fr <- frame_at(a, r$data, r$input, r$steps, i)
      v <- a$view(fr, r$data, r$input)
      expect_true(length(v$layers) > 0, info = paste(a$slug, i))
      expect_silent(ggplot2::ggplot_build(render_stage(v)))
    }
  }
})

test_that("the rail can be built for every lesson at every kind of step", {
  for (a in algo_catalog()) {
    r <- build_trace(a)
    fr <- frame_at(a, r$data, r$input, r$steps, r$n_steps)
    ro <- stat_readouts(a, fr)
    expect_length(ro, length(a$stats))
    expect_true(all(vapply(ro, function(x) is.character(x$value), logical(1))))
    pc <- pseudocode_rows(a, fr)
    expect_length(pc, length(a$pseudocode))
    tb <- trace_table(a, r$derived)
    expect_equal(nrow(tb), r$n_steps)
  }
})

test_that("a trace is reproducible from its controls", {
  a <- lesson_at("kmeans-profiles")
  r1 <- build_trace(a, list(seed = 12, n = 200, k = 3))
  r2 <- build_trace(a, list(seed = 12, n = 200, k = 3))
  expect_equal(r1$n_steps, r2$n_steps)
  f1 <- frame_at(a, r1$data, r1$input, r1$steps, r1$n_steps)
  f2 <- frame_at(a, r2$data, r2$input, r2$steps, r2$n_steps)
  expect_equal(f1$state$centres, f2$state$centres)
})

test_that("building a trace leaves the session's random stream alone", {
  set.seed(99); before <- stats::runif(3)
  set.seed(99)
  invisible(build_trace(lesson_at("seir-care-home")))
  after <- stats::runif(3)
  expect_equal(before, after)
})
