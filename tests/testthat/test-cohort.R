test_that("the NHANES subset is what it claims to be", {
  skip_if_not_installed("NHANES")
  d <- cohort_nhanes(min_age = 60)
  expect_gt(nrow(d), 500)
  expect_true(all(d$Age >= 60))
  expect_false(any(is.na(d$BMI)))
  expect_false(any(is.na(d$BPSysAve)))
  # Hypertension follows the 2017 ACC/AHA threshold, not an ad hoc cut.
  expect_equal(d$hypertension,
               as.integer(d$BPSysAve >= 130 | d$BPDiaAve >= 80))
  expect_equal(d$diabetes, as.integer(as.character(d$Diabetes) == "Yes"))
  expect_true(grepl("NHANES", attr(d, "source")))
  expect_true(grepl("top-coded", attr(d, "source")))
})

test_that("raising the age floor shrinks the NHANES cohort", {
  skip_if_not_installed("NHANES")
  expect_lt(nrow(cohort_nhanes(min_age = 70)), nrow(cohort_nhanes(min_age = 60)))
  expect_true(all(cohort_nhanes(min_age = 70)$Age >= 70))
})

test_that("the flchain cohort is restricted, positive-time and labelled", {
  d <- cohort_flchain(min_age = 65)
  expect_true(all(d$age >= 65))
  expect_true(all(d$time > 0))
  expect_true(all(d$event %in% c(0L, 1L)))
  expect_gt(sum(d$event), 1000)
  expect_true(grepl("free light chain", attr(d, "source")))
})

test_that("stratification picks the requested variable", {
  expect_equal(levels(cohort_flchain(strata_by = "sex")$strata),
               c("Female", "Male"))
  expect_equal(levels(cohort_flchain(strata_by = "none")$strata),
               "All participants")
  expect_length(levels(cohort_flchain(strata_by = "flc_group")$strata), 3)
})

test_that("the care home is wired the way it is described", {
  g <- care_home_network(n_wards = 3, rooms_per_ward = 4, beds_per_room = 2,
                         n_staff = 6, seed = 42)
  expect_equal(sum(g$nodes$role == "resident"), 24)
  expect_equal(sum(g$nodes$role == "staff"), 6)
  expect_equal(nrow(g$nodes), 30)
  expect_true(all(c("room", "ward", "care", "staff") %in% g$edges$kind))
  # Contact weight is ordered: room-mates above ward-mates.
  expect_gt(min(g$edges$w[g$edges$kind == "room"]),
            max(g$edges$w[g$edges$kind == "ward"]))
  # No self-loops, no duplicated pairs.
  expect_false(any(g$edges$a == g$edges$b))
  key <- paste(pmin(g$edges$a, g$edges$b), pmax(g$edges$a, g$edges$b))
  expect_false(anyDuplicated(key) > 0)
  expect_true(g$meta$simulated)
  expect_true(grepl("Simulated", g$meta$source))
})

test_that("the same seed gives the same care home", {
  expect_equal(care_home_network(seed = 7)$nodes,
               care_home_network(seed = 7)$nodes)
})

test_that("generating a network leaves the session's random stream alone", {
  set.seed(123); a <- stats::runif(5)
  set.seed(123); invisible(care_home_network(seed = 55)); b <- stats::runif(5)
  expect_equal(a, b)
})
