# ---------------------------------------------------------------------------
# The demonstration cohorts.
#
# Both are real, publicly released data that ship inside CRAN packages, so a
# lesson never reaches the network and a reviewer can reproduce every frame
# offline. The third input -- a care-home contact network -- is simulated, and
# is labelled as such everywhere it appears: no comparable contact network is
# publicly available at this granularity.
# ---------------------------------------------------------------------------

.cohort_cache <- new.env(parent = emptyenv())

#' Pull a lazy-loaded dataset out of an installed package
#'
#' Package data is not an object in the package namespace, so it is fetched
#' into a private environment rather than attached to the search path.
#' @noRd
load_dataset <- function(name, package) {
  e <- new.env(parent = emptyenv())
  utils::data(list = name, package = package, envir = e)
  get(name, envir = e, inherits = FALSE)
}

cached <- function(key, expr) {
  if (!exists(key, envir = .cohort_cache, inherits = FALSE)) {
    assign(key, expr, envir = .cohort_cache)
  }
  get(key, envir = .cohort_cache, inherits = FALSE)
}

#' Older adults in NHANES 2011-2012
#'
#' The National Health and Nutrition Examination Survey is the continuous
#' survey of the civilian non-institutionalised United States population run by
#' the National Center for Health Statistics. This reads the copy distributed in
#' the CRAN `NHANES` package and restricts it to participants aged `min_age`
#' and over.
#'
#' Two properties of that copy matter for interpretation and are carried on the
#' returned object as attributes:
#' \itemize{
#'   \item the package's `NHANES` table has been resampled from `NHANESraw` so
#'     that it may be treated as a simple random sample; survey design weights
#'     are therefore \emph{not} applied here, and the estimates in these lessons
#'     are illustrative rather than nationally representative;
#'   \item age is top-coded at 80 years, so the oldest participants are
#'     indistinguishable above that bound.
#' }
#'
#' Hypertension follows the 2017 ACC/AHA threshold (systolic >= 130 mmHg or
#' diastolic >= 80 mmHg), computed from the averaged readings.
#'
#' @param min_age Lower age bound, inclusive. Default 60.
#' @param survey Survey cycle, "2011_12" or "2009_10".
#' @param vars Analysis variables required complete.
#' @return A data frame of complete cases on `vars`, with provenance attributes.
#' @export
cohort_nhanes <- function(min_age = 60,
                          survey = c("2011_12", "2009_10"),
                          vars = c("Age", "Gender", "BMI", "BPSysAve",
                                   "BPDiaAve", "TotChol", "Diabetes")) {
  survey <- match.arg(survey)
  key <- paste0("nhanes_", survey, "_", min_age, "_", paste(vars, collapse = "."))
  cached(key, {
    if (!requireNamespace("NHANES", quietly = TRUE)) {
      stop("The NHANES package is required: install.packages('NHANES')",
           call. = FALSE)
    }
    full <- load_dataset("NHANES", "NHANES")
    d <- full[!is.na(full$Age) & full$Age >= min_age &
                as.character(full$SurveyYr) == survey, , drop = FALSE]
    keep <- c(vars, intersect(c("PhysActive", "Smoke100", "HealthGen",
                                "SleepHrsNight", "Depressed", "DirectChol"),
                              names(d)))
    keep <- unique(keep[keep %in% names(d)])
    d <- d[stats::complete.cases(d[, vars, drop = FALSE]), keep, drop = FALSE]
    d$hypertension <- as.integer(d$BPSysAve >= 130 | d$BPDiaAve >= 80)
    if ("Diabetes" %in% names(d)) {
      d$diabetes <- as.integer(as.character(d$Diabetes) == "Yes")
    }
    rownames(d) <- NULL
    attr(d, "source") <- paste0(
      "NHANES ", sub("_", "-20", survey), ", participants aged ", min_age,
      "+ (CRAN NHANES package; resampled to a simple random sample, ",
      "age top-coded at 80)")
    attr(d, "citation") <- paste(
      "Centers for Disease Control and Prevention, National Center for Health",
      "Statistics. National Health and Nutrition Examination Survey.",
      "R package NHANES (Pruim et al.).")
    d
  })
}

#' The Mayo Clinic free light chain cohort, aged 65 and over
#'
#' A population-based study of residents of Olmsted County, Minnesota aged 50
#' and over, assayed for serum immunoglobulin free light chains and followed for
#' mortality. This restricts it to participants aged `min_age` and over and
#' returns follow-up in years with the death indicator, which is the shape the
#' Kaplan-Meier lesson consumes. The data ship with the `survival` package.
#'
#' @param min_age Lower age bound, inclusive. Default 65.
#' @param strata_by Grouping variable for stratified curves: "none", "sex",
#'   "flc_group" (tertile-style FLC categories) or "mgus".
#' @return A data frame with `time`, `event`, `age`, `sex`, `flc`, `strata`.
#' @export
cohort_flchain <- function(min_age = 65,
                           strata_by = c("none", "sex", "flc_group", "mgus")) {
  strata_by <- match.arg(strata_by)
  key <- paste0("flchain_", min_age, "_", strata_by)
  cached(key, {
    fl <- load_dataset("flchain", "survival")
    d <- fl[fl$age >= min_age & !is.na(fl$futime) & !is.na(fl$death), ,
            drop = FALSE]
    # A handful of participants have zero recorded follow-up; survfit treats
    # them as contributing no risk time, so they are dropped explicitly rather
    # than silently.
    d <- d[d$futime > 0, , drop = FALSE]
    out <- data.frame(
      time = d$futime / 365.25,
      event = as.integer(d$death),
      age = d$age,
      sex = factor(d$sex, levels = c("F", "M"), labels = c("Female", "Male")),
      flc = d$kappa + d$lambda,
      flc_grp = d$flc.grp,
      mgus = factor(ifelse(d$mgus == 1, "MGUS", "No MGUS")),
      stringsAsFactors = FALSE
    )
    out$flc_group <- factor(
      ifelse(out$flc_grp >= 9, "Top decile FLC",
             ifelse(out$flc_grp >= 7, "7th-9th group", "Groups 1-6")),
      levels = c("Groups 1-6", "7th-9th group", "Top decile FLC"))
    out$strata <- switch(strata_by,
                         none = factor(rep("All participants", nrow(out))),
                         sex = out$sex,
                         flc_group = out$flc_group,
                         mgus = out$mgus)
    rownames(out) <- NULL
    attr(out, "source") <- paste0(
      "Mayo Clinic free light chain study, Olmsted County residents aged ",
      min_age, "+ (survival::flchain); follow-up in years, all-cause mortality")
    attr(out, "citation") <- paste(
      "Dispenzieri A et al. Use of nonclonal serum immunoglobulin free light",
      "chains to predict overall survival in the general population.",
      "Mayo Clin Proc 2012;87:517-523. R package survival.")
    out
  })
}

#' A simulated care-home contact network
#'
#' Residents sit in shared rooms inside wards; staff move between wards. Edges
#' carry a contact rate: room-mates meet most, ward-mates less, and a member of
#' staff meets every resident on the wards they cover. The layout is a ring of
#' wards with staff in the centre, generated deterministically from `seed`.
#'
#' This network is simulated. It is shaped on published descriptions of
#' long-term care facility structure, but it is not measured contact data and
#' no estimate drawn from it describes a real facility.
#'
#' @param n_wards Number of wards.
#' @param rooms_per_ward Rooms in each ward.
#' @param beds_per_room Residents sharing each room.
#' @param n_staff Number of staff, spread across wards.
#' @param seed Seed controlling layout jitter and staff assignment.
#' @return A list with `nodes`, `edges` and `meta`.
#' @export
care_home_network <- function(n_wards = 3, rooms_per_ward = 4,
                              beds_per_room = 2, n_staff = 6, seed = 42) {
  rng <- local_rng(seed)
  on.exit(rng$restore(), add = TRUE)

  n_res <- n_wards * rooms_per_ward * beds_per_room
  nodes <- data.frame(
    id = character(0), label = character(0), role = character(0),
    ward = integer(0), room = integer(0), x = numeric(0), y = numeric(0),
    stringsAsFactors = FALSE)

  ward_angle <- seq(0, 2 * pi, length.out = n_wards + 1)[seq_len(n_wards)]
  k <- 0L
  for (w in seq_len(n_wards)) {
    cx <- 2.6 * cos(ward_angle[w])
    cy <- 2.6 * sin(ward_angle[w])
    for (r in seq_len(rooms_per_ward)) {
      ra <- 2 * pi * (r - 1) / rooms_per_ward + ward_angle[w]
      rx <- cx + 0.95 * cos(ra)
      ry <- cy + 0.95 * sin(ra)
      for (b in seq_len(beds_per_room)) {
        k <- k + 1L
        nodes <- rbind(nodes, data.frame(
          id = sprintf("R%02d", k), label = sprintf("R%02d", k),
          role = "resident", ward = w, room = (w - 1) * rooms_per_ward + r,
          x = rx + 0.26 * cos(2 * pi * b / beds_per_room),
          y = ry + 0.26 * sin(2 * pi * b / beds_per_room),
          stringsAsFactors = FALSE))
      }
    }
  }
  staff_ward <- rep_len(seq_len(n_wards), n_staff)
  for (s in seq_len(n_staff)) {
    sa <- 2 * pi * (s - 1) / n_staff
    nodes <- rbind(nodes, data.frame(
      id = sprintf("S%02d", s), label = sprintf("S%02d", s), role = "staff",
      ward = staff_ward[s], room = NA_integer_,
      x = 0.75 * cos(sa), y = 0.75 * sin(sa), stringsAsFactors = FALSE))
  }

  edges <- data.frame(a = character(0), b = character(0), w = numeric(0),
                      kind = character(0), stringsAsFactors = FALSE)
  add_edge <- function(a, b, w, kind) {
    data.frame(a = a, b = b, w = w, kind = kind, stringsAsFactors = FALSE)
  }
  res <- nodes[nodes$role == "resident", ]
  for (rm in unique(res$room)) {
    ids <- res$id[res$room == rm]
    if (length(ids) > 1) {
      cmb <- utils::combn(ids, 2)
      for (j in seq_len(ncol(cmb))) {
        edges <- rbind(edges, add_edge(cmb[1, j], cmb[2, j], 1.00, "room"))
      }
    }
  }
  for (w in unique(res$ward)) {
    ids <- res$id[res$ward == w]
    cmb <- utils::combn(ids, 2)
    for (j in seq_len(ncol(cmb))) {
      key <- paste(sort(c(cmb[1, j], cmb[2, j])), collapse = "|")
      have <- paste(pmin(edges$a, edges$b), pmax(edges$a, edges$b), sep = "|")
      if (!key %in% have) {
        edges <- rbind(edges, add_edge(cmb[1, j], cmb[2, j], 0.22, "ward"))
      }
    }
  }
  for (s in nodes$id[nodes$role == "staff"]) {
    w <- nodes$ward[nodes$id == s]
    for (r in res$id[res$ward == w]) {
      edges <- rbind(edges, add_edge(s, r, 0.45, "care"))
    }
  }
  staff_ids <- nodes$id[nodes$role == "staff"]
  if (length(staff_ids) > 1) {
    cmb <- utils::combn(staff_ids, 2)
    for (j in seq_len(ncol(cmb))) {
      edges <- rbind(edges, add_edge(cmb[1, j], cmb[2, j], 0.35, "staff"))
    }
  }
  rownames(nodes) <- NULL
  rownames(edges) <- NULL
  list(nodes = nodes, edges = edges,
       meta = list(n_residents = n_res, n_staff = n_staff, n_wards = n_wards,
                   simulated = TRUE,
                   source = paste0("Simulated care home: ", n_wards,
                                   " wards, ", n_res, " residents, ", n_staff,
                                   " staff (not measured contact data)")))
}

#' Run an expression under a fixed seed and restore the caller's RNG state
#'
#' Every lesson is reproducible from its seed control, and nothing a lesson does
#' disturbs the session's random stream.
#' @noRd
local_rng <- function(seed) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = globalenv()) else NULL
  set.seed(seed)
  list(restore = function() {
    if (had) {
      assign(".Random.seed", old, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  })
}
