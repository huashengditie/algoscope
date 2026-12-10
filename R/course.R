# ---------------------------------------------------------------------------
# A course, not a catalog. The sidebar is a read of this structure rather than
# a hand-maintained list, so adding a lesson in one place puts it in the
# navigation, the previous/next keys and the test suite at once.
#
# Every lesson is a function call, not a top-level object, so the order in
# which R sources the package files never matters.
# ---------------------------------------------------------------------------

#' The lessons, in teaching order
#'
#' @return A named list of algorithm objects, keyed by slug.
#' @export
algo_catalog <- function() {
  lessons <- list(
    em_mixture(),
    irls_logistic(),
    kmeans_profiles(),
    kaplan_meier(),
    metropolis_hastings(),
    seir_care_home()
  )
  names(lessons) <- vapply(lessons, function(a) a$slug, character(1))
  lessons
}

#' The course as chapters of lessons
#'
#' @return A list of chapters, each with `title` and a list of lesson stubs.
#' @export
course_chapters <- function() {
  cat_ <- algo_catalog()
  titles <- unique(vapply(cat_, function(a) a$chapter, character(1)))
  lapply(titles, function(ti) {
    members <- Filter(function(a) a$chapter == ti, cat_)
    list(title = ti,
         lessons = lapply(unname(members), function(a) {
           list(slug = a$slug, name = a$name, question = a$question)
         }))
  })
}

#' Look up one lesson
#'
#' @param slug Lesson identifier.
#' @return The algorithm object.
#' @export
lesson_at <- function(slug) {
  cat_ <- algo_catalog()
  if (!slug %in% names(cat_)) {
    stop("no lesson with slug '", slug, "'; have: ",
         paste(names(cat_), collapse = ", "), call. = FALSE)
  }
  cat_[[slug]]
}

#' The lessons either side of this one
#'
#' @param slug Lesson identifier.
#' @return A list with `prev` and `nxt`, each a slug or NULL at the ends.
#' @export
lesson_neighbours <- function(slug) {
  slugs <- names(algo_catalog())
  i <- match(slug, slugs)
  if (is.na(i)) stop("no lesson with slug '", slug, "'", call. = FALSE)
  list(prev = if (i > 1) slugs[i - 1] else NULL,
       nxt  = if (i < length(slugs)) slugs[i + 1] else NULL,
       position = i, total = length(slugs))
}

#' Default control values for a lesson
#' @noRd
default_input <- function(algo) fill_defaults(algo, list())
