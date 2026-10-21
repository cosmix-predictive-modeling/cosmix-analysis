#' Generate a synthetic (feature-permuted) copy of a dataset.
#'
#' Used for permutation importance: shuffling a feature breaks its
#' association with the response while keeping its marginal distribution
#' intact, so the drop in model accuracy measures how much the model relies
#' on it.
#'
#' Some features are coarser encodings of the same underlying variable
#' (e.g. `pesticide_tmoa_group` aggregates `pesticide_tmoa`). When permuting
#' a feature, all features *nested within it* (i.e. less granular) are
#' permuted with the *same* row permutation, so their mutual consistency is
#' preserved — shuffling `pesticide` also shuffles its TMOA / TMOA group /
#' type columns with the same index vector. More granular features (e.g.
#' `pesticide` when permuting `pesticide_tmoa`) are left untouched, because
#' a coarser value is not determined by a finer one alone.
#'
#' @param data A data frame (e.g. the prepared test set).
#' @param feature Name of the column to permute.
#' @param seed Optional integer seed for reproducibility.
#'
#' @return A copy of `data` with `feature` (and its nested features, if any)
#'   permuted across rows.
#'
#' @export
nested_within <- list(
  pesticide            = c("pesticide_tmoa", "pesticide_tmoa_group", "pesticide_type"),
  pesticide_tmoa       = c("pesticide_tmoa_group", "pesticide_type"),
  pesticide_tmoa_group = "pesticide_type",
  endpoint             = "endpoint_group"
)

#' @export
permute_feature <- function(data, feature, seed = NULL) {
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1L)

  withr::with_seed(seed, {
    idx <- sample(nrow(data))
    cols <- c(feature, intersect(nested_within[[feature]], names(data)))
    out <- data
    out[cols] <- data[idx, cols, drop = FALSE]
    out
  })
}
