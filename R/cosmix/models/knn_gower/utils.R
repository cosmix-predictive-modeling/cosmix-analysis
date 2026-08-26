#' Extract feature column names from a formula.
#'
#' Only main-effect terms that exist as columns in `data` are returned.
#' Interaction terms are silently dropped — each predictor gets its own scalar
#' Gower weight, so interactions have no natural representation here.
#'
#' @param data    A data frame.
#' @param formula A one-sided formula, e.g. `~ hu_log + endpoint`.
#'
#' @return A character vector of valid feature column names.
#'
#' @export
gower_feature_names <- function(data, formula) {
  term_lbls <- attr(stats::terms(formula), "term.labels")
  valid     <- intersect(term_lbls, names(data))
  dropped   <- setdiff(term_lbls, valid)
  if (length(dropped) > 0L)
    warning("knn_gower: column(s) not found in data, ignoring: ",
            paste(dropped, collapse = ", "))
  valid
}
