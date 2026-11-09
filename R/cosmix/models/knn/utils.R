#' Coerce character columns to factor for correct gower distance computation.
#'
#' The {gower} package treats raw `character` columns as incomparable and
#' returns distance 1 for every pair.  Converting to `factor` restores the
#' expected 0/1 categorical behaviour.
#'
#' @param df A data frame.
#' @return The same data frame with every `character` column converted to factor.
#'
#' @export
chars_to_factors <- function(df) {
  df[] <- lapply(df, function(x) if (is.character(x)) as.factor(x) else x)
  df
}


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
  term_lbls <- attr(stats::terms(formula, data = data), "term.labels")
  valid     <- intersect(term_lbls, names(data))
  dropped   <- setdiff(term_lbls, valid)
  if (length(dropped) > 0L)
    warning("knn_gower: column(s) not found in data, ignoring: ",
            paste(dropped, collapse = ", "))
  valid
}
