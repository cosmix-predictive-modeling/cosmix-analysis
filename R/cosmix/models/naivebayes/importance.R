#' Extract variable importance from a fitted Naive Bayes model.
#'
#' Returns a data frame of feature association scores used to rank predictors
#' during training: chi-squared statistics for factor columns and ANOVA
#' F-statistics for numeric columns. Features are sorted from most to least
#' important.
#'
#' @param model A `"cosmix_naivebayes"` object returned by [train()].
#'
#' @return A data frame with columns `feature` and `score`, sorted descending.
#'
#' @export
variable_importance <- function(model) {
  data.frame(
    feature = names(model$feature_scores),
    score   = unname(model$feature_scores),
    row.names = NULL
  )
}
