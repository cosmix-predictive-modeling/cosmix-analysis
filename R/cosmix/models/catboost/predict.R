#' Predict class labels for new observations.
#'
#' @param model  A CatBoost model returned by [train()].
#' @param pool   A CatBoost pool built with [make_pool()].
#' @param y      The true response vector for this split (used only to recover
#'   factor levels for the returned factor).
#'
#' @return A factor of predicted class labels with levels matching `y`.
#'
#' @export
predict_catboost <- function(model, pool, y) {
  box::use(catboost[catboost.predict])
  pred <- catboost.predict(model, pool, prediction_type = "Class")
  factor(pred, levels = levels(as.factor(y)))
}


#' Class-probability matrix [N x classes] with class-label column names.
#'
#' CatBoost probability columns follow the model's class order, which matches
#' the factor levels of `y`.
#'
#' @export
predict_proba_catboost <- function(model, pool, y) {
  box::use(catboost[catboost.predict])
  probs <- as.matrix(catboost.predict(model, pool, prediction_type = "Probability"))
  colnames(probs) <- levels(as.factor(y))
  probs
}
