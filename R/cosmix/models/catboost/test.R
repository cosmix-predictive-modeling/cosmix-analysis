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


#' Classification accuracy of a CatBoost model.
#'
#' @param model A CatBoost model.
#' @param pool  A CatBoost pool.
#' @param y     True response vector.
#'
#' @export
accuracy <- function(model, pool, y) {
  cm <- confusion_matrix(model, pool, y)
  sum(diag(cm)) / sum(cm)
}


#' Confusion matrix for a CatBoost model.
#'
#' Returns a `table` with dimensions Actual × Predicted, matching the sandbox.
#'
#' @param model A CatBoost model.
#' @param pool  A CatBoost pool.
#' @param y     True response vector.
#'
#' @export
confusion_matrix <- function(model, pool, y) {
  pred <- predict_catboost(model, pool, y)
  table(Actual = y, Predicted = pred)
}


#' Per-class precision and recall from a confusion matrix.
#'
#' Assumes the confusion matrix is oriented Actual × Predicted (as returned by
#' [confusion_matrix()]):
#' - precision(k) = TP / colSum(k)
#' - recall(k)    = TP / rowSum(k)
#'
#' @param cm A confusion matrix table (Actual × Predicted).
#'
#' @return A data frame with columns `class`, `precision`, and `recall`.
#'
#' @export
precision_recall <- function(cm) {
  classes <- colnames(cm)
  out <- lapply(classes, function(k) {
    TP        <- cm[k, k]
    precision <- TP / sum(cm[, k])
    recall    <- TP / sum(cm[k, ])
    data.frame(class = k, precision = precision, recall = recall)
  })
  dplyr::bind_rows(out)
}
