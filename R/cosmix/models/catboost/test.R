binarize <- function(x) ifelse(x == "0", "0", "1")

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
#' @param binarize If TRUE, collapse all non-"0" classes to "1" before
#'   evaluating (binary effect vs. no-effect).
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#'
#' @export
accuracy <- function(model, pool, y, binarize = FALSE, subset = NULL) {
  box::use(catboost[catboost.predict, catboost.slice])

  class_levels <- levels(as.factor(y))
  if (!is.null(subset)) {
    pool <- catboost.slice(pool, subset)
    y    <- y[subset]
  }

  pred_raw <- catboost.predict(model, pool, prediction_type = "Class")
  preds    <- as.character(factor(pred_raw, levels = class_levels))

  if (binarize) {
    preds <- binarize(preds)
    y     <- binarize(as.character(y))
  }

  mean(preds == as.character(y))
}


#' Confusion matrix for a CatBoost model.
#'
#' Returns a `table` (Actual x Predicted) in the standard case, or a caret
#' `confusionMatrix` with `positive = "1"` when `binarize = TRUE`.
#'
#' @param model A CatBoost model.
#' @param pool  A CatBoost pool.
#' @param y     True response vector.
#' @param binarize If TRUE, collapse all non-"0" classes to "1" before
#'   evaluating (binary effect vs. no-effect).
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#'
#' @export
confusion_matrix <- function(model, pool, y, binarize = FALSE, subset = NULL) {
  box::use(catboost[catboost.predict, catboost.slice])

  class_levels <- levels(as.factor(y))
  if (!is.null(subset)) {
    pool <- catboost.slice(pool, subset)
    y    <- y[subset]
  }

  pred_raw <- catboost.predict(model, pool, prediction_type = "Class")
  preds    <- as.character(factor(pred_raw, levels = class_levels))

  if (binarize) {
    box::use(caret[confusionMatrix])
    preds <- binarize(preds)
    y     <- binarize(as.character(y))
    confusionMatrix(factor(preds), factor(y), positive = "1")
  } else {
    table(Actual = y, Predicted = preds)
  }
}


#' Per-class precision and recall from a confusion matrix.
#'
#' Assumes the confusion matrix is oriented Actual x Predicted (as returned by
#' [confusion_matrix()]):
#' - precision(k) = TP / colSum(k)
#' - recall(k)    = TP / rowSum(k)
#'
#' @param cm A confusion matrix table (Actual x Predicted).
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
