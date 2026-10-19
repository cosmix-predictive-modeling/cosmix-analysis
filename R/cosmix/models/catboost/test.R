box::use(../binary[binarize_truth, prob_class2, binarize_probs,
                   binary_cross_entropy, binary_confusion_matrix])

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


#' Classification accuracy of a CatBoost model.
#'
#' @param model A CatBoost model.
#' @param pool  A CatBoost pool.
#' @param y     True response vector.
#' @param binarize If TRUE, evaluate the binary problem: truth is class "2"
#'   vs. classes "0"/"1"; prediction is "1" iff P(class 2) > 0.5.
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#'
#' @export
accuracy <- function(model, pool, y, binarize = FALSE, subset = NULL) {
  box::use(catboost[catboost.predict])

  class_levels <- levels(as.factor(y))
  # if (!is.null(subset)) {
  #   pool <- catboost.slice(pool, subset)
  #   y    <- y[subset]
  # }

  if (binarize) {
    preds <- binarize_probs(prob_class2(predict_proba_catboost(model, pool, y)))
    return(mean(preds == binarize_truth(y)))
  }

  pred_raw <- catboost.predict(model, pool, prediction_type = "Class")
  preds    <- as.character(factor(pred_raw, levels = class_levels))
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
#' @param binarize If TRUE, evaluate the binary problem: truth is class "2"
#'   vs. classes "0"/"1"; prediction is "1" iff P(class 2) > 0.5.
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#'
#' @export
confusion_matrix <- function(model, pool, y, binarize = FALSE, subset = NULL) {
  box::use(catboost[catboost.predict])

  class_levels <- levels(as.factor(y))
  # if (!is.null(subset)) {
  #   pool <- catboost.slice(pool, subset)
  #   y    <- y[subset]
  # }

  if (binarize) {
    return(binary_confusion_matrix(y, prob_class2(predict_proba_catboost(model, pool, y))))
  }

  pred_raw <- catboost.predict(model, pool, prediction_type = "Class")
  preds    <- as.character(factor(pred_raw, levels = class_levels))
  table(Actual = y, Predicted = preds)
}


#' Binary cross-entropy loss of a CatBoost model.
#'
#' Binary target is class "2" vs. classes "0"/"1"; the predicted probability
#' is P(class 2).
#'
#' @param model A CatBoost model.
#' @param pool  A CatBoost pool.
#' @param y     True response vector.
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows. NULL uses all rows.
#' @param eps Small value used to clip probabilities away from 0 and 1.
#'
#' @export
cross_entropy <- function(model, pool, y, subset = NULL, eps = 1e-15) {
  probs <- predict_proba_catboost(model, pool, y)

  if (!is.null(subset)) {
    probs <- probs[subset, , drop = FALSE]
    y     <- y[subset]
  }

  binary_cross_entropy(y, prob_class2(probs), eps = eps)
}
