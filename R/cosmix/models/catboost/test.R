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
  box::use(catboost[catboost.predict])

  class_levels <- levels(as.factor(y))
  # if (!is.null(subset)) {
  #   pool <- catboost.slice(pool, subset)
  #   y    <- y[subset]
  # }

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
  box::use(catboost[catboost.predict])

  class_levels <- levels(as.factor(y))
  # if (!is.null(subset)) {
  #   pool <- catboost.slice(pool, subset)
  #   y    <- y[subset]
  # }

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


#' Binary cross-entropy loss of a CatBoost model.
#'
#' Collapses all non-"0" classes into binary class "1" and computes
#' cross-entropy using the predicted probabilities.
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
  box::use(catboost[catboost.predict])

  class_levels <- levels(as.factor(y))

  probs <- catboost.predict(
    model,
    pool,
    prediction_type = "Probability"
  )

  # Ensure matrix form
  probs <- as.matrix(probs)

  # CatBoost probability columns correspond to model classes.
  colnames(probs) <- class_levels

  # Optional subset
  if (!is.null(subset)) {
    probs <- probs[subset, , drop = FALSE]
    y     <- y[subset]
  }

  # Binary response: 0 = no effect, 1 = any effect
  y_bin <- as.integer(as.character(y) != "0")

  # Probability of any effect
  p_effect <- 1 - probs[, "0"]

  # Avoid log(0)
  p_effect <- pmax(pmin(p_effect, 1 - eps), eps)

  -mean(
    y_bin * log(p_effect) +
      (1 - y_bin) * log(1 - p_effect)
  )
}