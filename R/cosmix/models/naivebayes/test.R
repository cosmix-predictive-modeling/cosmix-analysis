binarize <- function(x) ifelse(x == "0", "0", "1")

#' Predict class labels for new observations.
#'
#' @param model A `"cosmix_naivebayes"` object returned by [train()].
#' @param newx Model matrix for the new observations (same columns as the
#'   matrix used in [train()]).
#'
#' @return A factor of predicted class labels.
#'
#' @export
predict_nb <- function(model, newx) {
  box::use(stats[predict])
  X_dense <- as.matrix(newx)
  predict(model$rfe_profile, newdata = X_dense)$pred
}


#' Classification accuracy of a cosmix_naivebayes model.
#'
#' @param model A `"cosmix_naivebayes"` object.
#' @param newx  Model matrix for the evaluation set.
#' @param newy  True response vector (factor or character).
#' @param binarize If TRUE, collapse all non-"0" classes to "1" before
#'   evaluating (binary effect vs. no-effect).
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#'
#' @export
accuracy <- function(model, newx, newy, binarize = FALSE, subset = NULL) {
  if (!is.null(subset)) {
    newx <- newx[subset, , drop = FALSE]
    newy <- newy[subset]
  }
  preds <- as.character(predict_nb(model, newx))
  if (binarize) {
    preds <- binarize(preds)
    newy  <- binarize(as.character(newy))
  }
  mean(preds == as.character(newy))
}


#' Confusion matrix (via caret) for a cosmix_naivebayes model.
#'
#' @param model A `"cosmix_naivebayes"` object.
#' @param newx  Model matrix for the evaluation set.
#' @param newy  True response vector (factor or character).
#' @param binarize If TRUE, collapse all non-"0" classes to "1" before
#'   evaluating (binary effect vs. no-effect).
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#'
#' @export
confusion_matrix <- function(model, newx, newy, binarize = FALSE, subset = NULL) {
  box::use(caret[confusionMatrix])
  if (!is.null(subset)) {
    newx <- newx[subset, , drop = FALSE]
    newy <- newy[subset]
  }
  preds <- as.character(predict_nb(model, newx))
  if (binarize) {
    preds <- binarize(preds)
    newy  <- binarize(as.character(newy))
    confusionMatrix(factor(preds), factor(newy), positive = "1")
  } else {
    confusionMatrix(as.factor(preds), as.factor(newy))
  }
}
