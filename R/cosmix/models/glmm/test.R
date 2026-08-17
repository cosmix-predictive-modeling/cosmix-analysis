box::use(stats[predict])

binarize <- function(x) ifelse(x == "0", "0", "1")

#' Classification accuracy of a glmmTMB model.
#'
#' @param model A `glmmTMB` object returned by [train()].
#' @param newdata A data frame of new observations.
#' @param newy Factor or character vector of true class labels.
#' @param allow_new_levels Logical; passed to [predict()] to handle
#'   unseen `reference_id` levels (defaults to the population mean).
#' @param binarize If TRUE, collapse all non-"0" classes to "1" before
#'   evaluating (binary effect vs. no-effect).
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#'
#' @return A scalar accuracy value in [0, 1].
#'
#' @export
accuracy <- function(model, newdata, newy, allow_new_levels = TRUE,
                     binarize = FALSE, subset = NULL) {
  class_levels <- levels(as.factor(newy))

  if (!is.null(subset)) {
    newdata <- newdata[subset, , drop = FALSE]
    newy    <- newy[subset]
  }

  probs       <- predict(model, newdata = newdata,
                         type = "probs", allow.new.levels = allow_new_levels)
  pred_labels <- class_levels[max.col(probs)]

  if (binarize) {
    pred_labels <- binarize(pred_labels)
    newy        <- binarize(newy)
  }

  mean(pred_labels == newy)
}

#' Confusion matrix (via caret) for a glmmTMB model.
#'
#' @param model A `glmmTMB` object returned by [train()].
#' @param newdata A data frame of new observations.
#' @param newy Factor or character vector of true class labels.
#' @param binarize If TRUE, collapse all non-"0" classes to "1" before
#'   evaluating (binary effect vs. no-effect).
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#'
#' @return A `confusionMatrix` object from the caret package.
#'
#' @export
confusion_matrix <- function(model, newdata, newy, allow_new_levels = TRUE,
                             binarize = FALSE, subset = NULL) {
  box::use(caret[confusionMatrix])

  class_levels <- levels(as.factor(newy))

  if (!is.null(subset)) {
    newdata <- newdata[subset, , drop = FALSE]
    newy    <- newy[subset]
  }

  probs       <- predict(model, newdata = newdata,
                         type = "probs", allow.new.levels = allow_new_levels)
  pred_labels <- class_levels[max.col(probs)]

  if (binarize) {
    pred_labels <- binarize(pred_labels)
    newy        <- binarize(newy)
    confusionMatrix(factor(pred_labels), factor(newy), positive = "1")
  } else {
    confusionMatrix(as.factor(pred_labels), as.factor(newy))
  }
}
