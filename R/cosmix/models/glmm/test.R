box::use(stats[predict])
box::use(../binary[binarize_truth, prob_class2, binarize_probs,
                   binary_confusion_matrix])

#' Class-probability matrix [N x classes] with class-label column names.
predict_proba <- function(model, newdata, class_levels, allow_new_levels) {
  probs <- as.matrix(predict(model, newdata = newdata,
                             type = "probs", allow.new.levels = allow_new_levels))
  colnames(probs) <- class_levels
  probs
}

#' Classification accuracy of a glmmTMB model.
#'
#' @param model A `glmmTMB` object returned by [train()].
#' @param newdata A data frame of new observations.
#' @param newy Factor or character vector of true class labels.
#' @param allow_new_levels Logical; passed to [predict()] to handle
#'   unseen `reference_id` levels (defaults to the population mean).
#' @param binarize If TRUE, evaluate the binary problem: truth is class "2"
#'   vs. classes "0"/"1"; prediction is "1" iff P(class 2) > 0.5.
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

  probs <- predict_proba(model, newdata, class_levels, allow_new_levels)

  if (binarize) {
    return(mean(binarize_probs(prob_class2(probs)) == binarize_truth(newy)))
  }

  pred_labels <- class_levels[max.col(probs)]
  mean(pred_labels == newy)
}

#' Confusion matrix (via caret) for a glmmTMB model.
#'
#' @param model A `glmmTMB` object returned by [train()].
#' @param newdata A data frame of new observations.
#' @param newy Factor or character vector of true class labels.
#' @param binarize If TRUE, evaluate the binary problem: truth is class "2"
#'   vs. classes "0"/"1"; prediction is "1" iff P(class 2) > 0.5.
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

  probs <- predict_proba(model, newdata, class_levels, allow_new_levels)

  if (binarize) {
    return(binary_confusion_matrix(newy, prob_class2(probs)))
  }

  pred_labels <- class_levels[max.col(probs)]
  confusionMatrix(as.factor(pred_labels), as.factor(newy))
}
