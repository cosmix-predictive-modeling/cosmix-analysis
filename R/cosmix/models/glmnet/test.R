box::use(stats[predict])
box::use(../binary[binarize_truth, prob_class2, binarize_probs,
                   binary_cross_entropy, binary_confusion_matrix])

#' Class-probability matrix [N x classes] of a cv.glmnet model.
predict_proba <- function(model, newx, s) {
  # cv.glmnet returns [N x classes x lambda]; with one s, drop lambda.
  probs <- predict(model, newx = newx, s = s, type = "response")
  matrix(probs[, , 1L], nrow = dim(probs)[1L], dimnames = dimnames(probs)[1:2])
}

#' Classification accuracy of a cv.glmnet model.
#'
#' @param binarize If TRUE, evaluate the binary problem: truth is class "2"
#'   vs. classes "0"/"1"; prediction is "1" iff P(class 2) > 0.5.
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#' @export
accuracy <- function(model, newx, newy, s = "lambda.1se", binarize = FALSE, subset = NULL) {
  if (!is.null(subset)) {
    newx <- newx[subset, , drop = FALSE]
    newy <- newy[subset]
  }
  if (binarize) {
    preds <- binarize_probs(prob_class2(predict_proba(model, newx, s)))
    return(mean(preds == binarize_truth(newy)))
  }
  preds <- predict(model, newx = newx, s = s, type = "class") |> as.vector()
  mean(preds == newy)
}

#' Confusion matrix (via caret) for a cv.glmnet model.
#'
#' @param binarize If TRUE, evaluate the binary problem: truth is class "2"
#'   vs. classes "0"/"1"; prediction is "1" iff P(class 2) > 0.5.
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#' @export
confusion_matrix <- function(model, newx, newy, s = "lambda.1se", binarize = FALSE, subset = NULL) {
  box::use(caret[confusionMatrix])
  if (!is.null(subset)) {
    newx <- newx[subset, , drop = FALSE]
    newy <- newy[subset]
  }
  if (binarize) {
    return(binary_confusion_matrix(newy, prob_class2(predict_proba(model, newx, s))))
  }
  preds <- predict(model, newx = newx, s = s, type = "class") |> as.vector()
  confusionMatrix(as.factor(preds), as.factor(newy))
}

#' Binary cross-entropy loss of a cv.glmnet model.
#'
#' Binary target is class "2" vs. classes "0"/"1"; the predicted probability
#' is P(class 2).
#'
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#' @param eps Small value used to clip probabilities away from 0 and 1.
#' @export
cross_entropy <- function(
  model,
  newx,
  newy,
  s = "lambda.1se",
  subset = NULL,
  eps = 1e-15
) {
  if (!is.null(subset)) {
    newx <- newx[subset, , drop = FALSE]
    newy <- newy[subset]
  }
  binary_cross_entropy(newy, prob_class2(predict_proba(model, newx, s)), eps = eps)
}
