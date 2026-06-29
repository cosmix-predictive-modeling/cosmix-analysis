box::use(stats[predict])

binarize <- function(x) ifelse(x == "0", "0", "1")

#' Classification accuracy of a cv.glmnet model.
#'
#' @param binarize If TRUE, collapse all non-"0" classes to "1" before
#'   evaluating (binary effect vs. no-effect).
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#' @export
accuracy <- function(model, newx, newy, s = "lambda.min", binarize = FALSE, subset = NULL) {
  if (!is.null(subset)) {
    newx <- newx[subset, , drop = FALSE]
    newy <- newy[subset]
  }
  preds <- predict(model, newx = newx, s = s, type = "class") |> as.vector()
  if (binarize) {
    preds <- binarize(preds)
    newy  <- binarize(newy)
  }
  mean(preds == newy)
}

#' Confusion matrix (via caret) for a cv.glmnet model.
#'
#' @param binarize If TRUE, collapse all non-"0" classes to "1" before
#'   evaluating (binary effect vs. no-effect).
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#' @export
confusion_matrix <- function(model, newx, newy, s = "lambda.min", binarize = FALSE, subset = NULL) {
  box::use(caret[confusionMatrix])
  if (!is.null(subset)) {
    newx <- newx[subset, , drop = FALSE]
    newy <- newy[subset]
  }
  preds <- predict(model, newx = newx, s = s, type = "class") |> as.vector()
  if (binarize) {
    preds <- binarize(preds)
    newy  <- binarize(newy)
    confusionMatrix(factor(preds), factor(newy), positive = "1")
  } else {
    confusionMatrix(as.factor(preds), as.factor(newy))
  }
}
