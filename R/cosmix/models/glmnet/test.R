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

#' Binary cross-entropy loss of a cv.glmnet model.
#'
#' Collapses all non-"0" classes into the positive ("1") class and evaluates
#' the corresponding predicted probability using binary cross-entropy.
#'
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#' @param eps Small value used to clip probabilities away from 0 and 1.
#' @export
cross_entropy <- function(
  model,
  newx,
  newy,
  s = "lambda.min",
  subset = NULL,
  eps = 1e-15
) {
  if (!is.null(subset)) {
    newx <- newx[subset, , drop = FALSE]
    newy <- newy[subset]
  }

  # Predicted probabilities for the original classes
  probs <- predict(
    model,
    newx = newx,
    s = s,
    type = "response"
  )

  # cv.glmnet returns [N x classes x lambda].
  # With one value of s, remove the lambda dimension.
  probs <- probs[, , 1L]

  # Binary target: 0 = no effect, 1 = any effect
  y <- as.integer(newy != "0")

  # Probability of any effect
  p <- 1 - probs[, "0"]

  # Avoid log(0)
  p <- pmax(pmin(p, 1 - eps), eps)

  -mean(y * log(p) + (1 - y) * log(1 - p))
}