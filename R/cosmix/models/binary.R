# Shared rules for the binarized problem.
#
# Classes "0" (no effect) and "1" (slight effect) are merged into binary "0";
# class "2" (effect) becomes binary "1". A binary "1" is predicted only when
# P(class 2) > threshold (default 0.5); the same P(class 2) feeds the
# cross-entropy, so classification metrics and log loss share one rule.

#' Collapse ternary labels into binary labels ("2" -> "1", else "0").
#' @export
binarize_truth <- function(y) {
  ifelse(as.character(y) == "2", "1", "0")
}

#' Extract P(class 2) from a class-probability matrix with column names.
#' @export
prob_class2 <- function(probs) {
  probs <- as.matrix(probs)
  if (!"2" %in% colnames(probs)) {
    stop("Probability matrix must have a column named \"2\".")
  }
  as.numeric(probs[, "2"])
}

#' Binary labels from P(class 2): "1" if p2 > threshold, else "0".
#' @export
binarize_probs <- function(p2, threshold = 0.5) {
  ifelse(p2 > threshold, "1", "0")
}

#' Binary cross-entropy of P(class 2) against the binarized truth.
#' @export
binary_cross_entropy <- function(y, p2, eps = 1e-15) {
  y_bin <- as.integer(binarize_truth(y) == "1")
  p2    <- pmax(pmin(p2, 1 - eps), eps)
  -mean(y_bin * log(p2) + (1 - y_bin) * log(1 - p2))
}

#' Binary confusion matrix (caret), positive class "1" (= ternary class 2).
#' @export
binary_confusion_matrix <- function(y, p2, threshold = 0.5) {
  box::use(caret[confusionMatrix])
  lv <- c("0", "1")
  confusionMatrix(
    factor(binarize_probs(p2, threshold), levels = lv),
    factor(binarize_truth(y), levels = lv),
    positive = "1"
  )
}
