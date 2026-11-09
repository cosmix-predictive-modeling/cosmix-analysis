# Unified model evaluation.
#
# Every model reduces to a class-probability matrix P [N x K] whose columns are
# named after the classes ("0", "1", "2"). All metrics used in the paper
# (Sec. 2.3.3) are computed here from P and the observed classes alone:
#
#   Ternary problem : accuracy, confusion matrix.
#   Binary problem  : class "2" (clear effect) vs. classes "0"/"1" merged;
#                     a case is predicted "effect" iff P(class 2) > threshold.
#                     accuracy, precision, recall, F1, sensitivity, specificity,
#                     cross-entropy (bits), ROC AUC, confusion matrix.
#   Probabilistic   : binary cross-entropy and multiclass cross-entropy, both
#                     in bits.

box::use(../models/binary[binarize_truth, prob_class2, binary_cross_entropy,
                          binary_confusion_matrix])

#' Predicted class labels (argmax of a probability matrix).
#'
#' @param probs Numeric matrix with class-named columns.
#' @return Factor of predicted labels, levels = colnames(probs).
#' @export
argmax_probs <- function(probs) {
  probs <- as.matrix(probs)
  if (is.null(colnames(probs))) stop("Probability matrix must have named columns.")
  factor(colnames(probs)[max.col(probs, ties.method = "first")],
         levels = colnames(probs))
}

#' ROC AUC of P(class 2) against the binarized truth (Mann-Whitney U).
#' @noRd
binary_auc <- function(y_bin, p2) {
  y_bin <- as.integer(y_bin == "1")
  n1 <- sum(y_bin == 1L)
  n0 <- sum(y_bin == 0L)
  if (n1 == 0L || n0 == 0L) return(NA_real_)
  r <- rank(p2)
  (sum(r[y_bin == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

#' Evaluate predicted class probabilities against the observed classes.
#'
#' Computes every metric used in the paper for both the ternary problem
#' (no effect / slight effect / clear effect) and its binary reduction
#' (clear effect vs. no-or-slight effect), plus the binary and ternary
#' confusion matrices. Printing the returned object shows a report with all
#' metrics and both confusion matrices.
#'
#' @param probs     Numeric matrix [N x K] of class probabilities, columns
#'   named after the classes ("0", "1", "2").
#' @param y         Observed classes (factor or character), length N.
#' @param threshold Probability cutoff for the binary problem (default 0.5).
#' @return An object of class `cosmix_eval` with elements `n`, `metrics`
#'   (named numeric vector), `counts` (TP/FP/TN/FN of the binary problem),
#'   `confusion_3class` and `confusion_binary` (caret confusionMatrix objects).
#'   Subsets (seen/unseen pesticides, direct/indirect effects) are obtained by
#'   subsetting `probs` and `y` before the call.
#' @export
evaluate_predictions <- function(probs, y, threshold = 0.5) {
  probs <- as.matrix(probs)
  y     <- as.character(y)
  if (is.null(colnames(probs))) stop("Probability matrix must have named columns.")
  if (nrow(probs) != length(y)) stop("probs and y have incompatible lengths.")

  class_levels <- colnames(probs)
  preds <- argmax_probs(probs)

  # ── Ternary ────────────────────────────────────────────────────────────────
  box::use(caret[confusionMatrix])
  cm3 <- confusionMatrix(preds, factor(y, levels = class_levels))

  # ── Binary (class "2" vs. "0"/"1" merged) ─────────────────────────────────
  p2 <- prob_class2(probs)
  cm2 <- binary_confusion_matrix(y, p2, threshold = threshold)

  yb <- binarize_truth(y)
  pb <- ifelse(p2 > threshold, "1", "0")
  tp <- sum(pb == "1" & yb == "1")
  fp <- sum(pb == "1" & yb == "0")
  tn <- sum(pb == "0" & yb == "0")
  fn <- sum(pb == "0" & yb == "1")

  precision <- if (tp + fp > 0) tp / (tp + fp) else NA_real_
  recall    <- tp / (tp + fn)
  f1 <- if (is.na(precision) || precision + recall == 0) NA_real_ else
    2 * precision * recall / (precision + recall)

  # Multiclass cross-entropy in bits (rows of probs against observed class)
  eps <- 1e-15
  p_true <- probs[cbind(seq_along(y), match(y, class_levels))]
  ce_mc_bits <- -mean(log(pmax(pmin(p_true, 1), eps))) / log(2)

  metrics <- c(
    acc_3class         = mean(preds == y),
    acc_binary         = mean(pb == yb),
    precision          = precision,
    recall             = recall,
    f1                 = f1,
    sensitivity        = tp / (tp + fn),
    specificity        = tn / (tn + fp),
    ce_binary_bits     = binary_cross_entropy(y, p2) / log(2),
    ce_multiclass_bits = ce_mc_bits,
    auc                = binary_auc(yb, p2),
    n                  = length(y)
  )

  out <- list(
    n                = length(y),
    metrics          = metrics,
    counts           = c(tp = tp, fp = fp, tn = tn, fn = fn),
    confusion_3class = cm3,
    confusion_binary = cm2
  )
  class(out) <- "cosmix_eval"
  out
}

#' Print a cosmix_eval report: metric table + both confusion matrices.
#' @export
print.cosmix_eval <- function(x, digits = 3, ...) {
  m <- x$metrics
  cat(sprintf("Evaluation report (n = %d)\n\n", x$n))
  cat("Metrics:\n")
  print(round(m[m != x$n], digits))
  cat("\nBinary problem (effect vs. no/slight effect), TP/FP/TN/FN:\n")
  print(x$counts)
  cat("\nTernary confusion matrix:\n")
  print(x$confusion_3class$table)
  cat("\nBinary confusion matrix:\n")
  print(x$confusion_binary$table)
  invisible(x)
}
