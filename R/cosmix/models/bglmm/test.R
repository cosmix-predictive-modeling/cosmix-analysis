box::use(stats[predict])
box::use(../binary[binarize_truth, prob_class2, binarize_probs,
                   binary_cross_entropy, binary_confusion_matrix])

#' Posterior-mean class probabilities [obs x classes] with class-label names.
predict_proba <- function(model, newdata, class_levels) {
  box::use(brms[posterior_epred])
  # posterior_epred returns [draws x obs x classes]; average over draws.
  probs      <- posterior_epred(model, newdata = newdata, allow_new_levels = TRUE)
  mean_probs <- apply(probs, c(2, 3), mean)
  colnames(mean_probs) <- class_levels
  mean_probs
}

#' Classification accuracy of a brmsfit model.
#'
#' Derives the predicted class from the posterior mean of the class
#' probabilities and computes accuracy against a ground-truth vector.
#'
#' @param model A `brmsfit` object returned by [train()].
#' @param newdata A data frame of new observations (may include or omit
#'   the response column).
#' @param newy Factor or character vector of true class labels.
#' @param summary Logical; if `TRUE` (default) uses the posterior mean
#'   probability for the point prediction.
#' @param binarize If TRUE, evaluate the binary problem: truth is class "2"
#'   vs. classes "0"/"1"; prediction is "1" iff P(class 2) > 0.5.
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#'
#' @return A scalar accuracy value in [0, 1].
#'
#' @export
accuracy <- function(model, newdata, newy, summary = TRUE,
                     binarize = FALSE, subset = NULL) {
  # Capture all class levels before any subsetting
  class_levels <- levels(as.factor(newy))

  if (!is.null(subset)) {
    newdata <- newdata[subset, , drop = FALSE]
    newy    <- newy[subset]
  }

  mean_probs <- predict_proba(model, newdata, class_levels)

  if (binarize) {
    pred_labels <- binarize_probs(prob_class2(mean_probs))
    newy        <- binarize_truth(newy)
  } else {
    pred_labels <- class_levels[max.col(mean_probs)]
  }

  n_NA <- sum(is.na(pred_labels))
  if(n_NA > 0) {
    msg <- paste0("Ignoring ", n_NA, " NA predictions.")
    warning(msg)
  }
  mean(pred_labels == newy, na.rm = TRUE)
}

#' Confusion matrix (via caret) for a brmsfit model.
#'
#' @param model A `brmsfit` object returned by [train()].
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
confusion_matrix <- function(model, newdata, newy,
                             binarize = FALSE, subset = NULL) {
  box::use(caret[confusionMatrix])

  class_levels <- levels(as.factor(newy))

  if (!is.null(subset)) {
    newdata <- newdata[subset, , drop = FALSE]
    newy    <- newy[subset]
  }

  mean_probs <- predict_proba(model, newdata, class_levels)

  if (binarize) {
    return(binary_confusion_matrix(newy, prob_class2(mean_probs)))
  }

  pred_labels <- class_levels[max.col(mean_probs)]
  confusionMatrix(as.factor(pred_labels), as.factor(newy))
}


#' Binary cross-entropy loss of a brmsfit model.
#'
#' Binary target is class "2" vs. classes "0"/"1"; the predicted probability
#' is the posterior mean of P(class 2).
#'
#' @param model A `brmsfit` object returned by [train()].
#' @param newdata A data frame of new observations.
#' @param newy Factor or character vector of true class labels.
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#' @param eps Small value used to clip probabilities away from 0 and 1.
#'
#' @return A scalar binary cross-entropy value.
#'
#' @export
cross_entropy <- function(model, newdata, newy, subset = NULL, eps = 1e-15) {
  # Capture class levels before subsetting
  class_levels <- levels(as.factor(newy))

  if (!is.null(subset)) {
    newdata <- newdata[subset, , drop = FALSE]
    newy    <- newy[subset]
  }

  mean_probs <- predict_proba(model, newdata, class_levels)
  binary_cross_entropy(newy, prob_class2(mean_probs), eps = eps)
}
