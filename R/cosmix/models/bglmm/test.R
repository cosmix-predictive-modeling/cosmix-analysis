box::use(stats[predict])

binarize <- function(x) ifelse(x == "0", "0", "1")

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
#' @param binarize If TRUE, collapse all non-"0" classes to "1" before
#'   evaluating (binary effect vs. no-effect).
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#'
#' @return A scalar accuracy value in [0, 1].
#'
#' @export
accuracy <- function(model, newdata, newy, summary = TRUE,
                     binarize = FALSE, subset = NULL) {
  box::use(brms[posterior_epred])

  # Capture all class levels before any subsetting
  class_levels <- levels(as.factor(newy))

  if (!is.null(subset)) {
    newdata <- newdata[subset, , drop = FALSE]
    newy    <- newy[subset]
  }

  # posterior_epred returns an array [draws x obs x classes]; average over
  # draws to get a [obs x classes] probability matrix.
  probs       <- posterior_epred(model, newdata = newdata, allow_new_levels = TRUE)
  mean_probs  <- apply(probs, c(2, 3), mean)
  pred_labels <- class_levels[max.col(mean_probs)]

  if (binarize) {
    pred_labels <- binarize(pred_labels)
    newy        <- binarize(newy)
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
#' @param binarize If TRUE, collapse all non-"0" classes to "1" before
#'   evaluating (binary effect vs. no-effect).
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#'
#' @return A `confusionMatrix` object from the caret package.
#'
#' @export
confusion_matrix <- function(model, newdata, newy,
                             binarize = FALSE, subset = NULL) {
  box::use(brms[posterior_epred], caret[confusionMatrix])

  class_levels <- levels(as.factor(newy))

  if (!is.null(subset)) {
    newdata <- newdata[subset, , drop = FALSE]
    newy    <- newy[subset]
  }

  probs       <- posterior_epred(model, newdata = newdata, allow_new_levels = TRUE)
  mean_probs  <- apply(probs, c(2, 3), mean)
  pred_labels <- class_levels[max.col(mean_probs)]

  if (binarize) {
    pred_labels <- binarize(pred_labels)
    newy        <- binarize(newy)
    confusionMatrix(factor(pred_labels), factor(newy), positive = "1")
  } else {
    confusionMatrix(as.factor(pred_labels), as.factor(newy))
  }
}



#' Binary cross-entropy loss of a brmsfit model.
#'
#' Collapses all non-"0" classes into binary class "1" and computes
#' cross-entropy from posterior mean class probabilities.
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
cross_entropy <- function(
  model,
  newdata,
  newy,
  subset = NULL,
  eps = 1e-15
) {
  box::use(brms[posterior_epred])

  # Capture class levels before subsetting
  class_levels <- levels(as.factor(newy))

  if (!is.null(subset)) {
    newdata <- newdata[subset, , drop = FALSE]
    newy    <- newy[subset]
  }

  # [draws x observations x classes]
  probs <- posterior_epred(
    model,
    newdata = newdata,
    allow_new_levels = TRUE
  )

  # Posterior mean probabilities: [observations x classes]
  mean_probs <- apply(probs, c(2, 3), mean)

  colnames(mean_probs) <- class_levels

  # Binary truth:
  # 0 = no effect
  # 1 = any non-zero class
  y_bin <- as.integer(as.character(newy) != "0")

  # Binary probability of effect
  p_effect <- 1 - mean_probs[, "0"]

  # Avoid log(0)
  p_effect <- pmax(
    pmin(p_effect, 1 - eps),
    eps
  )

  -mean(
    y_bin * log(p_effect) +
      (1 - y_bin) * log(1 - p_effect)
  )
}