box::use(stats[predict])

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
#'
#' @return A scalar accuracy value in [0, 1].
#'
#' @export
accuracy <- function(model, newdata, newy, summary = TRUE) {
  box::use(brms[posterior_epred])

  # posterior_epred returns an array [draws x obs x classes]; average over
  # draws to get a [obs x classes] probability matrix.
  probs <- posterior_epred(model, newdata = newdata, allow_new_levels = TRUE)
  mean_probs  <- apply(probs, c(2, 3), mean)
  pred_labels <- levels(as.factor(newy))[max.col(mean_probs)]

  mean(pred_labels == newy)
}

#' Confusion matrix (via caret) for a brmsfit model.
#'
#' @param model A `brmsfit` object returned by [train()].
#' @param newdata A data frame of new observations.
#' @param newy Factor or character vector of true class labels.
#'
#' @return A `confusionMatrix` object from the caret package.
#'
#' @export
confusion_matrix <- function(model, newdata, newy) {
  box::use(brms[posterior_epred], caret[confusionMatrix])

  probs <- posterior_epred(model, newdata = newdata, allow_new_levels = TRUE)
  mean_probs  <- apply(probs, c(2, 3), mean)
  pred_labels <- levels(as.factor(newy))[max.col(mean_probs)] |> as.factor()

  confusionMatrix(pred_labels, as.factor(newy))
}
