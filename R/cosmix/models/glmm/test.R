box::use(stats[predict])

#' Classification accuracy of a glmmTMB model.
#'
#' @param model A `glmmTMB` object returned by [train()].
#' @param newdata A data frame of new observations.
#' @param newy Factor or character vector of true class labels.
#' @param allow_new_levels Logical; passed to [predict()] to handle
#'   unseen `reference_id` levels (defaults to the population mean).
#'
#' @return A scalar accuracy value in [0, 1].
#'
#' @export
accuracy <- function(model, newdata, newy, allow_new_levels = TRUE) {
  probs       <- predict(model, newdata = newdata,
                         type = "probs", allow.new.levels = allow_new_levels)
  pred_labels <- levels(as.factor(newy))[max.col(probs)]
  mean(pred_labels == newy)
}

#' Confusion matrix (via caret) for a glmmTMB model.
#'
#' @param model A `glmmTMB` object returned by [train()].
#' @param newdata A data frame of new observations.
#' @param newy Factor or character vector of true class labels.
#'
#' @return A `confusionMatrix` object from the caret package.
#'
#' @export
confusion_matrix <- function(model, newdata, newy) {
  box::use(caret[confusionMatrix])

  probs       <- predict(model, newdata = newdata,
                         type = "probs", allow.new.levels = TRUE)
  pred_labels <- levels(as.factor(newy))[max.col(probs)] |> as.factor()

  confusionMatrix(pred_labels, as.factor(newy))
}
