#' Predict class labels for new observations.
#'
#' @param model A `"cosmix_naivebayes"` object returned by [train()].
#' @param newx Model matrix for the new observations (same columns as the
#'   matrix used in [train()]).
#'
#' @return A factor of predicted class labels.
#'
#' @export
predict_nb <- function(model, newx) {
  box::use(stats[predict])
  X_dense <- as.matrix(newx)
  predict(model$rfe_profile, newdata = X_dense)$pred
}


#' Classification accuracy of a cosmix_naivebayes model.
#'
#' @param model A `"cosmix_naivebayes"` object.
#' @param newx  Model matrix for the evaluation set.
#' @param newy  True response vector (factor or character).
#'
#' @export
accuracy <- function(model, newx, newy) {
  preds <- predict_nb(model, newx)
  mean(as.character(preds) == as.character(newy))
}


#' Confusion matrix (via caret) for a cosmix_naivebayes model.
#'
#' @param model A `"cosmix_naivebayes"` object.
#' @param newx  Model matrix for the evaluation set.
#' @param newy  True response vector (factor or character).
#'
#' @export
confusion_matrix <- function(model, newx, newy) {
  box::use(caret[confusionMatrix])
  preds <- predict_nb(model, newx)
  confusionMatrix(as.factor(preds), as.factor(newy))
}
