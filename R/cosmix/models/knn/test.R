#' Predict class labels for new observations.
#'
#' Transforms `newx` into the learned metric space and classifies each point
#' using [kknn::kknn()].
#'
#' @param model A `"cosmix_knn"` object returned by [train()].
#' @param newx Model matrix for the new observations (same columns as the
#'   matrix used in [train()]).
#'
#' @return A factor of predicted class labels.
#'
#' @export
predict_knn <- function(model, newx) {
  box::use(kknn[kknn], stats[fitted])

  # Transform new data into the learned metric space
  feature_cols <- setdiff(names(model$kknn_train_df), "y")
  Z_test <- as.data.frame(as.matrix(newx) %*% model$lmnn_output)
  colnames(Z_test) <- feature_cols

  # kknn requires a y column in the test frame (value is ignored for prediction)
  Z_test$y <- model$classes[1L]

  fit <- kknn(
    formula = y ~ .,
    train   = model$kknn_train_df,
    test    = Z_test,
    k       = model$k_nn,   # CV-selected during training
    kernel  = model$kernel,
    scale   = FALSE  # already in learned metric space
  )

  fitted(fit)
}


#' Classification accuracy of a cosmix_knn model.
#'
#' @param model A `"cosmix_knn"` object.
#' @param newx  Model matrix for the evaluation set.
#' @param newy  True response vector (factor or character).
#'
#' @export
accuracy <- function(model, newx, newy) {
  preds <- predict_knn(model, newx)
  mean(as.character(preds) == as.character(newy))
}


#' Confusion matrix (via caret) for a cosmix_knn model.
#'
#' @param model A `"cosmix_knn"` object.
#' @param newx  Model matrix for the evaluation set.
#' @param newy  True response vector (factor or character).
#'
#' @export
confusion_matrix <- function(model, newx, newy) {
  box::use(caret[confusionMatrix])
  preds <- predict_knn(model, newx)
  confusionMatrix(as.factor(preds), as.factor(newy))
}
