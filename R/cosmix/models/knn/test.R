#' Predict class labels for new observations.
#'
#' @export
predict_knn <- function(model, newx) {
  box::use(kknn[kknn], stats[fitted])
  
  feature_cols <- setdiff(names(model$kknn_train_df), "y")
  X_new <- as.matrix(newx)
  
  if (model$metric %in% c("lmnn", "nca")) {
    Z_test <- X_new %*% model$metric_output
  }
  
  if (model$metric == "standardize") {
    Z_test <- sweep(X_new, 2, model$center, "-")
    Z_test <- sweep(Z_test, 2, model$scale, "/")
  }
  
  if (model$metric == "none") {
    Z_test <- X_new
  }
  
  Z_test <- as.data.frame(Z_test)
  colnames(Z_test) <- feature_cols
  
  # kknn requires a y column in the test frame; value is ignored
  Z_test$y <- factor(model$classes[1L], levels = model$classes)
  
  fit <- kknn(
    formula = y ~ .,
    train   = model$kknn_train_df,
    test    = Z_test,
    k       = model$k_nn,
    kernel  = model$kernel,
    scale   = FALSE
  )
  
  factor(as.character(fitted(fit)), levels = model$classes)
}


#' Classification accuracy of a cosmix_knn model.
#'
#' @export
accuracy <- function(model, newx, newy) {
  preds <- predict_knn(model, newx)
  mean(as.character(preds) == as.character(newy))
}


#' Confusion matrix for a cosmix_knn model.
#'
#' @export
confusion_matrix <- function(model, newx, newy) {
  box::use(caret[confusionMatrix])
  
  preds <- predict_knn(model, newx)
  
  truth <- factor(newy, levels = model$classes)
  preds <- factor(preds, levels = model$classes)
  
  confusionMatrix(preds, truth)
}
