binarize <- function(x) ifelse(x == "0", "0", "1")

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
#' @param binarize If TRUE, collapse all non-"0" classes to "1" before
#'   evaluating (binary effect vs. no-effect).
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#'
#' @export
accuracy <- function(model, newx, newy, binarize = FALSE, subset = NULL) {
  if (!is.null(subset)) {
    newx <- newx[subset, , drop = FALSE]
    newy <- newy[subset]
  }
  preds <- as.character(predict_knn(model, newx))
  if (binarize) {
    preds <- binarize(preds)
    newy  <- binarize(as.character(newy))
  }
  mean(preds == as.character(newy))
}


#' Confusion matrix for a cosmix_knn model.
#'
#' @param binarize If TRUE, collapse all non-"0" classes to "1" before
#'   evaluating (binary effect vs. no-effect).
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#'
#' @export
confusion_matrix <- function(model, newx, newy, binarize = FALSE, subset = NULL) {
  box::use(caret[confusionMatrix])
  
  if (!is.null(subset)) {
    newx <- newx[subset, , drop = FALSE]
    newy <- newy[subset]
  }

  preds <- as.character(predict_knn(model, newx))

  if (binarize) {
    preds <- binarize(preds)
    newy  <- binarize(as.character(newy))
    confusionMatrix(factor(preds), factor(newy), positive = "1")
  } else {
    truth <- factor(newy,  levels = model$classes)
    preds <- factor(preds, levels = model$classes)
    confusionMatrix(preds, truth)
  }
}
