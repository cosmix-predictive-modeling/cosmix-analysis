box::use(../binary[binarize_truth, prob_class2, binarize_probs,
                   binary_confusion_matrix])

# Fit kknn on the stored training frame and return the kknn object for newx.
fit_kknn <- function(model, newx) {
  box::use(kknn[kknn])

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

  kknn(
    formula = y ~ .,
    train   = model$kknn_train_df,
    test    = Z_test,
    k       = model$k_nn,
    kernel  = model$kernel,
    scale   = FALSE
  )
}


#' Predict class labels for new observations.
#'
#' @export
predict_knn <- function(model, newx) {
  box::use(stats[fitted])
  factor(as.character(fitted(fit_kknn(model, newx))), levels = model$classes)
}


#' Predict class probabilities (kernel-weighted neighbour votes).
#'
#' @return A numeric matrix [N x classes] with class-label column names.
#'
#' @export
predict_proba_knn <- function(model, newx) {
  probs <- fit_kknn(model, newx)$prob
  colnames(probs) <- levels(model$kknn_train_df$y)
  probs
}


#' Classification accuracy of a cosmix_knn model.
#'
#' @param binarize If TRUE, evaluate the binary problem: truth is class "2"
#'   vs. classes "0"/"1"; prediction is "1" iff P(class 2) > 0.5.
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#'
#' @export
accuracy <- function(model, newx, newy, binarize = FALSE, subset = NULL) {
  if (!is.null(subset)) {
    newx <- newx[subset, , drop = FALSE]
    newy <- newy[subset]
  }
  if (binarize) {
    preds <- binarize_probs(prob_class2(predict_proba_knn(model, newx)))
    return(mean(preds == binarize_truth(newy)))
  }
  preds <- as.character(predict_knn(model, newx))
  mean(preds == as.character(newy))
}


#' Confusion matrix for a cosmix_knn model.
#'
#' @param binarize If TRUE, evaluate the binary problem: truth is class "2"
#'   vs. classes "0"/"1"; prediction is "1" iff P(class 2) > 0.5.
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

  if (binarize) {
    return(binary_confusion_matrix(newy, prob_class2(predict_proba_knn(model, newx))))
  }

  preds <- as.character(predict_knn(model, newx))
  truth <- factor(newy,  levels = model$classes)
  preds <- factor(preds, levels = model$classes)
  confusionMatrix(preds, truth)
}
