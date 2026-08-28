box::use(gower[gower_topn])
box::use(./utils[chars_to_factors])


binarize <- function(x) ifelse(x == "0", "0", "1")


#' Predict class labels for new observations.
#'
#' Computes weighted Gower distances from each test row to all training rows via
#' [gower::gower_topn()], then classifies by majority vote among the k nearest
#' neighbours.
#'
#' @param model   A `cosmix_knn_gower` model returned by [train()].
#' @param newdata A data frame containing the predictor columns used at training.
#'   Missing values are handled natively; unseen categorical levels are treated
#'   as different from every training level (distance = 1).
#'
#' @return A factor of predicted class labels (levels matching training classes).
#'
#' @export
predict_knn_gower <- function(model, newdata) {
  x_df_test   <- chars_to_factors(newdata[, model$feature_names, drop = FALSE])
  n_classes <- length(model$classes)
  k         <- model$k

  topn <- gower_topn(
    x       = x_df_test,
    y       = model$train_df,
    n       = k,
    weights = model$weights
  )
  # topn$index: k × n_test  (row indices into train_df)

  n_test <- ncol(topn$index)
  preds  <- integer(n_test)
  y_tr   <- model$y_train

  for (i in seq_len(n_test)) {
    nn    <- topn$index[, i]
    nn    <- nn[!is.na(nn)]                          # guard against degenerate cases
    votes <- tabulate(y_tr[nn], nbins = n_classes)
    preds[i] <- which.max(votes)
  }

  factor(model$classes[preds], levels = model$classes)
}


#' Classification accuracy of a cosmix_knn_gower model.
#'
#' @param model    A `cosmix_knn_gower` model.
#' @param newdata  A data frame of predictor columns.
#' @param newy     True labels (factor or character).
#' @param binarize If `TRUE`, collapse all non-"0" classes to "1" before
#'   evaluating (binary effect vs. no-effect).
#' @param subset   Optional integer index vector to restrict evaluation to a
#'   subset of rows (e.g. `cosmix$test_seen_idx`). `NULL` uses all rows.
#'
#' @return Scalar accuracy in \[0, 1\].
#'
#' @export
accuracy <- function(model, newdata, newy, binarize = FALSE, subset = NULL) {
  if (!is.null(subset)) {
    newdata <- newdata[subset, , drop = FALSE]
    newy    <- newy[subset]
  }

  preds <- as.character(predict_knn_gower(model, newdata))

  if (binarize) {
    preds <- binarize(preds)
    newy  <- binarize(as.character(newy))
  }

  mean(preds == as.character(newy))
}


#' Confusion matrix for a cosmix_knn_gower model.
#'
#' @param model    A `cosmix_knn_gower` model.
#' @param newdata  A data frame of predictor columns.
#' @param newy     True labels (factor or character).
#' @param binarize If `TRUE`, collapse all non-"0" classes to "1" before
#'   evaluating.
#' @param subset   Optional integer index vector to restrict evaluation to a
#'   subset of rows. `NULL` uses all rows.
#'
#' @return A [caret::confusionMatrix()] object.
#'
#' @export
confusion_matrix <- function(model, newdata, newy, binarize = FALSE, subset = NULL) {
  box::use(caret[confusionMatrix])

  if (!is.null(subset)) {
    newdata <- newdata[subset, , drop = FALSE]
    newy    <- newy[subset]
  }

  preds <- as.character(predict_knn_gower(model, newdata))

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
