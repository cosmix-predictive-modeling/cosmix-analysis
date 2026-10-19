box::use(gower[gower_topn])
box::use(./utils[chars_to_factors])
box::use(../binary[binarize_truth, prob_class2, binarize_probs,
                   binary_cross_entropy, binary_confusion_matrix])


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
  x_df_test <- newdata[, model$feature_names, drop = FALSE]

  # gower requires identical factor levels in x and y. Refactor both the test
  # columns and the stored training columns with the union of levels, so
  # levels seen only in newdata never match a training value (distance = 1).
  for (col in names(x_df_test)) {
    if (is.factor(model$train_df[[col]])) {
      lv <- union(levels(model$train_df[[col]]), as.character(unique(x_df_test[[col]])))
      x_df_test[[col]]      <- factor(x_df_test[[col]],        levels = lv)
      model$train_df[[col]] <- factor(model$train_df[[col]],   levels = lv)
    } else if (is.character(x_df_test[[col]])) {
      x_df_test[[col]] <- as.factor(x_df_test[[col]])
    }
  }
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


#' Predict class probabilities for new observations.
#'
#' Probability of each class is estimated as the fraction of votes among the
#' k nearest neighbours (with Laplace smoothing +1 to avoid zero probabilities).
#'
#' @param model   A `cosmix_knn_gower` model returned by [train()].
#' @param newdata A data frame containing the predictor columns used at training.
#'
#' @return A numeric matrix (n_newdata × n_classes) of class probabilities,
#'   columns ordered as `model$classes`.
#'
#' @export
predict_proba_knn_gower <- function(model, newdata) {
  x_df_test <- newdata[, model$feature_names, drop = FALSE]

  # Same level-union trick as predict_knn_gower(): gower requires identical
  # factor levels in x and y; unseen levels get distance 1.
  for (col in names(x_df_test)) {
    if (is.factor(model$train_df[[col]])) {
      lv <- union(levels(model$train_df[[col]]), as.character(unique(x_df_test[[col]])))
      x_df_test[[col]]      <- factor(x_df_test[[col]],      levels = lv)
      model$train_df[[col]] <- factor(model$train_df[[col]], levels = lv)
    } else if (is.character(x_df_test[[col]])) {
      x_df_test[[col]] <- as.factor(x_df_test[[col]])
    }
  }

  k     <- model$k
  topn  <- gower_topn(x = x_df_test, y = model$train_df, n = k, weights = model$weights)
  n_test   <- ncol(topn$index)
  y_tr     <- model$y_train
  n_classes <- length(model$classes)

  probs <- matrix(0, nrow = n_test, ncol = n_classes)
  for (i in seq_len(n_test)) {
    nn <- topn$index[, i]
    nn <- nn[!is.na(nn)]
    probs[i, ] <- (tabulate(y_tr[nn], nbins = n_classes) + 1) / (length(nn) + n_classes)
  }

  colnames(probs) <- model$classes
  probs
}


#' Binary cross-entropy loss of a cosmix_knn_gower model.
#'
#' Binary target is class "2" vs. classes "0"/"1"; the predicted probability
#' is the (Laplace-smoothed) P(class 2) from [predict_proba_knn_gower()].
#' Interface identical to `cosmix$models$glmnet$cross_entropy()`.
#'
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#' @param eps Small value used to clip probabilities away from 0 and 1.
#' @export
cross_entropy <- function(model, newdata, newy, subset = NULL, eps = 1e-15) {
  if (!is.null(subset)) {
    newdata <- newdata[subset, , drop = FALSE]
    newy    <- newy[subset]
  }
  binary_cross_entropy(newy, prob_class2(predict_proba_knn_gower(model, newdata)), eps = eps)
}


#' Classification accuracy of a cosmix_knn_gower model.
#'
#' @param model    A `cosmix_knn_gower` model.
#' @param newdata  A data frame of predictor columns.
#' @param newy     True labels (factor or character).
#' @param binarize If `TRUE`, evaluate the binary problem: truth is class "2"
#'   vs. classes "0"/"1"; prediction is "1" iff the (Laplace-smoothed)
#'   P(class 2) > 0.5, i.e. the same probability used by [cross_entropy()].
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

  if (binarize) {
    preds <- binarize_probs(prob_class2(predict_proba_knn_gower(model, newdata)))
    return(mean(preds == binarize_truth(newy)))
  }

  preds <- as.character(predict_knn_gower(model, newdata))
  mean(preds == as.character(newy))
}


#' Confusion matrix for a cosmix_knn_gower model.
#'
#' @param model    A `cosmix_knn_gower` model.
#' @param newdata  A data frame of predictor columns.
#' @param newy     True labels (factor or character).
#' @param binarize If `TRUE`, evaluate the binary problem: truth is class "2"
#'   vs. classes "0"/"1"; prediction is "1" iff P(class 2) > 0.5.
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

  if (binarize) {
    return(binary_confusion_matrix(newy, prob_class2(predict_proba_knn_gower(model, newdata))))
  }

  preds <- as.character(predict_knn_gower(model, newdata))
  truth <- factor(newy,  levels = model$classes)
  preds <- factor(preds, levels = model$classes)
  confusionMatrix(preds, truth)
}
