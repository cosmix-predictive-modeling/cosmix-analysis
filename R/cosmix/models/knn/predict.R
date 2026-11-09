box::use(gower[gower_topn])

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
