box::use(./utils[prepare_nb_data, impute_nb_data], stats[...])

binarize <- function(x) ifelse(x == "0", "0", "1")

#' Predict class labels for new observations.
#'
#' The raw data frame is prepared internally using the formula and training
#' data stored in the model: factor levels are aligned to training levels and
#' missing values are imputed from training statistics before prediction.
#'
#' @param model   A `"cosmix_naivebayes"` object returned by [train()].
#' @param newdata A data frame with the same predictor columns used at
#'   training time (response column is ignored if present).
#'
#' @return A factor of predicted class labels.
#'
#' @export
predict_nb <- function(model, newdata) {
  newdata_prep <- prepare_nb_data(model$formula, newdata, template = model$X_train)
  newdata_prep <- impute_nb_data(newdata_prep, X_train = model$X_train)
  predict(model$model, newdata = newdata_prep[, model$features, drop = FALSE])
}


#' Classification accuracy of a cosmix_naivebayes model.
#'
#' @param model   A `"cosmix_naivebayes"` object.
#' @param newdata A data frame for the evaluation set.
#' @param newy    True response vector (factor or character).
#' @param binarize If TRUE, collapse all non-"0" classes to "1" before
#'   evaluating (binary effect vs. no-effect).
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#'
#' @export
accuracy <- function(model, newdata, newy, binarize = FALSE, subset = NULL) {
  if (!is.null(subset)) {
    newdata <- newdata[subset, , drop = FALSE]
    newy    <- newy[subset]
  }
  preds <- as.character(predict_nb(model, newdata))
  if (binarize) {
    preds <- binarize(preds)
    newy  <- binarize(as.character(newy))
  }
  mean(preds == as.character(newy))
}


#' Confusion matrix (via caret) for a cosmix_naivebayes model.
#'
#' @param model   A `"cosmix_naivebayes"` object.
#' @param newdata A data frame for the evaluation set.
#' @param newy    True response vector (factor or character).
#' @param binarize If TRUE, collapse all non-"0" classes to "1" before
#'   evaluating (binary effect vs. no-effect).
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#'
#' @export
confusion_matrix <- function(model, newdata, newy, binarize = FALSE, subset = NULL) {
  box::use(caret[confusionMatrix])
  if (!is.null(subset)) {
    newdata <- newdata[subset, , drop = FALSE]
    newy    <- newy[subset]
  }
  preds <- as.character(predict_nb(model, newdata))
  if (binarize) {
    preds <- binarize(preds)
    newy  <- binarize(as.character(newy))
    confusionMatrix(factor(preds), factor(newy), positive = "1")
  } else {
    confusionMatrix(as.factor(preds), as.factor(newy))
  }
}
