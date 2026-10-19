box::use(./utils[prepare_nb_data, impute_nb_data], stats[...])
box::use(../binary[binarize_truth, prob_class2, binarize_probs,
                   binary_cross_entropy, binary_confusion_matrix])

prepare_newdata <- function(model, newdata) {
  newdata_prep <- prepare_nb_data(model$formula, newdata, template = model$X_train)
  newdata_prep <- impute_nb_data(newdata_prep, X_train = model$X_train)
  newdata_prep[, model$features, drop = FALSE]
}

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
  predict(model$model, newdata = prepare_newdata(model, newdata))
}


#' Predict class probabilities for new observations.
#'
#' @return A numeric matrix [N x classes] with class-label column names.
#'
#' @export
predict_proba_nb <- function(model, newdata) {
  as.matrix(predict(model$model, newdata = prepare_newdata(model, newdata), type = "prob"))
}


#' Classification accuracy of a cosmix_naivebayes model.
#'
#' @param model   A `"cosmix_naivebayes"` object.
#' @param newdata A data frame for the evaluation set.
#' @param newy    True response vector (factor or character).
#' @param binarize If TRUE, evaluate the binary problem: truth is class "2"
#'   vs. classes "0"/"1"; prediction is "1" iff P(class 2) > 0.5.
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#'
#' @export
accuracy <- function(model, newdata, newy, binarize = FALSE, subset = NULL) {
  if (!is.null(subset)) {
    newdata <- newdata[subset, , drop = FALSE]
    newy    <- newy[subset]
  }
  if (binarize) {
    preds <- binarize_probs(prob_class2(predict_proba_nb(model, newdata)))
    return(mean(preds == binarize_truth(newy)))
  }
  preds <- as.character(predict_nb(model, newdata))
  mean(preds == as.character(newy))
}


#' Confusion matrix (via caret) for a cosmix_naivebayes model.
#'
#' @param model   A `"cosmix_naivebayes"` object.
#' @param newdata A data frame for the evaluation set.
#' @param newy    True response vector (factor or character).
#' @param binarize If TRUE, evaluate the binary problem: truth is class "2"
#'   vs. classes "0"/"1"; prediction is "1" iff P(class 2) > 0.5.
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
  if (binarize) {
    return(binary_confusion_matrix(newy, prob_class2(predict_proba_nb(model, newdata))))
  }
  preds <- as.character(predict_nb(model, newdata))
  confusionMatrix(as.factor(preds), as.factor(newy))
}


#' Binary cross-entropy loss of a cosmix_naivebayes model.
#'
#' Binary target is class "2" vs. classes "0"/"1"; the predicted probability
#' is the posterior P(class 2).
#'
#' @param model   A `"cosmix_naivebayes"` object.
#' @param newdata A data frame for the evaluation set.
#' @param newy    True response vector (factor or character).
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#' @param eps Small value used to clip probabilities away from 0 and 1.
#'
#' @export
cross_entropy <- function(model, newdata, newy, subset = NULL, eps = 1e-15) {
  if (!is.null(subset)) {
    newdata <- newdata[subset, , drop = FALSE]
    newy    <- newy[subset]
  }
  binary_cross_entropy(newy, prob_class2(predict_proba_nb(model, newdata)), eps = eps)
}
