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


#' Binary cross-entropy loss of a cosmix_naivebayes model.
#'
#' Collapses all non-"0" classes into binary class "1" and computes
#' cross-entropy from the predicted posterior probabilities.
#'
#' @param model   A `"cosmix_naivebayes"` object.
#' @param newdata A data frame for the evaluation set.
#' @param newy    True response vector (factor or character).
#' @param subset Integer index vector to restrict evaluation to a subset of
#'   rows (e.g. \code{cosmix$test_seen_idx}). NULL uses all rows.
#' @param eps Small value used to clip probabilities away from 0 and 1.
#'
#' @export
cross_entropy <- function(
  model,
  newdata,
  newy,
  subset = NULL,
  eps = 1e-15
) {

  if (!is.null(subset)) {
    newdata <- newdata[subset, , drop = FALSE]
    newy    <- newy[subset]
  }

  # Apply the same preparation used during prediction
  newdata_prep <- prepare_nb_data(
    model$formula,
    newdata,
    template = model$X_train
  )

  newdata_prep <- impute_nb_data(
    newdata_prep,
    X_train = model$X_train
  )

  # Multiclass posterior probabilities
  probs <- predict(
    model$model,
    newdata = newdata_prep[, model$features, drop = FALSE],
    type = "prob"
  )

  probs <- as.matrix(probs)

  # Binary true response:
  # 0 = no effect
  # 1 = any non-zero class
  y_bin <- as.integer(as.character(newy) != "0")

  # Collapse multiclass probabilities
  p_effect <- 1 - probs[, "0"]

  # Protect against log(0)
  p_effect <- pmax(
    pmin(p_effect, 1 - eps),
    eps
  )

  # Binary cross-entropy / log loss
  -mean(
    y_bin * log(p_effect) +
      (1 - y_bin) * log(1 - p_effect)
  )
}