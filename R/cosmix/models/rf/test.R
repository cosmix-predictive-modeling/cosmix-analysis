box::use(./utils[prepare_x])
box::use(../binary[binarize_truth, prob_class2, binarize_probs,
                   binary_cross_entropy, binary_confusion_matrix])


#' Class-probability matrix [N x classes] for new observations.
#'
#' Unseen pesticides map to the UNK level; see [prepare_x()].
#'
#' @param model   A `cosmix_rf` object returned by [train()].
#' @param newdata Data frame containing `model$x_cols`.
#'
#' @export
predict_proba_rf <- function(model, newdata) {
  box::use(stats[predict])
  x <- prepare_x(newdata, model$x_cols, model$levels,
                 model$unk_cols, model$unk_token, unk_prob = 0)
  probs <- predict(model$model, x)$predictions
  probs[, model$classes, drop = FALSE]
}


#' Predicted class labels (argmax of the forest's class probabilities).
#'
#' @export
predict_rf <- function(model, newdata) {
  probs <- predict_proba_rf(model, newdata)
  factor(colnames(probs)[max.col(probs, ties.method = "first")], levels = model$classes)
}


#' Classification accuracy of a cosmix_rf model.
#'
#' @param model    A `cosmix_rf` model.
#' @param newdata  Data frame of predictors.
#' @param newy     True labels.
#' @param binarize If TRUE, evaluate the binary problem: truth is class "2"
#'   vs. classes "0"/"1"; prediction is "1" iff P(class 2) > 0.5.
#' @param subset   Optional row index (integer or logical) to restrict
#'   evaluation, e.g. `cosmix$test_seen_idx`.
#'
#' @export
accuracy <- function(model, newdata, newy, binarize = FALSE, subset = NULL) {
  if (!is.null(subset)) {
    newdata <- newdata[subset, , drop = FALSE]
    newy    <- newy[subset]
  }

  if (binarize) {
    preds <- binarize_probs(prob_class2(predict_proba_rf(model, newdata)))
    return(mean(preds == binarize_truth(newy)))
  }

  mean(as.character(predict_rf(model, newdata)) == as.character(newy))
}


#' Confusion matrix for a cosmix_rf model (caret `confusionMatrix`).
#'
#' @inheritParams accuracy
#'
#' @export
confusion_matrix <- function(model, newdata, newy, binarize = FALSE, subset = NULL) {
  box::use(caret[confusionMatrix])

  if (!is.null(subset)) {
    newdata <- newdata[subset, , drop = FALSE]
    newy    <- newy[subset]
  }

  if (binarize) {
    return(binary_confusion_matrix(newy, prob_class2(predict_proba_rf(model, newdata))))
  }

  confusionMatrix(
    predict_rf(model, newdata),
    factor(as.character(newy), levels = model$classes)
  )
}


#' Binary cross-entropy (class "2" vs. "0"/"1") of a cosmix_rf model.
#'
#' @inheritParams accuracy
#' @param eps Small value used to clip probabilities away from 0 and 1.
#'
#' @export
cross_entropy <- function(model, newdata, newy, subset = NULL, eps = 1e-15) {
  if (!is.null(subset)) {
    newdata <- newdata[subset, , drop = FALSE]
    newy    <- newy[subset]
  }
  binary_cross_entropy(newy, prob_class2(predict_proba_rf(model, newdata)), eps = eps)
}
