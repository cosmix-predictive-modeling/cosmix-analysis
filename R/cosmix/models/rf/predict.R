box::use(./utils[prepare_x])
# Load ranger so S3 dispatch of stats::predict finds predict.ranger.
box::use(ranger)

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
