box::use(stats[predict])

#' Classification accuracy of a cv.glmnet model.
#'
#' @export
accuracy <- function(model, newx, newy, s = "lambda.min") {
  preds <- predict(model, newx = newx, s = s, type = "class")
  mean(preds == newy)
}

#' Confusion matrix (via caret) for a cv.glmnet model.
#'
#' @export
confusion_matrix <- function(model, newx, newy, s = "lambda.min") {
  box::use(caret[confusionMatrix])
  preds <- predict(model, newx = newx, s = s, type = "class") |> as.factor()
  confusionMatrix(preds, as.factor(newy))
}
