box::use(stats[predict])

#' Class-probability matrix [N x classes] of a cv.glmnet model.
#'
#' @param model A `cv.glmnet` object returned by [train()].
#' @param newx  Design matrix of new observations.
#' @param s     Lambda value (default "lambda.1se").
#'
#' @return Numeric matrix [N x classes] with class-named columns.
#' @export
predict_proba <- function(model, newx, s) {
  # cv.glmnet returns [N x classes x lambda]; with one s, drop lambda.
  probs <- predict(model, newx = newx, s = s, type = "response")
  matrix(probs[, , 1L], nrow = dim(probs)[1L], dimnames = dimnames(probs)[1:2])
}
