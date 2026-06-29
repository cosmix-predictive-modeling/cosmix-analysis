#' Fit an elastic-net multinomial model via cross-validation.
#'
#' A thin wrapper around [glmnet::cv.glmnet()] with the family and
#' type.measure fixed to "multinomial" / "class", matching the project
#' defaults. All other hyperparameters can be overridden.
#'
#' @param X Sparse or dense model matrix (rows = observations).
#' @param y Factor or character response vector.
#' @param alpha Elastic-net mixing parameter (0 = ridge, 1 = lasso).
#' @param nfolds Number of CV folds.
#' @param standardize Logical; standardize columns before fitting.
#' @param seed Optional integer seed for reproducibility.
#'
#' @return A `cv.glmnet` object.
#'
#' @export
train <- function(X, y, alpha = 1, nfolds = 10, standardize = TRUE, seed = 840) {
  box::use(glmnet[cv.glmnet], withr[with_seed])
  
  withr::with_seed(seed, {
    cv.glmnet(
    x            = X,
    y            = y,
    family       = "multinomial",
    alpha        = alpha,
    type.measure = "class",
    nfolds       = nfolds,
    standardize  = standardize
    )
    }
  )
}
