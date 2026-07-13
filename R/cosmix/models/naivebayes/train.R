#' Fit a Naive Bayes model via Recursive Feature Elimination (RFE).
#'
#' Wraps [caret::rfe()] using `method = "naive_bayes"` and `rfFuncs` for
#' feature ranking. RFE performs cross-validated feature selection and returns
#' the subset of features that maximises the chosen metric.
#'
#' @param X Dense or sparse model matrix (rows = observations).
#' @param y Factor or character response vector.
#' @param sizes Integer vector of feature subset sizes to evaluate.
#' @param nfolds Number of CV folds used inside [caret::rfeControl()].
#'   Ignored when `foldid` is supplied.
#' @param foldid Optional integer vector of length `nrow(X)` assigning each
#'   observation to a fold. When provided, it is converted to the `index` /
#'   `indexOut` format expected by [caret::rfeControl()], overriding `nfolds`.
#'   Use [cosmix$make_pesticide_folds()] to build a pesticide-aware assignment.
#' @param metric Performance metric used to select the optimal feature subset
#'   (e.g. `"Accuracy"` or `"Kappa"`).
#' @param seed Optional integer seed for reproducibility.
#'
#' @return A list of class `"cosmix_naivebayes"` containing the [caret::rfe()]
#'   profile and training parameters.
#'
#' @export
train <- function(X,
                  y,
                  sizes  = c(2, 4, 6, 8),
                  nfolds = 10,
                  foldid = NULL,
                  metric = "Accuracy",
                  seed   = 840) {
  box::use(caret[rfe, rfeControl, rfFuncs], withr[with_seed])

  X_dense  <- as.matrix(X)
  y_factor <- as.factor(y)

  withr::with_seed(seed, {

    ctrl <- if (is.null(foldid)) {
      rfeControl(functions = rfFuncs, method = "cv", number = nfolds)
    } else {
      k        <- max(foldid)
      index    <- lapply(seq_len(k), function(f) which(foldid != f))
      indexOut <- lapply(seq_len(k), function(f) which(foldid == f))
      rfeControl(functions = rfFuncs, method = "cv",
                 index = index, indexOut = indexOut)
    }

    rfe_profile <- rfe(
      x          = X_dense,
      y          = y_factor,
      sizes      = sizes,
      rfeControl = ctrl,
      metric     = metric,
      method     = "naive_bayes"
    )

    structure(
      list(
        rfe_profile = rfe_profile,
        classes     = levels(y_factor),
        sizes       = sizes,
        nfolds      = nfolds,
        metric      = metric
      ),
      class = "cosmix_naivebayes"
    )
  })
}
