#' Prepare a typed data frame for Naive Bayes.
#'
#' Categorical columns are kept as factors so that [naivebayes::naive_bayes()]
#' fits a proper categorical (multinomial) distribution per level — not
#' independent Bernoullis for each one-hot dummy, which would violate the
#' NB independence assumption for mutually-exclusive levels.
#'
#' When `template` is supplied (the training data frame), factor levels are
#' aligned to it so that test data uses the same encoding as training data.
#'
#' @param formula A formula whose RHS names the predictor columns.
#' @param data    A data frame.
#' @param template Optional data frame returned by a previous call without a
#'   template (i.e. the training data frame).
#'
#' @return A data frame with factor columns for categorical predictors and
#'   numeric columns for continuous predictors.
#' @export
prepare_nb_data <- function(formula, data, template = NULL) {
  box::use(stats[terms])
  pred_names <- attr(terms(formula, data = data), "term.labels")
  X <- data[, pred_names, drop = FALSE]

  for (col in names(X)) {
    if (is.character(X[[col]]) || is.logical(X[[col]]))
      X[[col]] <- as.factor(X[[col]])
  }

  # Align factor levels to template for test data
  if (!is.null(template)) {
    for (col in names(X)) {
      if (is.factor(X[[col]]) && is.factor(template[[col]]))
        X[[col]] <- factor(X[[col]], levels = levels(template[[col]]))
    }
  }

  X
}


#' Impute missing values in a typed data frame.
#'
#' Factors → mode (most frequent non-NA level); numerics → column mean.
#' Statistics are computed from `X_train` (or `X` itself if not supplied),
#' so training statistics can be reused when imputing test data.
#'
#' @param X       A data frame to impute.
#' @param X_train Optional training data frame used to compute replacement
#'   values. If `NULL`, `X` is used.
#'
#' @return A data frame with missing values replaced.
#' @export
impute_nb_data <- function(X, X_train = NULL) {
  if (is.null(X_train)) X_train <- X

  for (col in names(X)) {
    if (!anyNA(X[[col]])) next

    replacement <- if (is.factor(X_train[[col]])) {
      tbl <- table(X_train[[col]], useNA = "no")
      names(tbl)[which.max(tbl)]
    } else {
      mean(X_train[[col]], na.rm = TRUE)
    }

    X[[col]][is.na(X[[col]])] <- replacement
  }

  X
}
