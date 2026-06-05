#' Build a sparse model matrix, optionally aligned to a training template.
#'
#' When `template` is supplied (typically the training design matrix), the
#' result is column-aligned to it: missing columns are zero-filled and extra
#' columns are dropped. This ensures test matrices are compatible with a model
#' trained on `template`.
#'
#' @export
create_model_matrix <- function(formula, data, template = NULL) {
  box::use(Matrix[sparse.model.matrix, Matrix])
  
  res <- withr::with_options(
    list(na.action = "na.pass"),
    sparse.model.matrix(formula, data = data)[, -1]
    )

  if (is.null(template))
    return(res)

  missing_cols <- setdiff(colnames(template), colnames(res))

  if (length(missing_cols) > 0) {
    X_add <- Matrix(0, nrow = nrow(res), ncol = length(missing_cols), sparse = TRUE)
    colnames(X_add) <- missing_cols
    res <- cbind(res, X_add)
  }

  res[, colnames(template), drop = FALSE]
}


#' Impute missing values in matrix columns.
#'
#' Replaces missing values in `X` using column-wise replacement values computed
#' from `X_train`. If `X_train` is not supplied, replacement values are computed
#' from `X` itself. This is useful when imputing test data with values learned
#' from the training data.
#'
#' @param X A matrix-like object containing values to impute.
#' @param X_train Optional training matrix used to compute replacement values.
#'   If `NULL`, `X` is used.
#'
#' @return A matrix-like object with missing values replaced.
#'
#' @export
impute_na_columns <- function(X, X_train = NULL) {
  if (is.null(X_train))
    X_train <- X

  col_means <- Matrix::colMeans(X_train, na.rm = TRUE)

  if (inherits(X, "sparseMatrix")) {
    na_idx <- which(is.na(X@x))
    if (length(na_idx) > 0) {
      # Map each NA's position in @x (0-indexed) to its column (1-indexed)
      col_of_na <- findInterval(na_idx - 1L, X@p)
      X@x[na_idx] <- col_means[col_of_na]
    }
  } else {
    for (j in seq_len(ncol(X))) {
      na_rows <- is.na(X[, j])
      if (any(na_rows)) X[na_rows, j] <- col_means[j]
    }
  }

  X
}
