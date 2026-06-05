box::use(Matrix[sparse.model.matrix, Matrix])

#' Build a sparse model matrix, optionally aligned to a training template.
#'
#' When `template` is supplied (typically the training design matrix), the
#' result is column-aligned to it: missing columns are zero-filled and extra
#' columns are dropped. This ensures test matrices are compatible with a model
#' trained on `template`.
#'
#' @export
create_model_matrix <- function(formula, data, template = NULL) {
  res <- sparse.model.matrix(formula, data = data)[, -1]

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
