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

  mm <- withr::with_options(
    list(na.action = "na.pass"),
    sparse.model.matrix(formula, data = data)
  )

  has_intercept <- "(Intercept)" %in% colnames(mm)
  res <- if (has_intercept) mm[, colnames(mm) != "(Intercept)", drop = FALSE] else mm

  # When the formula has no intercept (~ 0 + ...), the caller is requesting
  # full one-hot encoding. R's model.matrix still drops one reference level
  # per factor even without an intercept, so we restore those columns here.
  # This makes all inter-category L2 distances equal (sqrt(2)), whereas
  # dummy coding creates an asymmetry where the reference category appears
  # closer to every other level (distance = 1 vs sqrt(2)).
  if (!has_intercept) {
    res <- .restore_reference_cols(res, formula, data)
  }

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


# Internal: restore the one reference-category column that R drops per factor
# when ~ 0 + ... is used.  The reference indicator is simply
# 1 - rowSums(all other indicators for that factor).
.restore_reference_cols <- function(mm, formula, data) {
  box::use(Matrix[Matrix])

  vars <- attr(stats::terms(formula), "term.labels")

  for (var in vars) {
    x <- data[[var]]
    if (!is.factor(x) && !is.character(x)) next
    lvls <- levels(as.factor(x))

    all_names    <- paste0(var, lvls)
    present_cols <- intersect(all_names, colnames(mm))
    missing_col  <- setdiff(all_names, colnames(mm))

    if (length(missing_col) != 1L) next  # already full OHE or unexpected

    # Reference indicator = 1 minus the sum of all other level indicators.
    # NAs propagate naturally: a row with NA in the factor has all-NA
    # indicator columns, so rowSums returns NA and 1 - NA = NA. Correct.
    ref_vals <- 1 - Matrix::rowSums(mm[, present_cols, drop = FALSE])
    ref_col  <- Matrix(as.numeric(ref_vals), nrow = nrow(mm), ncol = 1L, sparse = TRUE)
    colnames(ref_col) <- missing_col

    # Insert immediately before the first column of this factor's block.
    first_pos <- min(match(present_cols, colnames(mm)))
    before    <- if (first_pos > 1L) mm[, seq_len(first_pos - 1L), drop = FALSE] else NULL
    after     <- mm[, first_pos:ncol(mm), drop = FALSE]
    mm        <- if (is.null(before)) cbind(ref_col, after) else cbind(before, ref_col, after)
  }

  mm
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
