UNSEEN_LEVEL <- ".unseen"

#' Build a sparse model matrix, optionally aligned to a training template.
#'
#' Categorical predictors are one-hot encoded with *all* levels (no reference
#' level), which is the natural coding for penalised regression: the penalty
#' does not depend on an arbitrary baseline, and an all-zero block means
#' "no level-specific effect".
#'
#' Without `template` (training data), the factor levels of every categorical
#' predictor are recorded in `attr(result, "xlevels")`.
#'
#' With `template` (typically the training design matrix), categorical
#' predictors are re-encoded using the training levels stored on the template,
#' so that each level maps to the same column as in training regardless of
#' which levels happen to be present in `data`. Levels never seen in training
#' are mapped to a placeholder whose columns are dropped, i.e. they get zeros
#' on all dummies of that factor (and its interactions). Finally, the result
#' is column-aligned to the template (missing columns zero-filled, extra
#' columns dropped).
#'
#' @export
create_model_matrix <- function(formula, data, template = NULL) {
  box::use(Matrix[sparse.model.matrix, Matrix], stats[setNames])

  vars <- intersect(all.vars(formula[[3]]), names(data))
  if ("." %in% all.vars(formula[[3]]))
    vars <- setdiff(names(data), all.vars(formula[[2]]))

  is_cat <- vapply(data[vars], \(x) is.character(x) || is.factor(x) || is.logical(x), logical(1))
  cat_vars <- vars[is_cat]

  if (is.null(template)) {
    xlevels <- lapply(setNames(cat_vars, cat_vars), \(v) {
      x <- data[[v]]
      if (is.factor(x)) levels(droplevels(x)) else sort(unique(as.character(x[!is.na(x)])))
    })
  } else {
    xlevels <- attr(template, "xlevels")
    if (is.null(xlevels))
      stop("`template` has no \"xlevels\" attribute; rebuild it with create_model_matrix().")
  }

  for (v in cat_vars) {
    x  <- as.character(data[[v]])
    lv <- xlevels[[v]]
    if (is.null(lv)) stop("No training levels recorded for variable `", v, "`.")
    x[!is.na(x) & !x %in% lv] <- UNSEEN_LEVEL
    data[[v]] <- factor(x, levels = c(lv, if (any(x == UNSEEN_LEVEL, na.rm = TRUE)) UNSEEN_LEVEL))
  }

  # Single-level factors cannot take contrasts; they carry no information anyway
  contrasts_arg <- lapply(
    setNames(cat_vars, cat_vars)[vapply(cat_vars, \(v) nlevels(data[[v]]) > 1, logical(1))],
    \(v) stats::contrasts(data[[v]], contrasts = FALSE)
  )

  res <- withr::with_options(
    list(na.action = "na.pass"),
    sparse.model.matrix(formula, data = data, contrasts.arg = contrasts_arg)
  )
  res <- res[, colnames(res) != "(Intercept)", drop = FALSE]

  if (is.null(template)) {
    attr(res, "xlevels") <- xlevels
    return(res)
  }

  missing_cols <- setdiff(colnames(template), colnames(res))

  if (length(missing_cols) > 0) {
    X_add <- Matrix(0, nrow = nrow(res), ncol = length(missing_cols), sparse = TRUE)
    colnames(X_add) <- missing_cols
    res <- cbind(res, X_add)
  }

  res <- res[, colnames(template), drop = FALSE]
  attr(res, "xlevels") <- xlevels
  res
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
