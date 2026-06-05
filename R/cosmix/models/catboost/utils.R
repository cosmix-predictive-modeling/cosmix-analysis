#' Compute min-max scale parameters from a data frame.
#'
#' Records the min and max of each specified column in `df`. Pass the result
#' to [prepare_data()] so the same scaling is applied consistently across
#' training and test splits.
#'
#' @param df A data frame (typically the training set).
#' @param cols Character vector of column names to compute parameters for.
#'
#' @return A named list; each element is a list with `$min` and `$max`.
#'
#' @export
compute_scale_params <- function(df, cols) {
  box::use(stats[setNames])
  lapply(setNames(cols, cols), function(col) {
    list(min = min(df[[col]], na.rm = TRUE),
         max = max(df[[col]], na.rm = TRUE))
  })
}


#' Prepare a data frame for CatBoost.
#'
#' Applies the full preparation pipeline in the same order as the sandbox:
#' column selection → character-to-factor conversion → y column → optional
#' factor-level alignment → min-max scaling.
#'
#' @param df A raw data frame.
#' @param y_col Name of the outcome column.
#' @param x_cols Character vector of predictor column names.
#' @param scale_params Named list of scale parameters as returned by
#'   [compute_scale_params()].
#' @param scale_cols Character vector of column names to min-max scale.
#' @param factor_levels Optional named list of factor levels (from training
#'   data) used to align test/rare splits. If `NULL`, levels are inferred from
#'   `df` itself.
#'
#' @return A data frame with `x_cols`, the original `y_col`, and a new `y`
#'   factor column.
#'
#' @export
prepare_data <- function(df, y_col, x_cols, scale_params, scale_cols, factor_levels = NULL) {
  box::use(dplyr[select, mutate, across, all_of, .data])

  prepared <- df |>
    select(all_of(c(y_col, x_cols))) |>
    mutate(across(all_of(x_cols), \(x) if (is.character(x)) factor(x) else x)) |>
    mutate(y = factor(.data[[y_col]]))

  # Align factor levels to training data (equivalent to the sandbox's bind_rows alignment)
  if (!is.null(factor_levels)) {
    for (col in names(factor_levels)) {
      if (col %in% names(prepared) && is.factor(prepared[[col]])) {
        prepared[[col]] <- factor(prepared[[col]], levels = factor_levels[[col]])
      }
    }
  }

  # Min-max scaling
  for (col in scale_cols) {
    p <- scale_params[[col]]
    prepared[[col]] <- (prepared[[col]] - p$min) / (p$max - p$min)
  }

  prepared
}


#' Extract factor levels from a prepared data frame.
#'
#' Used to capture training-set factor levels and pass them to [prepare_data()]
#' for test/rare splits, ensuring a consistent factor universe across splits.
#'
#' @param df A prepared data frame (output of [prepare_data()]).
#' @param cols Column names to inspect.
#'
#' @return A named list mapping each factor column to its levels.
#'
#' @export
get_factor_levels <- function(df, cols) {
  box::use(stats[setNames])
  factor_cols <- cols[sapply(cols, function(col) is.factor(df[[col]]))]
  lapply(setNames(factor_cols, factor_cols), function(col) levels(df[[col]]))
}


#' Compute inverse-frequency class weights.
#'
#' @param y A factor response vector.
#'
#' @return A named numeric vector of weights ordered by `levels(y)`.
#'
#' @export
compute_class_weights <- function(y) {
  class_counts  <- table(y)
  class_weights <- as.numeric(sum(class_counts) / (length(class_counts) * class_counts))
  names(class_weights) <- names(class_counts)
  as.numeric(class_weights[levels(y)])
}


#' Build a CatBoost pool.
#'
#' @param X_df   Data frame of predictors (factor columns for categoricals).
#' @param y      Response vector (factor).
#' @param cat_features 0-based integer indices of categorical columns, or
#'   `NULL` (default, matching the sandbox where `cat_features` is commented
#'   out).
#'
#' @return A CatBoost pool object.
#'
#' @export
make_pool <- function(X_df, y, cat_features = NULL) {
  box::use(catboost[catboost.load_pool])
  catboost.load_pool(
    data         = X_df,
    label        = y,
    cat_features = cat_features
  )
}
