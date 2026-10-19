#' Capture categorical levels from training data.
#'
#' Character, factor and named-character columns are treated as categorical.
#' Logical and numeric columns are left out (they are passed to ranger as-is).
#'
#' @param df     Training data frame.
#' @param x_cols Predictor column names.
#'
#' @return Named list mapping each categorical column to its sorted levels.
#'
#' @export
get_levels <- function(df, x_cols) {
  box::use(stats[setNames])
  is_cat <- vapply(x_cols, function(v) is.character(df[[v]]) || is.factor(df[[v]]), logical(1))
  cat_cols <- x_cols[is_cat]
  lapply(setNames(cat_cols, cat_cols), function(v) sort(unique(as.character(df[[v]]))))
}


#' Build the ranger predictor frame with a fixed factor universe.
#'
#' Levels come from training data only. How levels outside that universe are
#' handled depends on the column:
#'
#' * `unk_cols` (default `"pesticide"`): unseen levels map to `unk_token`.
#'   During training, `unk_prob` of the rows are also randomly relabelled to
#'   `unk_token` (same idea as the UNK masking in the nnet), so the forest
#'   learns how to score a pesticide it has never seen. With
#'   `respect.unordered.factors = "order"` the UNK level is placed by its own
#'   class profile instead of an arbitrary position.
#' * Other categorical columns: unseen levels become `NA` and are routed by
#'   ranger's native missing-value handling.
#'
#' @param df        Data frame to convert.
#' @param x_cols    Predictor column names.
#' @param levels    Output of [get_levels()] on the training data.
#' @param unk_cols  Columns that receive an UNK level.
#' @param unk_token Label of the UNK level.
#' @param unk_prob  Probability of masking a row to UNK (training only; use 0
#'   for prediction).
#'
#' @return A plain data.frame with `x_cols` ready for [ranger::ranger()].
#'
#' @export
prepare_x <- function(df, x_cols, levels,
                      unk_cols  = "pesticide",
                      unk_token = "<UNK>",
                      unk_prob  = 0) {
  box::use(stats[runif])

  out <- lapply(x_cols, function(v) {
    x <- df[[v]]

    if (v %in% names(levels)) {
      x  <- as.character(x)
      lv <- levels[[v]]
      if (v %in% unk_cols) {
        x[!is.na(x) & !(x %in% lv)] <- unk_token
        if (unk_prob > 0) x[runif(length(x)) < unk_prob] <- unk_token
        return(factor(x, levels = c(lv, unk_token)))
      }
      return(factor(x, levels = lv))
    }

    if (is.logical(x)) return(as.integer(x))
    as.numeric(x)
  })

  names(out) <- x_cols
  as.data.frame(out, stringsAsFactors = FALSE)
}
