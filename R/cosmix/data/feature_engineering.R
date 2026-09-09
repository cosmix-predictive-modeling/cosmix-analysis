box::use(
  dplyr[mutate, select, any_of, case_when, coalesce],
  stats[median, var, cor, kruskal.test, chisq.test]
)

# Add your module import, as requested:
box::use(
  ./quantile_thresholds[get_quantile_thresholds],
  ./folds[make_pesticide_folds]
)
# This is a SUPERVISED preprocessing factory: refit it inside every downstream
# validation fold. Thresholds fitted using all training labels are not OOF
# features for that same training set. Test transforms never read test labels.

# Columns excluded by domain logic regardless of any statistical screening.
# These are identifiers or grouping variables that should not be used as
# predictive features (reference_id is used as a random effect, not a feature).
LOGICAL_EXCLUSIONS <- c(
  "casrn",
  # "reference_id",
  "effect_class_raw"
)

# ------------------------------------------------------------------------------
# Screening helpers — all take a *training* data frame and return column names
# to drop.  They never touch the target column.
# ------------------------------------------------------------------------------

#' Drop features with too many missing values
screen_missing <- function(data, target_col, max_missing_rate = 0.9) {
  cols <- setdiff(names(data), target_col)
  rates <- vapply(data[cols], function(x) mean(is.na(x)), numeric(1))
  names(rates)[rates > max_missing_rate]
}

#' Drop near-zero-variance features.
#'
#' For numeric columns: drop if variance is essentially zero.
#' For categorical columns: drop if one category dominates (freq_ratio) AND
#' there are very few unique values relative to sample size (unique_pct).
screen_nzv <- function(data, target_col,
                       freq_ratio_threshold = 20,
                       unique_pct_threshold = 0.05) {
  cols <- setdiff(names(data), target_col)
  is_nzv <- vapply(cols, function(col) {
    x <- data[[col]][!is.na(data[[col]])]
    if (length(x) == 0L) return(TRUE)
    if (is.numeric(x)) {
      return(var(x) < .Machine$double.eps)
    }
    tbl <- sort(table(x), decreasing = TRUE)
    if (length(tbl) <= 1L) return(TRUE)
    freq_ratio <- as.numeric(tbl[1]) / as.numeric(tbl[2])
    unique_pct <- length(tbl) / length(x)
    freq_ratio > freq_ratio_threshold && unique_pct < unique_pct_threshold
  }, logical(1))
  cols[is_nzv]
}

#' Drop features with a weak association with the target.
#'
#' Numeric features: Kruskal-Wallis eta-squared (H / (N - 1)).
#' Categorical features: Cramer's V derived from a chi-squared test.
#'
#' Thresholds are intentionally lenient defaults; treat them as a coarse filter
#' rather than a definitive selection criterion.
screen_low_association <- function(data, target_col,
                                   kw_eta2_threshold  = 0.01,
                                   cramers_v_threshold = 0.05) {
  y    <- data[[target_col]]
  cols <- setdiff(names(data), target_col)

  low_assoc <- character(0)
  for (col in cols) {
    x        <- data[[col]]
    complete <- !is.na(x) & !is.na(y)
    xc       <- x[complete]
    yc       <- y[complete]
    n        <- length(xc)
    if (n < 10L) next

    if (is.numeric(xc)) {
      kw <- tryCatch(kruskal.test(xc ~ yc), error = function(e) NULL)
      if (is.null(kw)) next
      # eta-squared: robust effect-size estimate for KW
      eta2 <- max((kw$statistic - length(unique(yc)) + 1) / (n - 1), 0)
      if (eta2 < kw_eta2_threshold) low_assoc <- c(low_assoc, col)
    } else {
      ct <- tryCatch(
        chisq.test(table(xc, yc), simulate.p.value = TRUE),
        error = function(e) NULL
      )
      if (is.null(ct)) next
      k  <- min(length(unique(xc)), length(unique(yc)))
      if (k <= 1L) next
      v  <- sqrt(ct$statistic / (n * (k - 1)))
      if (v < cramers_v_threshold) low_assoc <- c(low_assoc, col)
    }
  }
  low_assoc
}

#' Drop numeric features that are nearly perfectly collinear with another
#' numeric feature already retained (greedy, left-to-right ordering).
#'
#' This avoids e.g. keeping both `hu` and `hu_log` if one is redundant.
screen_collinear <- function(data, target_col, cor_threshold = 0.95) {
  box::use(stats[complete.cases])
  
  num_cols <- setdiff(
    names(data)[vapply(data, is.numeric, logical(1))],
    target_col
  )
  if (length(num_cols) < 2L) return(character(0))

  # Build complete-case correlation matrix
  mat   <- as.matrix(data[num_cols])
  mat   <- mat[complete.cases(mat), , drop = FALSE]
  cm    <- abs(cor(mat, use = "everything"))
  diag(cm) <- 0

  to_drop <- character(0)
  remaining <- num_cols
  for (col in num_cols) {
    if (col %in% to_drop) next
    # Among columns not yet dropped, flag those with high correlation to `col`
    partner_cors <- cm[col, setdiff(remaining, c(col, to_drop))]
    flagged      <- names(partner_cors)[partner_cors > cor_threshold]
    to_drop      <- c(to_drop, flagged)
  }
  to_drop
}

# ------------------------------------------------------------------------------
# Main preprocessing factory
# ------------------------------------------------------------------------------

#' Build a preprocessing function fitted to the training data.
#'
#' @param data_train         Training data frame (used to derive all
#'                           screening criteria).
#' @param target_col         Name of the response variable.
#' @param screen             Whether to run statistical feature screening.
#' @param max_missing_rate   Features with a higher missing rate are dropped.
#' @param freq_ratio_threshold,unique_pct_threshold
#'                           NZV thresholds (see `screen_nzv`).
#' @param kw_eta2_threshold  Minimum Kruskal-Wallis eta-squared to retain a
#'                           numeric feature.
#' @param cramers_v_threshold Minimum Cramer's V to retain a categorical feature.
#' @param normalize_numeric  If TRUE (default), min-max scale all retained
#'                           numeric (non-target) columns to \[0, 1\] using
#'                           training-set min/max.  This is learned from the
#'                           training data and applied identically to any
#'                           dataset passed to the returned function, so there
#'                           is no leakage.  Useful for distance-based models
#'                           (kNN) where unscaled numeric features dominate;
#'                           harmless for regularised linear models.
#' @param cor_threshold      Pairwise |r| above which the second feature in an
#'                           almost-collinear pair is dropped.
#' @export
make_preprocess_fn <- function(
    data_train,
    target_col            = "effect_class",
    screen                = TRUE,
    normalize_numeric     = FALSE,
    max_missing_rate      = 0.5,
    freq_ratio_threshold  = 20,
    unique_pct_threshold  = 0.05,
    kw_eta2_threshold     = 0.01,
    cramers_v_threshold   = 0.05,
    cor_threshold         = 0.95,
    threshold_probs       = seq(0, 1, by = 0.01)
) {

  # We may need the transformed training data both for screening and for
  # computing normalisation stats, so track it in a single variable.
  train_t <- NULL
  threshold_feature_names <- c("hu_log_threshold", "hu_log_minus_threshold")
  if (target_col %in% c("hu_log", threshold_feature_names)) {
    stop("target_col must not name a derived threshold feature or hu_log.")
  }

  base_transform <- function(data) {
    data |>
      mutate(
        hc50_ssdbuilder = case_when(
          pesticide_type == "herbicide" ~ pmin(hc50_chronic_ec50, hc50_chronic_ec10_noec, na.rm = TRUE),
          TRUE ~ coalesce(hc50_acute, hc50_chronic)
          ),
        hc50_ssdbuilder = ifelse(is.infinite(hc50_ssdbuilder), NA, hc50_ssdbuilder),
        
        hc50   = coalesce(hc50_ssdbuilder, hc50_perpest),
        
        hu     = concentration_ug_L / hc50,
        hu_log = log(hu)
      )
  }

  cols_to_drop <- LOGICAL_EXCLUSIONS

  if (screen) {
    train_t <- base_transform(data_train)  # nolint: object_overwrite

    # Exclude logical exclusions + target from all screening passes
    screen_data <- select(train_t, -any_of(c(LOGICAL_EXCLUSIONS, target_col)))
    screen_data[[target_col]] <- train_t[[target_col]]

    missing_cols  <- screen_missing(screen_data, target_col, max_missing_rate)
    nzv_cols      <- screen_nzv(
      select(screen_data, -any_of(missing_cols)),
      target_col, freq_ratio_threshold, unique_pct_threshold
    )
    
    
    report_dropped <- function(label, cols) {
      if (length(cols) > 0L)
        message(sprintf("[feature screening] %-20s dropped: %s",
                        label, paste(cols, collapse = ", ")))
    }
    
    # 
    # Avoid: potential mistake by screening variables with no marginal association,
    # but large association via interactions!
    # NB: If you want to re-enable this screening, you should also uncomment
    # several lines below!
    # 
    # low_assoc_cols <- screen_low_association(
    #   select(screen_data, -any_of(c(missing_cols, nzv_cols))),
    #   target_col, kw_eta2_threshold, cramers_v_threshold
    # )
    # report_dropped("low association",    low_assoc_cols)
    # 
    collinear_cols <- screen_collinear(
      select(screen_data, -any_of(c(
        missing_cols, 
        nzv_cols 
        #low_assoc_cols
        ))),
      target_col, cor_threshold
    )


    report_dropped("logical exclusions", LOGICAL_EXCLUSIONS)
    report_dropped("high missing",       missing_cols)
    report_dropped("near-zero variance", nzv_cols)
    
    report_dropped("collinear",          collinear_cols)

    cols_to_drop <- unique(c(
      cols_to_drop,
      missing_cols,
      nzv_cols,
      # low_assoc_cols,
      collinear_cols
    ))
  }

  # ---------------------------------------------------------------------------
  # Numeric normalisation — fitted on training data, applied to any dataset
  # ---------------------------------------------------------------------------
  # Learn numeric imputation values from training data only, after screening.
  # Keep the target untouched. All-missing retained columns have no median.
  if (is.null(train_t)) train_t <- base_transform(data_train)
  train_kept <- select(train_t, -any_of(c(cols_to_drop, target_col)))
  impute_cols <- names(train_kept)[vapply(train_kept, is.numeric, logical(1))]
  # hu_log is required for threshold fitting even if screening removes it
  # from the final predictor set. Impute it before adding the new features.
  impute_cols <- union(impute_cols, "hu_log")
  train_medians <- vapply(
    train_t[impute_cols], median, numeric(1), na.rm = TRUE
  )
  invalid_medians <- names(train_medians)[!is.finite(train_medians)]
  if (length(invalid_medians) > 0L) {
    stop(
      "Cannot learn a finite training median for: ",
      paste(invalid_medians, collapse = ", "),
      ". Remove these features or define an explicit fallback."
    )
  }

  impute_numeric <- function(data) {
    for (col in impute_cols) {
      if (!col %in% names(data)) {
        stop("Missing numeric feature required for imputation: ", col)
      }
      x <- data[[col]]
      x[is.na(x)] <- train_medians[[col]]
      data[[col]] <- x
    }
    data
  }

  # Fit optional scaling on the same imputed training values used by the model.
  train_t <- impute_numeric(train_t)

  # Learn the threshold table ONCE, using imputed TRAINING data only.
  threshold_table <- get_quantile_thresholds(
    data_train = train_t,
    foldid = make_pesticide_folds(train_t),
    target_col = target_col,
    probs = threshold_probs
  )

  add_threshold_features <- function(data) {
    # Assign by group without joins, preserving row count and order.
    # Keep identifiers here even if screening drops them from final output.
    data$hu_log_threshold <- NA_real_
    for (g in seq_len(nrow(threshold_table))) {
      rule <- threshold_table[g, , drop = FALSE]
      ii <- which(as.character(data$pesticide_type) == rule$pesticide_type &
                    as.character(data$endpoint) == rule$endpoint)
      data$hu_log_threshold[ii] <- rule$threshold
    }
    data$hu_log_minus_threshold <- data$hu_log - data$hu_log_threshold
    if (anyNA(data$hu_log_threshold)) {
      warning(sum(is.na(data$hu_log_threshold)),
              " rows lack an estimable training threshold (unseen group or insufficient CV support).")
    }
    data
  }
  # New features are added after screening and imputation, before scaling.
  # They are deliberately retained; do not screen away these requested features.
  cols_to_drop <- setdiff(cols_to_drop, threshold_feature_names)
  train_t <- add_threshold_features(train_t)

  num_scale <- NULL

  if (normalize_numeric) {
    if (is.null(train_t)) train_t <- base_transform(data_train)

    # Work on the columns that survive screening, excluding the target
    train_kept <- select(train_t, -any_of(c(cols_to_drop, target_col)))
    num_cols   <- names(train_kept)[vapply(train_kept, is.numeric, logical(1))]

    if (length(num_cols) > 0L) {
      col_min   <- vapply(train_kept[num_cols], min, numeric(1), na.rm = TRUE)
      col_max   <- vapply(train_kept[num_cols], max, numeric(1), na.rm = TRUE)
      # A threshold feature with no supported training group remains NA;
      # no train scaling range exists for it. Do not invent one from test.
      valid_scale <- is.finite(col_min) & is.finite(col_max)
      num_cols <- num_cols[valid_scale]
      col_min <- col_min[valid_scale]
      col_max <- col_max[valid_scale]
      col_range <- col_max - col_min
      # Constant columns should have been removed by NZV screening, but guard
      # against zero division just in case.
      col_range[col_range < .Machine$double.eps] <- 1

      num_scale <- list(cols = num_cols, min = col_min, range = col_range)
      message(sprintf(
        "[normalization] min-max scaled %d numeric column(s): %s",
        length(num_cols), paste(num_cols, collapse = ", ")
      ))
    }
  }

  preprocess <- function(data) {
    result <- data |>
      base_transform() |>
      # impute_numeric() |>
      add_threshold_features() |>
      select(-any_of(cols_to_drop))

    if (!is.null(num_scale)) {
      for (col in intersect(num_scale$cols, names(result))) {
        result[[col]] <- (result[[col]] - num_scale$min[[col]]) / num_scale$range[[col]]
      }
    }

    result
  }
  # Inspect fitted values without adding diagnostics or outcome summaries
  # to the model's predictor matrix.
  attr(preprocess, "thresholds") <- threshold_table
  preprocess
}
