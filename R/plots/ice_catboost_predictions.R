# ICE (Individual Conditional Expectation) curves for the trained CatBoost model.
#
# For every observation in the pooled train+test reference set, this script
# predicts the class probabilities while varying the acute PAF (`paf_acute`,
# min-max scaled to the training range) over a common grid in [0, 1].
# All other predictors are held at their observed values: `paf_acute` is the
# only exposure-related predictor in the final dataset, so no other variable
# needs to change.
#
# Requires the project `cosmix` box module loaded in the session
# (.Rprofile: box::use(R/cosmix)) and the trained CatBoost model in exports/.
#
# Output: exports/ice_catboost_predictions_<STAMP>.rds
# Run this BEFORE R/ice_catboost_plots.R.

# ----------------------------- Configurable parameters ---------------------

STAMP            <- format(Sys.Date(), "%Y%m%d")
GRID_N           <- 51          # grid size, includes endpoints 0 and 1
GRID_MIN         <- 0
GRID_MAX         <- 1
GRID_BATCH       <- 10          # grid points predicted per pool (memory control)
PROB_TOL         <- 1e-6        # tolerance for the "probabilities sum to 1" check
OUT_FILE         <- sprintf("exports/ice_catboost_predictions_%s.rds", STAMP)

# ----------------------------- Load model and data -------------------------

data_train     <- cosmix$data_train
data_train_raw <- cosmix$data_train_raw
data_test      <- cosmix$data_test

fit <- readRDS("exports/catboost_fit_20261007.rds")
catboost::catboost.restore_handle(fit$model)

y_col  <- "effect_class"
x_cols <- setdiff(names(data_train), y_col)

# ----------------------------- Reference set (train + test) ----------------
# Row order is preserved by preprocess(), so raw identifiers (case_id,
# reference_id) align positionally with the processed frames. The test raw
# frame is reconstructed deterministically by re-running split() (seed 840).

# Rebuild the raw test split deterministically (same code and seed 840 as
# cosmix.data::split) to recover case_id / reference_id for the test rows.
box::use(
  cosmix.data[cosmix_cases],
  dplyr[filter, summarise, arrange, desc, slice_sample, .data],
  withr[with_seed]
)

test_raw <- with_seed(840, {
  test_refs <- cosmix_cases |>
    summarise(
      n_combinations = dplyr::n_distinct(pesticide, endpoint),
      .by = reference_id
    ) |>
    arrange(rnorm(dplyr::n())) |>
    filter(cumsum(n_combinations) <= 250) |>
    with(reference_id)

  cosmix_cases |> filter(.data$reference_id %in% test_refs)
})
stopifnot(
  nrow(data_train) == nrow(data_train_raw),
  nrow(data_test)  == nrow(test_raw),
  all(data_train$pesticide == data_train_raw$pesticide),
  all(data_train$endpoint  == data_train_raw$endpoint),
  all(data_test$pesticide  == test_raw$pesticide),
  all(data_test$endpoint   == test_raw$endpoint),
  all(data_test$effect_class == test_raw$effect_class)
)

reference <- rbind(
  data_train_raw[, c("case_id", "reference_id")],
  test_raw[,       c("case_id", "reference_id")]
)

ref_df <- rbind(
  transform(data_train, split = "train"),
  transform(data_test,  split = "test")
)
ref_df$row_id       <- paste(ref_df$split, seq_len(nrow(ref_df)), sep = "_")
ref_df$case_id      <- reference$case_id
ref_df$reference_id <- reference$reference_id

cat(sprintf(
  "Reference set: %d observations (%d train, %d test), %d pesticides, %d references\n",
  nrow(ref_df),
  sum(ref_df$split == "train"), sum(ref_df$split == "test"),
  nrow(unique(ref_df["pesticide"])),
  length(unique(ref_df$reference_id))
))

# ----------------------------- Prepare for CatBoost ------------------------

train_prepared <- cosmix$models$catboost$prepare_data(data_train, y_col, x_cols)
factor_levels  <- cosmix$models$catboost$get_factor_levels(train_prepared, x_cols)

# The pooled frame is prepared once with the training factor levels (same
# alignment used for the test set during training).
comb_prepared <- cosmix$models$catboost$prepare_data(
  ref_df, y_col, x_cols, factor_levels = factor_levels
)

# ----------------------------- ICE grid ------------------------------------

paf_grid <- seq(GRID_MIN, GRID_MAX, length.out = GRID_N)
stopifnot(paf_grid[1] == GRID_MIN, paf_grid[length(paf_grid)] == GRID_MAX)

n_obs <- nrow(comb_prepared)
n_cls <- nlevels(train_prepared$y)
cls   <- levels(train_prepared$y)   # expected c("0", "1", "2")

# Result container: one long data frame over (row_id x grid point)
ice <- ref_df[rep(seq_len(n_obs), times = GRID_N), , drop = FALSE]
ice$paf_grid   <- rep(paf_grid, each = n_obs)
ice$p_observed <- rep(ref_df$paf_acute, times = GRID_N)
ice$p_0 <- NA_real_; ice$p_1 <- NA_real_; ice$p_2 <- NA_real_

# ----------------------------- Batched predictions -------------------------
# One CatBoost pool per chunk of grid points. Each pool repeats every
# observation once per grid point in the chunk, with only `paf_acute` changed.

n_fail <- 0L
for (lo in seq(1L, GRID_N, by = GRID_BATCH)) {
  hi <- min(lo + GRID_BATCH - 1L, GRID_N)
  g  <- paf_grid[lo:hi]

  X_chunk <- comb_prepared[rep(seq_len(n_obs), times = length(g)), x_cols, drop = FALSE]
  X_chunk$paf_acute <- rep(g, each = n_obs)

  pool  <- catboost::catboost.load_pool(X_chunk, label = NULL)
  probs <- cosmix$models$catboost$predict_proba_catboost(fit$model, pool, train_prepared$y)
  colnames(probs) <- cls
  # The matrix stacks grid points down its rows (n_obs rows per grid point),
  # so reshape to (n_obs x n_grid x n_class).
  dim(probs) <- c(n_obs, length(g), n_cls)

  for (j in seq_along(g)) {
    idx_row <- (lo - 1L + j - 1L) * n_obs + seq_len(n_obs)
    for (k in seq_along(cls)) {
      ice[[paste0("p_", cls[k])]][idx_row] <- probs[, j, k]
    }
  }

  if (any(!is.finite(probs))) {
    n_fail <- n_fail + sum(!is.finite(probs))
    warning(sprintf(
      "%d non-finite probability entries at grid points %s",
      sum(!is.finite(probs)), paste(g, collapse = ", ")
    ))
  }
  cat(sprintf("  grid points %d-%d / %d done\n", lo, hi, GRID_N))
}

# Flag invalid scenarios explicitly (non-finite probabilities or probabilities
# not summing to 1). They are kept in the output so that any exclusion is
# visible, never silent.
p_sum <- ice$p_0 + ice$p_1 + ice$p_2
ice$valid <- is.finite(p_sum) & abs(p_sum - 1) <= PROB_TOL &
  is.finite(ice$p_0) & is.finite(ice$p_1) & is.finite(ice$p_2)
n_invalid_rows <- sum(!ice$valid)
if (n_invalid_rows > 0) {
  warning(sprintf(
    "%d (observation x grid point) scenarios invalid; flagged via `valid = FALSE` in the output",
    n_invalid_rows
  ))
} else {
  cat("All scenarios valid: probabilities finite and summing to 1.\n")
}

ice$effect_class <- factor(ice$effect_class, levels = cls)

if (!dir.exists("exports")) dir.create("exports")
saveRDS(ice, OUT_FILE)
cat(sprintf("Saved %s (%.1f MB)\n", OUT_FILE, file.size(OUT_FILE) / 1e6))
