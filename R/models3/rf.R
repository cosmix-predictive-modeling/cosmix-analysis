# ── Data preparation ──────────────────────────────────────────────────────────

data_train <- cosmix$data_train
data_test  <- cosmix$data_test
y_train    <- data_train$effect_class
y_test     <- data_test$effect_class

y_col  <- "effect_class"
x_cols <- setdiff(colnames(cosmix$data_train), y_col)

foldid <- cosmix$make_pesticide_folds(cosmix$data_train, n_folds = 10)

EXPORT_FILENAME <- "exports/rf.rds"


# ── Model fit (grid search + refit) ───────────────────────────────────────────

if (!file.exists(EXPORT_FILENAME)) {
  mod <- cosmix$models$rf$train(
    df       = cosmix$data_train,
    y_col    = y_col,
    x_cols   = x_cols,
    foldid   = foldid,
    mtry_grid          = c(2L, 3L, 4L, 6L, 8L, 12L),
    min_node_size_grid = c(1L, 5L, 10L, 20L, 50L),
    num_trees = 500L,
    unk_prob  = 0.10,
    select    = "mean_minus_sd",
    seed      = 840L
  )
  saveRDS(mod, EXPORT_FILENAME)
} else {
  mod <- readRDS(EXPORT_FILENAME)
}



# ── Evaluation ────────────────────────────────────────────────────────────────
# Test data is only touched here, after all tuning is done.
probs_train <- cosmix$models$rf$predict_proba_rf(mod, data_train)
probs_test  <- cosmix$models$rf$predict_proba_rf(mod, data_test)

# In-sample (overfitting check) and test report: all metrics + both confusion
# matrices (ternary and binary).
cosmix$evaluation$evaluate_predictions(probs_train, y_train)
cosmix$evaluation$evaluate_predictions(probs_test,  y_test)

# Direct vs indirect effects
idx <- data_test$effect_type == "direct"
cosmix$evaluation$evaluate_predictions(probs_test[idx, ],  y_test[idx])
cosmix$evaluation$evaluate_predictions(probs_test[!idx, ], y_test[!idx])
