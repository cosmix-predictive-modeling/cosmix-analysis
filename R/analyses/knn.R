# ── Data preparation ──────────────────────────────────────────────────────────

data_train <- cosmix$data_train
data_test  <- cosmix$data_test
y_train    <- data_train$effect_class
y_test     <- data_test$effect_class

fml <- effect_class ~ .

foldid <- cosmix$make_pesticide_folds(data_train)

EXPORT_FILENAME <- "exports/knn.rds"

# ── Model fit ─────────────────────────────────────────────────────────────────

if (!file.exists(EXPORT_FILENAME)) {
  mod <- cosmix$models$knn$train(
    data       = data_train,
    formula    = fml,
    y          = data_train$effect_class,
    # 1-D grid: 0 (feature exclusion) + 29 log-spaced values [0.01, 10].
    # Widen the upper bound or add more points for a more thorough search.
    grid_1d    = c(0, exp(seq(log(0.01), log(10), length.out = 29L))),
    kmax       = 60L,
    n_passes   = 4L,
    n_restarts = 1L,
    foldid     = foldid,
    seed       = 840L,
    verbose    = TRUE
  )
  saveRDS(mod, EXPORT_FILENAME)
} else {
  mod <- readRDS(EXPORT_FILENAME)
}

# ── Evaluation ────────────────────────────────────────────────────────────────

probs_train <- cosmix$models$knn$predict_proba_knn_gower(mod, data_train)
probs_test  <- cosmix$models$knn$predict_proba_knn_gower(mod, data_test)

# In-sample (overfitting check) and test report: all metrics + both confusion
# matrices (ternary and binary).
cosmix$evaluation$evaluate_predictions(probs_train, y_train)
cosmix$evaluation$evaluate_predictions(probs_test,  y_test)

# Direct vs indirect effects
idx_direct <- data_test$effect_type == "direct"
cosmix$evaluation$evaluate_predictions(probs_test[idx_direct, ],  y_test[idx_direct])
cosmix$evaluation$evaluate_predictions(probs_test[!idx_direct, ], y_test[!idx_direct])

# ── Inspect selected hyperparameters ──────────────────────────────────────────

cat("k =", mod$k, "\n")
kept <- sort(mod$weights_norm[mod$weights_norm > 0], decreasing = TRUE)
print(round(kept, 4))

# ── CV accuracy curve across k ────────────────────────────────────────────────

plot(mod$cv_acc_per_k, type = "b", pch = 19,
     xlab = "k", ylab = "Mean CV accuracy",
     main = "knn_v2: CV accuracy by number of neighbours")
abline(v = mod$k, col = "steelblue", lty = 2)
