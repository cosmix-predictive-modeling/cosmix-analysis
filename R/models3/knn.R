# ── Data ──────────────────────────────────────────────────────────────────────

data_train <- cosmix$data_train
data_test  <- cosmix$data_test

# ── Formula ───────────────────────────────────────────────────────────────────
# Each term gets its own Gower weight. No OHE needed — mixed types are handled
# natively. Include a generous feature set; the grid search will zero-out any
# features that don't help.

fml <- effect_class ~ .

# ── Pesticide-aware CV folds ───────────────────────────────────────────────────
foldid <- cosmix$make_pesticide_folds(data_train)

# ── Train (grid search) ───────────────────────────────────────────────────────
# weight_values: candidate weights tried for each feature in turn.
#   - 0  removes the feature entirely (implicit feature selection)
#   - Values on a log scale (1, 3, 9, 27) give well-spaced relative magnitudes
# n_passes: coordinate-wise passes; 3 is usually enough for convergence.

# mod <- cosmix$models$knn_gower$train_v3(
#   data       = data_train,
#   formula    = fml,
#   y          = data_train$effect_class,
#   # 1-D grid: 0 (feature exclusion) + 29 log-spaced values [0.01, 10].
#   # Widen the upper bound or add more points for a more thorough search.
#   grid_1d    = c(0, exp(seq(log(0.01), log(10), length.out = 29L))),
#   kmax       = 60L,
#   n_passes   = 4L,
#   n_restarts = 1L,
#   foldid     = foldid,
#   seed       = 840L,
#   verbose    = TRUE
# )

# # ── Inspect selected hyperparameters ──────────────────────────────────────────


# saveRDS(mod, "exports/knn_20261006.rds")

mod <- readRDS("exports/knn_20261006.rds")

cat("k =", mod$k, "\n")


# Features kept (non-zero weight) sorted by importance
kept <- sort(mod$weights_norm[mod$weights_norm > 0], decreasing = TRUE)
print(round(kept, 4))

# ── Evaluate (unified evaluation module) ──────────────────────────────────────

probs_train <- cosmix$models$knn_gower$predict_proba_knn_gower(mod, data_train)
probs_test  <- cosmix$models$knn_gower$predict_proba_knn_gower(mod, data_test)
y_train     <- data_train$effect_class
y_test      <- data_test$effect_class

# Full report (all metrics + ternary and binary confusion matrices)
cosmix$evaluation$evaluate_predictions(probs_train, y_train)  # in-sample
cosmix$evaluation$evaluate_predictions(probs_test,  y_test)

# Direct vs indirect effects
idx_direct <- data_test$effect_type == "direct"
cosmix$evaluation$evaluate_predictions(probs_test[idx_direct, ],   y_test[idx_direct])
cosmix$evaluation$evaluate_predictions(probs_test[!idx_direct, ], y_test[!idx_direct])

# Seen vs unseen pesticides
cosmix$evaluation$evaluate_predictions(probs_test[cosmix$test_seen_idx, ],   y_test[cosmix$test_seen_idx])
cosmix$evaluation$evaluate_predictions(probs_test[cosmix$test_unseen_idx, ], y_test[cosmix$test_unseen_idx])

# ── CV accuracy curve across k ────────────────────────────────────────────────
plot(mod$cv_acc_per_k, type = "b", pch = 19,
     xlab = "k", ylab = "Mean CV accuracy",
     main = "knn_gower_v2: CV accuracy by number of neighbours")
abline(v = mod$k, col = "steelblue", lty = 2)


slight_idx <- which(data_train$effect_class == "1")
pred_label <- colnames(probs_train)[max.col(probs_train[slight_idx, , drop = FALSE],
                                            ties.method = "first")]

table(true = data_train$effect_class[slight_idx], predicted = pred_label)

# Exclude self-predictions (class 1) to see the split between 0 and 2
mis <- pred_label != "1"
table(pred_label[mis])
prop.table(table(pred_label[mis]))
