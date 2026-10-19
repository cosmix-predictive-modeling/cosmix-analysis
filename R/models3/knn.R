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

# ── Evaluate ──────────────────────────────────────────────────────────────────

# Training accuracy
cosmix$models$knn_gower$accuracy(mod, data_train, data_train$effect_class)

# Test accuracy (all classes)
cosmix$models$knn_gower$accuracy(mod, data_test, data_test$effect_class)


# Test accuracy — binary (no-effect vs. any-effect)
cosmix$models$knn_gower$accuracy(mod, data_test, data_test$effect_class, binarize = TRUE)

# Test accuracy: direct vs indirect effects
cosmix$models$knn_gower$accuracy(mod, data_test, data_test$effect_class,
                                  subset = cosmix$data_test$effect_type == "direct", binarize = TRUE)
cosmix$models$knn_gower$accuracy(mod, data_test, data_test$effect_class,
                                  subset = cosmix$data_test$effect_type == "indirect", binarize = TRUE)

# Test accuracy restricted to seen / unseen pesticides
cosmix$models$knn_gower$accuracy(mod, data_test, data_test$effect_class,
                                  subset = cosmix$test_seen_idx, binarize = T)
cosmix$models$knn_gower$accuracy(mod, data_test, data_test$effect_class,
                                  subset = cosmix$test_unseen_idx, binarize = T)

# Full confusion matrices
cosmix$models$knn_gower$confusion_matrix(mod, data_test, data_test$effect_class)
cosmix$models$knn_gower$confusion_matrix(mod, data_test, data_test$effect_class,
                                          binarize = TRUE)

# ── CV accuracy curve across k ────────────────────────────────────────────────
plot(mod$cv_acc_per_k, type = "b", pch = 19,
     xlab = "k", ylab = "Mean CV accuracy",
     main = "knn_gower_v2: CV accuracy by number of neighbours")
abline(v = mod$k, col = "steelblue", lty = 2)


cosmix$models$knn_gower$cross_entropy(mod, data_test, data_test$effect_class) / log(2)


# ── Where do "slight effect" cases go? ───────────────────────────────────────
# For the training cases labelled 1 (slight effect), predict with the final
# model and tabulate how often the predicted class is 0 (no effect) or
# 2 (direct effect).

slight_idx <- which(data_train$effect_class == "1")
pred_label <- cosmix$models$knn_gower$predict_knn_gower(mod, data_train[slight_idx, ])

table(true = data_train$effect_class[slight_idx], predicted = pred_label)

# Exclude self-predictions (class 1) to see the split between 0 and 2
mis <- pred_label != "1"
table(pred_label[mis])
prop.table(table(pred_label[mis]))
