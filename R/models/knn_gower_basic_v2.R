# ── Data ──────────────────────────────────────────────────────────────────────

data_train <- cosmix$data_train
data_test  <- cosmix$data_test

# ── Formula ───────────────────────────────────────────────────────────────────
# Each term gets its own Gower weight. No OHE needed — mixed types are handled
# natively. Include a generous feature set; the grid search will zero-out any
# features that don't help.

fml <- ~ hu_log + endpoint + pesticide_type

# ── Pesticide-aware CV folds ───────────────────────────────────────────────────
foldid <- cosmix$make_pesticide_folds(data_train, n_folds = 10L, seed = 6203L)

# ── Train (grid search) ───────────────────────────────────────────────────────
# weight_values: candidate weights tried for each feature in turn.
#   - 0  removes the feature entirely (implicit feature selection)
#   - Values on a log scale (1, 3, 9, 27) give well-spaced relative magnitudes
# n_passes: coordinate-wise passes; 3 is usually enough for convergence.

mod <- cosmix$models$knn_gower$train_v2(
  data     = data_train,
  formula  = fml,
  y        = data_train$effect_class,
  # Per-feature grids: finer resolution for key numeric drivers,
  # coarser for categoricals. Features absent from the list use default_grid.
  weight_values = list(
    hu_log        = 1,
    endpoint      = seq(from = 0.1, to = 0.2, by = 0.001),
    pesticide_type  = seq(from = 0.1, to = 0.2, by = 0.001)
  ),
  default_grid = 1,
  kmax         = 60L,
  foldid       = foldid,
  n_passes     = 10L,
  seed         = 6203L,
  verbose      = TRUE
)

# ── Inspect selected hyperparameters ──────────────────────────────────────────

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

# Test accuracy restricted to seen / unseen pesticides
cosmix$models$knn_gower$accuracy(mod, data_test, data_test$effect_class,
                                  subset = cosmix$test_seen_idx)
cosmix$models$knn_gower$accuracy(mod, data_test, data_test$effect_class,
                                  subset = cosmix$test_unseen_idx)

# Full confusion matrices
cosmix$models$knn_gower$confusion_matrix(mod, data_test, data_test$effect_class)
cosmix$models$knn_gower$confusion_matrix(mod, data_test, data_test$effect_class,
                                          binarize = TRUE)

# ── CV accuracy curve across k ────────────────────────────────────────────────
plot(mod$cv_acc_per_k, type = "b", pch = 19,
     xlab = "k", ylab = "Mean CV accuracy",
     main = "knn_gower_v2: CV accuracy by number of neighbours")
abline(v = mod$k, col = "steelblue", lty = 2)
