# ── Data ──────────────────────────────────────────────────────────────────────

data_train <- cosmix$data_train
data_test  <- cosmix$data_test

# ── Formula ───────────────────────────────────────────────────────────────────
# List all predictors to include. Each term gets its own Gower weight; no OHE
# needed since compute_gower_cross handles mixed types natively.

fml <- ~ hu_log + endpoint + pesticide_type

# ── Pesticide-aware CV folds ───────────────────────────────────────────────────
foldid <- cosmix$make_pesticide_folds(data_train, n_folds = 10L, seed = 6203L)

# ── Train ─────────────────────────────────────────────────────────────────────
mod <- cosmix$models$knn_gower$train(
  data     = data_train,
  formula  = fml,
  y        = data_train$effect_class,
  kmax     = 30L,
  foldid   = foldid,
  max_iter = 10L,
  method = "SANN",
  seed     = 6203L,
  temp = 10000,
  verbose  = TRUE
)

# Inspect selected hyperparameters
cat("k =", mod$k, "\n")
print(sort(mod$weights_norm, decreasing = TRUE))

# ── Evaluate ──────────────────────────────────────────────────────────────────

# Training accuracy
cosmix$models$knn_gower$accuracy(mod, data_train, data_train$effect_class)

# Test accuracy (all)
cosmix$models$knn_gower$accuracy(mod, data_test, data_test$effect_class)

# Test accuracy — binary (no-effect vs. any-effect)
cosmix$models$knn_gower$accuracy(mod, data_test, data_test$effect_class, binarize = TRUE)

# Test accuracy restricted to seen / unseen pesticides
cosmix$models$knn_gower$accuracy(mod, data_test, data_test$effect_class,
                                  subset = cosmix$test_seen_idx)
cosmix$models$knn_gower$accuracy(mod, data_test, data_test$effect_class,
                                  subset = cosmix$test_unseen_idx)

# Full confusion matrix on test set
cosmix$models$knn_gower$confusion_matrix(mod, data_test, data_test$effect_class)
cosmix$models$knn_gower$confusion_matrix(mod, data_test, data_test$effect_class,
                                          binarize = TRUE)

# ── Inspect CV accuracy curve across k values ─────────────────────────────────
plot(mod$cv_acc_per_k, type = "b", pch = 19,
     xlab = "k", ylab = "Mean CV accuracy",
     main = "knn_gower: CV accuracy by number of neighbours")
abline(v = mod$k, col = "steelblue", lty = 2)
