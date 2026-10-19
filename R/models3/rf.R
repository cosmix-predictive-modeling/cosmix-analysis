library(ggplot2)

y_col  <- "effect_class"
x_cols <- setdiff(colnames(cosmix$data_train), y_col)


# --------------------------- 1) Pesticide-aware CV folds --------------
# Same fold scheme used by the other models: each validation fold mixes
# ~50% seen / ~50% unseen pesticides.

foldid <- cosmix$make_pesticide_folds(cosmix$data_train, n_folds = 10)


# --------------------------- 2) Train (grid search + refit) -----------
# Full mtry x min.node.size grid, scored by CV accuracy on the pesticide
# folds. Unseen pesticides are handled with an UNK level (10% of training
# rows masked, as in the nnet). Numeric NAs and unseen levels of other
# categoricals use ranger's native missing-value handling.

# fit <- cosmix$models$rf$train(
#   df       = cosmix$data_train,
#   y_col    = y_col,
#   x_cols   = x_cols,
#   foldid   = foldid,
#   mtry_grid          = c(2L, 3L, 4L, 6L, 8L, 12L),
#   min_node_size_grid = c(1L, 5L, 10L, 20L, 50L),
#   num_trees = 500L,
#   unk_prob  = 0.10,
#   select    = "mean_minus_sd",
#   seed      = 840L
# )

# saveRDS(fit, "exports/rf_fit_20261019.rds")
fit <- readRDS("exports/rf_fit_20261019.rds")

fit$best_hp
fit$cv$summary[order(-fit$cv$summary$mean_acc), ] |> head(10)

# --------------------------- 3) CV surface ----------------------------

ggplot(fit$cv$summary, aes(factor(mtry), factor(min_node_size), fill = mean_acc)) +
  geom_tile() +
  geom_text(aes(label = sprintf("%.3f\n±%.3f", mean_acc, sd_acc)), size = 3) +
  scale_fill_viridis_c() +
  labs(
    title    = "Random forest: mean CV accuracy (pesticide folds)",
    subtitle = sprintf("Selected: mtry = %d, min.node.size = %d",
                       fit$best_hp$mtry, fit$best_hp$min_node_size),
    x = "mtry", y = "min.node.size", fill = "CV acc"
  )


# --------------------------- 4) Evaluate ------------------------------
# Test data is only touched here, after all tuning is done.

data_train <- cosmix$data_train
data_test  <- cosmix$data_test

cosmix$models$rf$accuracy(fit, data_train, data_train$effect_class)

cosmix$models$rf$accuracy(fit, data_test, data_test$effect_class)
cosmix$models$rf$confusion_matrix(fit, data_test, data_test$effect_class)

cosmix$models$rf$accuracy(fit, data_test, data_test$effect_class, binarize = TRUE)
cosmix$models$rf$confusion_matrix(fit, data_test, data_test$effect_class, binarize = TRUE)
cosmix$models$rf$cross_entropy(fit, data_test, data_test$effect_class) / log(2)


# --------------------------- 5) Seen vs unseen pesticides -------------

cosmix$models$rf$accuracy(fit, data_test, data_test$effect_class,
                          subset = cosmix$test_seen_idx,   binarize = TRUE)
cosmix$models$rf$accuracy(fit, data_test, data_test$effect_class,
                          subset = cosmix$test_unseen_idx, binarize = TRUE)

cosmix$models$rf$cross_entropy(fit, data_test, data_test$effect_class, subset = cosmix$test_seen_idx)
cosmix$models$rf$cross_entropy(fit, data_test, data_test$effect_class, subset = cosmix$test_unseen_idx)


# --------------------------- 6) Direct vs indirect effects ------------

idx <- data_test$effect_type == "direct"

cosmix$models$rf$accuracy(fit, data_test, data_test$effect_class, subset = idx,  binarize = TRUE)
cosmix$models$rf$accuracy(fit, data_test, data_test$effect_class, subset = !idx, binarize = TRUE)

cosmix$models$rf$cross_entropy(fit, data_test, data_test$effect_class, subset = idx)
cosmix$models$rf$cross_entropy(fit, data_test, data_test$effect_class, subset = !idx)


# --------------------------- 7) Save fit ------------------------------
# ranger objects are plain R lists, so saveRDS round-trips safely.

if (!dir.exists("exports")) dir.create("exports")
saveRDS(fit, "exports/rf_fit_20261019.rds")


# --------------------------- 8) Feature importance --------------------
# Permutation importance from the final forest. It is computed on OOB rows,
# and rows of the same pesticide are usually in-bag together, so the
# importance of `pesticide` itself is likely overstated relative to its
# value for unseen pesticides.

imp <- sort(fit$model$variable.importance, decreasing = TRUE)

ggplot(
  data.frame(feature = factor(names(imp), levels = rev(names(imp))), importance = imp),
  aes(importance, feature)
) +
  geom_point() +
  labs(title = "Random forest permutation importance (OOB)", x = NULL, y = NULL) +
  theme_minimal()


# --------------------------- 9) Where do "slight effect" cases go? ----

slight_idx <- which(data_train$effect_class == "1")
pred_label <- cosmix$models$rf$predict_rf(fit, data_train[slight_idx, ])

table(true = data_train$effect_class[slight_idx], predicted = pred_label)

mis <- pred_label != "1"
table(pred_label[mis])
prop.table(table(pred_label[mis]))
