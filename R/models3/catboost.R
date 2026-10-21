y_col  <- "effect_class"
x_cols <- setdiff(colnames(cosmix$data_train), y_col)


# --------------------------- 1) Data preparation ----------------------

train_df <- cosmix$models$catboost$prepare_data(
  df     = cosmix$data_train,
  y_col  = y_col,
  x_cols = x_cols
)

factor_levels <- cosmix$models$catboost$get_factor_levels(train_df, x_cols)

test_df <- cosmix$models$catboost$prepare_data(
  df            = cosmix$data_test,
  y_col         = y_col,
  x_cols        = x_cols,
  factor_levels = factor_levels
)


# --------------------------- 2) Pesticide-aware CV folds --------------
# Same fold scheme used by the other models: each validation fold mixes
# ~50% seen / ~50% unseen pesticides.

foldid <- cosmix$make_pesticide_folds(cosmix$data_train, n_folds = 10)


# --------------------------- 3) Cross-validated training curve --------
# train_v2 traces the per-fold validation accuracy across the boosting
# budget. We ignore its internal (max-mean) iteration pick below and apply
# our own selection rule to fit$cv.

# fit <- cosmix$models$catboost$train_v2(
#   X_df        = train_df[, x_cols],
#   y           = train_df$y,
#   foldid      = foldid,
#   iterations  = 1000,
#   eval_period = 20,
#   verbose     = TRUE
# )

fit <- readRDS("exports/catboost_fit_20261007.rds")
mod <- catboost::catboost.load_model("exports/catboost_20261007")
# --------------------------- 4) Pools for evaluation ------------------

train_pool <- cosmix$models$catboost$make_pool(train_df[, x_cols], train_df$y)
test_pool  <- cosmix$models$catboost$make_pool(test_df[, x_cols],  test_df$y)


# --------------------------- 5) Select iterations: mean(CV) - sd(CV) --
# Conservative rule: prefer the iteration count that maximises mean CV
# accuracy penalised by its across-fold standard deviation, favouring
# points that are both high and stable across folds. Operates on the
# already-computed fold curves, so no CV rerun is needed.

cv_mean  <- rowMeans(fit$cv$fold_metric)
cv_sd    <- apply(fit$cv$fold_metric, 1, sd)
cv_score <- cv_mean - cv_sd

keep     <- fit$cv$iterations > 0
best_pos <- which(keep)[which.max(cv_score[keep])]
best_iterations <- max(fit$cv$iterations[best_pos], 1L)

# Refit the final model on all training rows at the selected iteration count
# (single fit; matches the parameters used inside train_v2).
# mod <- withr::with_seed(840, {
#   catboost::catboost.train(
#     train_pool,
#     params = list(
#       loss_function  = "MultiClass",
#       eval_metric    = "Accuracy",
#       iterations     = best_iterations,
#       use_best_model = FALSE,
#       random_seed    = 840,
#       verbose        = 0
#     )

#   )
# })


# --------------------------- 6) Evaluate ------------------------------

cosmix$models$catboost$accuracy(mod, train_pool, train_df$y)

cosmix$models$catboost$confusion_matrix(mod, test_pool, test_df$y)
cosmix$models$catboost$accuracy(mod, test_pool, test_df$y)

cosmix$models$catboost$confusion_matrix(mod, test_pool, test_df$y, binarize = TRUE)
cosmix$models$catboost$accuracy(mod, test_pool, test_df$y, binarize = TRUE)
cosmix$models$catboost$cross_entropy(mod, test_pool, test_df$y) / log(2)


# --------------------------- 7) Seen vs unseen pesticides -------------
# Split the test set into pesticides also present in training ("seen") and
# pesticides never seen during training ("unseen"), then evaluate each.

seen_pool   <- cosmix$models$catboost$make_pool(
  test_df[cosmix$test_seen_idx,   x_cols], test_df$y[cosmix$test_seen_idx])
unseen_pool <- cosmix$models$catboost$make_pool(
  test_df[cosmix$test_unseen_idx, x_cols], test_df$y[cosmix$test_unseen_idx])

# 3-class accuracy
cosmix$models$catboost$accuracy(mod, seen_pool,   test_df$y[cosmix$test_seen_idx])
cosmix$models$catboost$accuracy(mod, unseen_pool, test_df$y[cosmix$test_unseen_idx])

# Binary (effect vs no-effect) accuracy
cosmix$models$catboost$accuracy(mod, seen_pool,   test_df$y[cosmix$test_seen_idx],   binarize = TRUE)
cosmix$models$catboost$accuracy(mod, unseen_pool, test_df$y[cosmix$test_unseen_idx], binarize = TRUE)

# Binary cross-entropy
cosmix$models$catboost$cross_entropy(mod, seen_pool,   test_df$y[cosmix$test_seen_idx])
cosmix$models$catboost$cross_entropy(mod, unseen_pool, test_df$y[cosmix$test_unseen_idx])

# --------------------------- 7a) Direct vs Indirect effects -------------

idx <- test_df$effect_type == "direct"
direct_pool   <- cosmix$models$catboost$make_pool(test_df[idx,   x_cols], test_df$y[idx])
indirect_pool <- cosmix$models$catboost$make_pool(test_df[!idx, x_cols], test_df$y[!idx])

# Binary accuracy
cosmix$models$catboost$accuracy(mod, direct_pool,   test_df$y[idx],   binarize = TRUE)
cosmix$models$catboost$accuracy(mod, indirect_pool,   test_df$y[!idx],   binarize = TRUE)

# Binary cross-entropy
cosmix$models$catboost$cross_entropy(mod, direct_pool,   test_df$y[idx])
cosmix$models$catboost$cross_entropy(mod, indirect_pool,   test_df$y[!idx])


# --------------------------- 8) CV curve ------------------------------

library(ggplot2)

ggplot(
  data.frame(
    iterations = fit$cv$iterations,
    mean       = cv_mean,
    lower      = cv_score
  ),
  aes(iterations, mean)
) +
  geom_ribbon(aes(ymin = lower, ymax = mean), alpha = 0.15) +
  geom_line(aes(y = mean)) +
  geom_line(aes(y = lower), linetype = "dotted") +
  geom_vline(xintercept = best_iterations, linetype = "dashed") +
  labs(
    title    = "CV accuracy vs boosting iterations",
    subtitle = paste("Selected by max(mean - sd):", best_iterations, "iterations"),
    y        = "CV accuracy (line = mean, dotted = mean - sd)"
  )

# Export model output
catboost::catboost.save_model(mod, "exports/catboost_20261007")


# --------------------------- 9) Save fit + CV info --------------------
# Bundle the final model with the full CV diagnostics and fold assignments.
# Note: a catboost model holds an external pointer that RDS cannot persist,
# but its serialized `raw` bytes are kept, so after readRDS() call
# catboost::catboost.restore_handle(fit$model) before predicting.

catboost_fit <- list(
  model           = mod,
  best_iterations = best_iterations,
  selection       = "max(mean - sd)",
  eval_metric     = fit$eval_metric,
  cv = list(
    iterations  = fit$cv$iterations,   # tree-count grid
    fold_metric = fit$cv$fold_metric,  # [n_points x n_folds] per-fold accuracy
    mean        = cv_mean,
    sd          = cv_sd,
    score       = cv_score             # mean - sd (selection criterion)
  ),
  foldid  = foldid,
  n_folds = fit$n_folds
)

if (!dir.exists("exports")) dir.create("exports")
saveRDS(catboost_fit, "exports/catboost_fit_20261007.rds")


# --------------------------- 10) Feature importance --------------------
# Three measures on the final model:
#   - PredictionValuesChange: fast, built-in split-based importance
#   - LossFunctionChange:     loss-based, computed on the test pool
#   - SHAP:                   mean(|SHAP|) across test observations
# Note: mod already has a live handle here; if starting from the RDS use
# catboost::catboost.restore_handle(fit$model).
library(ggplot2)

imp_pvc <- catboost::catboost.get_feature_importance(mod, type = "PredictionValuesChange")
imp_lfc <- catboost::catboost.get_feature_importance(mod, type = "LossFunctionChange", pool = test_pool)

shap <- catboost::catboost.get_feature_importance(mod, type = "ShapValues", pool = test_pool)
# MultiClass SHAP: [n_obs x n_classes x (n_features + 1)]; last feature slice is the bias
shap <- shap[, , -dim(shap)[3], drop = FALSE]
# mean |SHAP| per class (n_classes x n_features), then averaged over classes
imp_shap_by_class <- apply(abs(shap), c(2, 3), mean)
imp_shap <- colMeans(imp_shap_by_class)

imp_df <- data.frame(
  feature = x_cols,
  pvc  = imp_pvc,
  lfc  = imp_lfc,
  shap = imp_shap
)

print(imp_df[order(-imp_df$pvc), ], row.names = FALSE)

# Publication-ready plot: mean |SHAP| only, raw scale
imp_shap_df <- imp_df[, c("feature", "shap")]
# Human-readable labels (shared with the permutation-importance plot)
feature_labels <- c(
  pesticide = "Pesticide", pesticide_tmoa = "Pesticide TMOA",
  pesticide_tmoa_group = "Pesticide TMOA group",
  pesticide_type = "Pesticide type",
  pesticide_log_henry = "Pesticide log Henry",
  pesticide_log_koc = "Pesticide log Koc",
  pesticide_log_kow = "Pesticide log Kow",
  endpoint = "Endpoint", endpoint_group = "Endpoint group",
  effect_type = "Effect type", paf_acute = "PAF acute",
  log_dt50 = "log DT50", n_applications = "N applications",
  hydrology = "Hydrology", exposure_type = "Exposure type",
  climate = "Climate", sediment = "Sediment"
)
imp_shap_df$label <- feature_labels[imp_shap_df$feature]
imp_shap_df$label <- reorder(imp_shap_df$label, imp_shap_df$shap)

p_shap <- ggplot(imp_shap_df, aes(shap, label)) +
  geom_col(fill = "grey25") +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.05)),
    breaks = scales::breaks_pretty(n = 5)
  ) +
  labs(
    title = "CatBoost feature importance",
    subtitle = "Mean absolute SHAP value",
    x = "Mean |SHAP| value", y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(colour = "grey30"),
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(size = 11),
    axis.title.x = element_text(size = 11)
  )
p_shap

# High-resolution export (300 dpi PNG ~ 6.9 x 4.3 in, plus vector PDF)
ggsave("figures/catboost_shap_importance.png", p_shap,
       width = 175, height = 110, units = "mm", dpi = 300, bg = "white")
ggsave("figures/catboost_shap_importance.pdf", p_shap,
       width = 175, height = 110, units = "mm")

# Top SHAP beeswarm: per-observation SHAP of the 10 most important features
top_features <- imp_df$feature[order(-imp_df$shap)][1:min(10, length(x_cols))]
shap_long <- do.call(
  rbind,
  lapply(top_features, function(f) {
    j <- match(f, x_cols)
    y_levels <- levels(train_df$y)
    out <- data.frame(
      feature = f,
      value   = test_df[[f]],
      class   = rep(y_levels, each = nrow(test_df))
    )
    out$value_num <- if (is.numeric(test_df[[f]])) as.numeric(test_df[[f]]) else NA_real_
    for (k in seq_along(y_levels)) {
      out$shap[out$class == y_levels[k]] <- shap[, k, j]
    }
    out
  })
  )
shap_long$feature <- factor(shap_long$feature, levels = rev(top_features))

ggplot(shap_long, aes(shap, feature, color = value_num)) +
  geom_jitter(size = 0.4, alpha = 0.5) +
  scale_color_viridis_c(na.value = "grey70", name = "Value (numeric)") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  facet_wrap(~ class) +
  labs(
    title    = "Per-observation SHAP values by class, top 10 features",
    subtitle = "Colour: numeric feature value (grey = categorical)",
    x        = "SHAP contribution", y = NULL, color = "Value"
  ) +
  theme_minimal()


# --------------------------- 11) Null-importance floor ------------------
# How large would each feature's importance be by chance? Retrain the same
# model on permuted labels (B times), then derive PredictionValuesChange and
# mean |SHAP| from each null model. The 95th percentile of the null
# distribution per feature is the "noise floor": features whose observed
# importance exceeds it carry signal beyond chance.
# Note: permuting the *test* labels would leave SHAP and PVC unchanged (they
# depend only on model + feature values), hence the permuted training labels.

n_perm <- 25

null_imp <- vector("list", n_perm)
for (b in seq_len(n_perm)) {
  y_perm <- sample(train_df$y)
  pool_b <- cosmix$models$catboost$make_pool(train_df[, x_cols], y_perm)
  mod_b <- withr::with_seed(840 + b, {
    catboost::catboost.train(
      pool_b,
      params = list(
        loss_function  = "MultiClass",
        eval_metric    = "Accuracy",
        iterations     = best_iterations,
        use_best_model = FALSE,
        random_seed    = 840 + b,
        verbose        = 0
      )
    )
  })
  shap_b <- catboost::catboost.get_feature_importance(mod_b, type = "ShapValues", pool = test_pool)
  shap_b <- shap_b[, , -dim(shap_b)[3], drop = FALSE]
  null_imp[[b]] <- data.frame(
    feature = x_cols,
    pvc  = catboost::catboost.get_feature_importance(mod_b, type = "PredictionValuesChange"),
    shap = colMeans(apply(abs(shap_b), c(2, 3), mean))
  )
}
null_df <- do.call(rbind, null_imp)

# 95th-percentile null floors, rescaled to % of the observed max so they
# sit on the same axis as the section-10 plot
floor_pvc  <- tapply(null_df$pvc,  null_df$feature, quantile, probs = 0.95)
floor_shap <- tapply(null_df$shap, null_df$feature, quantile, probs = 0.95)

imp_null <- merge(
  data.frame(
    feature = x_cols,
    pvc  = 100 * imp_df$pvc  / max(imp_df$pvc),
    shap = 100 * imp_df$shap / max(imp_df$shap)
  ),
  data.frame(
    feature    = names(floor_pvc),
    pvc_floor  = 100 * unname(floor_pvc)  / max(imp_df$pvc),
    shap_floor = 100 * unname(floor_shap) / max(imp_df$shap)
  ),
  by = "feature"
)
imp_null <- imp_null[order(-imp_null$shap), ]
print(imp_null, row.names = FALSE)

lev <- imp_null$feature[order(-imp_null$shap)]
plot_null <- data.frame(
  feature = factor(rep(imp_null$feature, 2), levels = rev(lev)),
  measure = rep(c("mean |SHAP|", "PredictionValuesChange"), each = nrow(imp_null) * 2),
  kind    = rep(rep(c("observed", "null floor (95%)"), each = nrow(imp_null)), 2),
  importance = c(imp_null$shap, imp_null$shap_floor, imp_null$pvc, imp_null$pvc_floor)
)
lines_null <- data.frame(
  feature = factor(rep(imp_null$feature, 2), levels = rev(lev)),
  measure = rep(c("mean |SHAP|", "PredictionValuesChange"), each = nrow(imp_null)),
  x1 = c(imp_null$shap_floor, imp_null$pvc_floor),
  x2 = c(imp_null$shap, imp_null$pvc)
)

ggplot(plot_null, aes(importance, feature)) +
  geom_segment(data = lines_null, aes(x = x1, xend = x2, yend = feature), alpha = .2) +
  geom_point(aes(color = kind, shape = kind), size = 2) +
  facet_wrap(~ measure, scales = "free_x") +
  labs(
    title = "Observed importance vs null-importance floor (permuted labels)",
    x     = "Importance (% of observed max)", color = NULL, shape = NULL
  ) +
  theme_minimal()


# --------------------------- 12) Where do "slight effect" cases go? ----
# For the training cases labelled 1 (slight effect), predict with the final
# model and tabulate how often the predicted class is 0 (no effect) or
# 2 (direct effect).

slight_idx <- which(train_df$y == "1")
slight_pool <- cosmix$models$catboost$make_pool(
  train_df[slight_idx, x_cols], train_df$y[slight_idx])

pred_class <- catboost::catboost.predict(
  mod, slight_pool, prediction_type = "Class")

y_levels <- levels(train_df$y)
pred_label <- y_levels[as.integer(pred_class) + 1L]

tab_slight <- table(true = train_df$y[slight_idx], predicted = pred_label)
print(tab_slight)

# Exclude self-predictions (class 1) to see the split between 0 and 2
misclassified <- pred_label != "1"
print(table(pred_label[misclassified]))
prop.table(table(pred_label[misclassified]))


# --------------------------- 13) Permutation importance ----------------
# Accuracy drop when a feature is randomly shuffled in the test set. Shuffling
# a feature also shuffles all features nested within it (less granular
# encodings, see cosmix$permute_feature) with the same permutation.
# B repetitions per feature; importance = baseline accuracy - permuted accuracy.

B <- 100
baseline <- cosmix$models$catboost$accuracy(mod, test_pool, test_df$y)

perm_imp <- do.call(
  rbind,
  lapply(x_cols, function(f) {
    drops <- replicate(B, {
      perm_df <- cosmix$permute_feature(test_df, f)
      perm_pool <- cosmix$models$catboost$make_pool(perm_df[, x_cols], perm_df$y)
      baseline - cosmix$models$catboost$accuracy(mod, perm_pool, perm_df$y)
    })
    data.frame(feature = f, drop = drops)
  })
)

perm_sum <- aggregate(drop ~ feature, perm_imp,
                      function(d) c(mean = mean(d), sd = sd(d)))
perm_sum <- data.frame(
  feature = perm_sum$feature,
  mean_drop = perm_sum$drop[, "mean"],
  sd_drop   = perm_sum$drop[, "sd"],
  se_drop = perm_sum$drop[, "sd"] / sqrt(B)
)
perm_sum$label <- feature_labels[perm_sum$feature]
perm_sum$label <- reorder(perm_sum$label, perm_sum$mean_drop)
print(perm_sum[order(-perm_sum$mean_drop), ], row.names = FALSE)

p_perm <- ggplot(perm_sum, aes(mean_drop, label)) +
  geom_col(fill = "grey25") +
  # geom_errorbar(aes(xmin = mean_drop - se_drop, xmax = mean_drop + se_drop),
  #               orientation = "y", width = 0.25, linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "solid", colour = "grey40") +
  geom_vline(xintercept = 2 * sqrt(baseline * (1-baseline) / nrow(cosmix$data_test)), linetype = "dashed", colour = "grey40") +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.1)), labels = scales::percent) +
  labs(
    title = "CatBoost permutation importance",
    subtitle = paste0(
      "Mean \u00b1 sd drop over ", B, " permutations",
      "\nBaseline accuracy = ", sprintf("%.3f", baseline)
    ),
    x = "Drop in accuracy", y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(colour = "grey30"),
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(size = 11),
    axis.title.x = element_text(size = 11)
  )
p_perm

ggsave("figures/catboost_permutation_importance.png", p_perm,
       width = 175, height = 110, units = "mm", dpi = 300, bg = "white")
ggsave("figures/catboost_permutation_importance.pdf", p_perm,
       width = 175, height = 110, units = "mm")
