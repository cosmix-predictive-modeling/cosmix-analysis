# ── Data preparation ──────────────────────────────────────────────────────────

y_col  <- "effect_class"
x_cols <- setdiff(colnames(cosmix$data_train), y_col)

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

foldid <- cosmix$make_pesticide_folds(cosmix$data_train, n_folds = 10)

EXPORT_FILENAME <- "exports/catboost.rds"

# ── Model fit ─────────────────────────────────────────────────────────────────
# train() traces the per-fold validation accuracy across the boosting budget
# and refits the final model on all rows. Its internal iteration pick (max-mean)
# is overridden with the conservative max(mean - sd) rule before saving.
# A CatBoost model holds an external pointer that RDS cannot persist, but its
# serialized `raw` bytes are kept, so after readRDS() the handle is restored
# with catboost.restore_handle().

# Pool on the full training set: used by the final refit below and by the
# in-sample evaluation.
train_pool <- cosmix$models$catboost$make_pool(train_df[, x_cols], train_df$y)

if (!file.exists(EXPORT_FILENAME)) {
  fit <- cosmix$models$catboost$train(
    X_df        = train_df[, x_cols],
    y           = train_df$y,
    foldid      = foldid,
    iterations  = 1000,
    eval_period = 20,
    verbose     = TRUE
  )

  # Iteration selection: max(mean - sd) of the CV accuracy curve, on iteration
  # counts already evaluated by the CV (no CV rerun needed)
  cv_mean  <- rowMeans(fit$cv$fold_metric)
  cv_sd    <- apply(fit$cv$fold_metric, 1, sd)
  cv_score <- cv_mean - cv_sd
  keep     <- fit$cv$iterations > 0
  fit$best_iterations <- max(fit$cv$iterations[which(keep)[which.max(cv_score[keep])]], 1L)
  fit$selection       <- "max(mean - sd)"
  fit$cv$mean  <- cv_mean
  fit$cv$sd    <- cv_sd
  fit$cv$score <- cv_score

  # Refit the final model on all training rows at the selected iteration count
  # (single fit; matches the parameters used inside train())
  fit$model <- withr::with_seed(840, {
    catboost::catboost.train(
      train_pool,
      params = list(
        loss_function  = "MultiClass",
        eval_metric    = "Accuracy",
        iterations     = fit$best_iterations,
        use_best_model = FALSE,
        random_seed    = 840,
        verbose        = 0
      )
    )
  })

  saveRDS(fit, EXPORT_FILENAME)
} else {
  fit <- readRDS(EXPORT_FILENAME)
  fit$model <- catboost::catboost.restore_handle(fit$model)
}

fit[c("best_iterations", "selection", "eval_metric")]

# ── Evaluation ────────────────────────────────────────────────────────────────
# Test data is only touched here, after all training and HP selection is done.

test_pool <- cosmix$models$catboost$make_pool(test_df[, x_cols], test_df$y)

probs_train <- cosmix$models$catboost$predict_proba_catboost(fit$model, train_pool, train_df$y)
probs_test  <- cosmix$models$catboost$predict_proba_catboost(fit$model, test_pool,  test_df$y)

# In-sample (overfitting check) and test report: all metrics + both confusion
# matrices (ternary and binary).
cosmix$evaluation$evaluate_predictions(probs_train, train_df$y)
cosmix$evaluation$evaluate_predictions(probs_test,  test_df$y)

# Direct vs indirect effects
idx_direct <- test_df$effect_type == "direct"
direct_pool   <- cosmix$models$catboost$make_pool(test_df[idx_direct,   x_cols], test_df$y[idx_direct])
indirect_pool <- cosmix$models$catboost$make_pool(test_df[!idx_direct, x_cols], test_df$y[!idx_direct])

probs_direct   <- cosmix$models$catboost$predict_proba_catboost(fit$model, direct_pool,   test_df$y)
probs_indirect <- cosmix$models$catboost$predict_proba_catboost(fit$model, indirect_pool, test_df$y)
cosmix$evaluation$evaluate_predictions(probs_direct,   test_df$y[idx_direct])
cosmix$evaluation$evaluate_predictions(probs_indirect, test_df$y[!idx_direct])

# ── CV accuracy curve across boosting iterations ──────────────────────────────
# Mean, sd and the max(mean - sd) score are stored on the fit.
library(ggplot2)

ggplot(
  data.frame(
    iterations = fit$cv$iterations,
    mean       = fit$cv$mean,
    lower      = fit$cv$score
  ),
  aes(iterations, mean)
) +
  geom_ribbon(aes(ymin = lower, ymax = mean), alpha = 0.15) +
  geom_line(aes(y = mean)) +
  geom_line(aes(y = lower), linetype = "dotted") +
  geom_vline(xintercept = fit$best_iterations, linetype = "dashed") +
  labs(
    title    = "CV accuracy vs boosting iterations",
    subtitle = paste("Selected by max(mean - sd):", fit$best_iterations, "iterations"),
    y        = "CV accuracy (line = mean, dotted = mean - sd)"
  )
