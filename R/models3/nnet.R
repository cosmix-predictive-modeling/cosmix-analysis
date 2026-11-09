# Torch and coro must be attached in this session: the nnet module deliberately
# does not import them (loading torch inside a box module crashes the session).
library(torch)
library(coro)

# ── Data preparation ──────────────────────────────────────────────────────────

data_train <- cosmix$data_train
data_test  <- cosmix$data_test
y_train     <- data_train$effect_class
y_test     <- data_test$effect_class

foldid <- cosmix$make_pesticide_folds(data_train, n_folds = 10)

seed <- 840L

EXPORT_RDS <- "exports/nnet.rds"

# ── Model fit ─────────────────────────────────────────────────────────────────
# The full CV sweep runs only when no export exists yet; otherwise the model is
# restored from the existing export exactly as nnet.R's Rerun section does:
# rebuild the final network from the stored best_hp and train it on the full
# data_train.

if (!file.exists(EXPORT_RDS)) {
  fit_results <- cosmix$models$nnet$train(
    data_train = data_train,
    foldid     = foldid,
    seed       = seed
  )

  fit_results$net <- NULL
  saveRDS(fit_results, EXPORT_RDS)
} else {
  fit_results <- readRDS(EXPORT_RDS)
}

mod <- cosmix$models$nnet$refit(
  data_train = data_train,
  best_hp    = fit_results$best_hp,
  seed       = seed
)


# ── Evaluation ────────────────────────────────────────────────────────────────
# Test data is only touched here, after all training and HP selection is done.
probs_train <- cosmix$models$nnet$predict_proba_nnet(mod, data_train)
probs_test <- cosmix$models$nnet$predict_proba_nnet(mod, data_test)

# In-sample (overfitting check) and test report: all metrics + both confusion
# matrices (ternary and binary).
cosmix$evaluation$evaluate_predictions(probs_train, y_train)
cosmix$evaluation$evaluate_predictions(probs_test, y_test)

# Direct vs indirect effects (rows of probs_test align with data_test because
# the prediction dataloader does not shuffle)
idx_direct <- data_test$effect_type == "direct"
cosmix$evaluation$evaluate_predictions(probs_test[idx_direct, ],  y_test[idx_direct])
cosmix$evaluation$evaluate_predictions(probs_test[!idx_direct, ], y_test[!idx_direct])

# ── Inspect selected hyperparameters ──────────────────────────────────────────

str(mod$best_hp)
