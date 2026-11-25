# Torch and coro must be attached in this session: the nnet module deliberately
# does not import them (loading torch inside a box module crashes the session).
library(torch)
library(coro)

# ── Data preparation ──────────────────────────────────────────────────────────

data_train <- cosmix$data_train
data_test  <- cosmix$data_test
y_train    <- data_train$effect_class
y_test     <- data_test$effect_class

foldid <- cosmix$make_pesticide_folds(data_train, n_folds = 10)

seed <- 840L

EXPORT_PT <- "exports/nnet.pt"

# ── Model fit ─────────────────────────────────────────────────────────────────
# The full CV sweep runs only when no export exists yet; otherwise the trained
# network is restored exactly (weights, BatchNorm statistics and preprocessing
# constants) with save_nnet()/load_nnet() — no refit needed.

if (!file.exists(EXPORT_PT)) {
  mod <- cosmix$models$nnet$train(
    data_train = data_train,
    foldid     = foldid,
    seed       = seed
  )
  cosmix$models$nnet$save_nnet(mod, EXPORT_PT)
} else {
  mod <- cosmix$models$nnet$load_nnet(EXPORT_PT)
}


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
