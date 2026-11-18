library(torch)
library(coro)
# Needed for S3 dispatch of predict.cv.glmnet (the package is not attached by
# cosmix$models$lasso$train, and predict() on the cv.glmnet object fails
# without the registered method).
library(glmnet)

# ── Data preparation ──────────────────────────────────────────────────────────

y_col  <- "effect_class"
x_cols <- setdiff(colnames(cosmix$data_train), y_col)

data_train <- cosmix$data_train
data_test  <- cosmix$data_test
y_levels   <- c("0", "1", "2")


# ── Model fit ─────────────────────────────────────────────────────────────────
# If the serialized ensemble exists, everything expensive is skipped and the 
# objects needed below are restored from the RDS; the prediction helpers are 
# rebuilt on top of the restored objects (cheap, no training).

ENSEMBLE_FILE   <- "exports/ensemble.rds"
ensemble_loaded <- file.exists(ENSEMBLE_FILE)

if (ensemble_loaded) {
  message("Loading serialized ensemble: ", ENSEMBLE_FILE)
  ensemble     <- readRDS(ENSEMBLE_FILE)
  w            <- ensemble$weights
  tau          <- ensemble$tau
  scores       <- ensemble$scores
  catboost_fit <- ensemble$base$catboost$fit
  catboost_mod <- ensemble$base$catboost$mod
  rf_fit       <- ensemble$base$rf
  knn_mod      <- ensemble$base$knn
  nnet_net     <- ensemble$base$nnet$net
  nnet_meta    <- ensemble$base$nnet$meta
  glmnet_mod   <- ensemble$base$glmnet
}


# ── Base models ───────────────────────────────────────────────────────────────
# Each member gets a proba(df) helper: data frame in, [N x 3] out, columns in
# the common order y_levels. Fits are loaded only when not reusing the
# serialized ensemble.

# CatBoost: native model file + fit RDS (holds the CV diagnostics)
if (!ensemble_loaded) {
  catboost_fit <- readRDS("exports/catboost.rds")
  catboost_mod <- catboost::catboost.restore_handle(catboost_fit$model)
}

catboost_train_df <- cosmix$models$catboost$prepare_data(df = data_train, y_col = y_col, x_cols = x_cols)
catboost_factor_levels <- cosmix$models$catboost$get_factor_levels(catboost_train_df, x_cols)

proba_catboost <- function(df) {
  prepared <- cosmix$models$catboost$prepare_data(
    df, y_col, x_cols, factor_levels = catboost_factor_levels
  )
  # predict_proba_catboost labels the columns with levels(y); force the full
  # y_levels so the helper also works with a constant dummy y (case study).
  prepared$y <- factor(prepared$y, levels = y_levels)
  pool <- cosmix$models$catboost$make_pool(prepared[, x_cols], prepared$y)
  p <- cosmix$models$catboost$predict_proba_catboost(catboost_mod, pool, prepared$y)
  p[, y_levels, drop = FALSE]
}

# Random forest
if (!ensemble_loaded) rf_fit <- readRDS("exports/rf.rds")

proba_rf <- function(df) {
  p <- cosmix$models$rf$predict_proba_rf(rf_fit, df)
  p[, y_levels, drop = FALSE]
}

# Gower kNN
if (!ensemble_loaded) knn_mod <- readRDS("exports/knn.rds")

proba_knn <- function(df) {
  p <- cosmix$models$knn$predict_proba_knn_gower(knn_mod, df)
  p[, y_levels, drop = FALSE]
}

# Torch MLP: neither the saved .pt nor the net inside the serialized ensemble
# can be used for prediction — the .pt has corrupted BatchNorm running buffers
# (NaN running_var from size-1 batches, see nnet.R), and torch modules hold
# C++ external pointers that do not survive saveRDS. The network is therefore
# always re-estimated (see below).
if (!ensemble_loaded) nnet_meta <- readRDS("exports/nnet.rds")

# Re-estimate the network with the nnet module's refit(): best HP from the
# saved CV, fresh seeds 840, same dataloader and training loop as the original
# run — deterministic, so it reproduces the intended final model. (Exact
# reproduction requires the same torch threading configuration as the original
# run; do not set num_threads.)
nnet_fit <- cosmix$models$nnet$refit(data_train, best_hp = nnet_meta$best_hp, seed = 840L)
nnet_net <- nnet_fit$net

if (ensemble_loaded) ensemble$base$nnet$net <- nnet_net

proba_nnet <- function(df, batch_size = 512L) {
  p <- cosmix$models$nnet$predict_proba_nnet(nnet_fit, df, batch_size = batch_size)
  p[, y_levels, drop = FALSE]
}

# glmnet: retrained with the identical foldid (deterministic given the folds).
# Only the refit is skipped when reusing the serialized ensemble; the model
# matrix scaffolding (fml, glmnet_X_train) is rebuilt either way so that
# proba_glmnet works in both branches.
fml <- effect_class ~
  effect_type * endpoint * pesticide_type * paf_acute +
  effect_type * endpoint * pesticide_tmoa_group * paf_acute +
  effect_type * endpoint * pesticide_tmoa * paf_acute +
  effect_type * endpoint * pesticide * paf_acute +
  effect_type * endpoint_group * pesticide_type * paf_acute +
  effect_type * endpoint_group * pesticide_tmoa_group * paf_acute +
  effect_type * endpoint_group * pesticide_tmoa * paf_acute +
  effect_type * endpoint_group * pesticide * paf_acute +
  . +
  . ^ 2

glmnet_X_train <- cosmix$models$lasso$create_model_matrix(fml, data_train) |>
  cosmix$models$lasso$impute_na_columns()

if (!ensemble_loaded) {
  # Fresh seed-840 stream for the folds, as in the original runs (the nnet
  # refit() restores the R RNG state on exit).
  set.seed(840)
  foldid <- cosmix$make_pesticide_folds(data_train, n_folds = 10)
  glmnet_mod <- cosmix$models$lasso$train(
    X           = glmnet_X_train,
    y           = data_train$effect_class,
    foldid      = foldid,
    standardize = FALSE
  )
}

glmnet_mat <- function(df) {
  cosmix$models$lasso$create_model_matrix(fml, df, template = glmnet_X_train) |>
    cosmix$models$lasso$impute_na_columns(X_train = glmnet_X_train)
}
proba_glmnet <- function(df) {
  p <- cosmix$models$lasso$predict_proba(glmnet_mod, glmnet_mat(df), "lambda.1se")
  p[, y_levels, drop = FALSE]
}

# Prediction interface for the full pipeline: data frame in, [N x 3] out
base_probas <- list(
  catboost = proba_catboost,
  rf       = proba_rf,
  knn      = proba_knn,
  nnet     = proba_nnet,
  glmnet   = proba_glmnet
)


# ── Ensemble weights ──────────────────────────────────────────────────────────
# Per-fold CV accuracy of the selected configuration of each model, as already
# computed during tuning; score = mean - sd (the selection rule of catboost and
# rf). The softmax temperature tau is the pooled within-model across-fold SD —
# the noise level of each score estimate — fixed a priori from training folds
# only.

fold_acc <- list()

fold_acc$catboost <- catboost_fit$cv$fold_metric[
  catboost_fit$cv$iterations == catboost_fit$best_iterations, , drop = TRUE
]
rf_row <- which(rf_fit$cv$grid$mtry == rf_fit$best_hp$mtry &
                  rf_fit$cv$grid$min_node_size == rf_fit$best_hp$min_node_size)
fold_acc$rf <- rf_fit$cv$fold_acc[rf_row, ]
nnet_row <- which(as.integer(names(nnet_meta$cv$epoch_cv$mean_acc)) ==
                    nnet_meta$cv$epoch_cv$best_epoch)
fold_acc$nnet <- nnet_meta$cv$epoch_cv$fold_accs[nnet_row, ]

# glmnet: cv.glmnet uses type.measure = "class", so cvm/cvsd at lambda.1se
# are already the mean/sd of the CV misclassification error across folds.
lam_idx <- which.min(abs(glmnet_mod$lambda - glmnet_mod$lambda.1se))

member_names <- c("catboost", "rf", "knn", "nnet", "glmnet")
cv_mean <- c(
  catboost = mean(fold_acc$catboost),
  rf       = mean(fold_acc$rf),
  knn      = mean(knn_mod$cv_acc_per_k),  # only the fold-averaged curve was saved
  nnet     = mean(fold_acc$nnet),
  glmnet   = 1 - glmnet_mod$cvm[lam_idx]
)
cv_sd <- c(
  catboost = sd(fold_acc$catboost),
  rf       = sd(fold_acc$rf),
  knn      = NA_real_,                      # per-fold values not saved
  nnet     = sd(fold_acc$nnet),
  glmnet   = glmnet_mod$cvsd[lam_idx]
)

# kNN's across-fold SD was not saved; approximate it with the pooled SD of
# the other models (training-only information).
pooled_sd <- sqrt(mean(cv_sd[!is.na(cv_sd)]^2))
cv_sd["knn"] <- pooled_sd

scores <- cv_mean - cv_sd

tau <- pooled_sd
w   <- exp(scores / tau)
w   <- w / sum(w)

weights_table <- data.frame(
  model   = member_names,
  cv_mean = cv_mean,
  cv_sd   = cv_sd,
  score   = scores,
  weight  = w
)
print(weights_table, row.names = FALSE, digits = 3)
cat(sprintf("tau = %.4f\n", tau))


# ── The ensemble as a predictive model ────────────────────────────────────────
# Built only when training from scratch; when the serialized ensemble was
# loaded it is already restored above.

if (!ensemble_loaded) {

ensemble <- list(
    members    = names(base_probas),
    weights    = setNames(w, names(scores)),
    tau        = tau,
    scores     = scores,
    base       = list(
      catboost = list(fit = catboost_fit, mod = catboost_mod),
      rf       = rf_fit,
      knn      = knn_mod,
      nnet     = list(net = nnet_net, meta = nnet_meta),
      glmnet   = glmnet_mod
    ),
    predict_proba = function(df) {
      P <- lapply(base_probas, function(f) f(df))
      # All members return columns in the same order ("0","1","2")
      out <- Reduce(`+`, Map(`*`, P, w[ names(P) ]))
      out / rowSums(out)
    },
    predict = function(df) {
      p <- ensemble$predict_proba(df)
      factor(y_levels[max.col(p, ties.method = "first")], levels = y_levels)
    }
  )
    
  saveRDS(ensemble, ENSEMBLE_FILE)

}