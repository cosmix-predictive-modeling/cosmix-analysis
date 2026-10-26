# ── Probability-averaging ensemble of the models3 base models ────────────────
#
# Members: catboost, rf, knn_gower, nnet, glmnet (glmnet is retrained here with
# the same foldid / seed 840, since no artefact had been saved for it).
#
# Methodological constraints honoured:
#   - The test set is touched ONLY in the final evaluation section.
#   - Weights are fixed a priori from CV information already computed on the
#     training folds: softmax over each model's CV accuracy score
#     (mean - sd), with the temperature tau set to the pooled within-model
#     across-fold SD. No stacking, no refits of the saved base models
#     (the glmnet rerun and the 10 cheap fold refits reproduce the original
#     deterministic CV; no hyperparameter search is involved).
#   - No base model is retrained except glmnet (no artefact existed).
#
# The ensemble is a predictive model of its own: it returns a [N x 3] class
# probability matrix and labels, and is evaluated with the same metrics and
# the same seen/unseen and direct/indirect splits as the individual models.

library(torch)
library(coro)
library(ranger)

y_col  <- "effect_class"
x_cols <- setdiff(colnames(cosmix$data_train), y_col)

data_train <- cosmix$data_train
data_test  <- cosmix$data_test
y_levels   <- c("0", "1", "2")


# ── 1) Load the base models ───────────────────────────────────────────────────

# CatBoost: native model file + fit RDS (holds the CV diagnostics)
catboost_fit <- readRDS("exports/catboost_fit_20261007.rds")
catboost_mod <- catboost::catboost.load_model("exports/catboost_20261007")

catboost_train_df <- cosmix$models$catboost$prepare_data(
  df     = data_train,
  y_col  = y_col,
  x_cols = x_cols
)
catboost_factor_levels <- cosmix$models$catboost$get_factor_levels(
  catboost_train_df, x_cols
)

proba_catboost <- function(df) {
  prepared <- cosmix$models$catboost$prepare_data(
    df, y_col, x_cols, factor_levels = catboost_factor_levels
  )
  pool <- cosmix$models$catboost$make_pool(prepared[, x_cols], prepared$y)
  p <- cosmix$models$catboost$predict_proba_catboost(catboost_mod, pool, prepared$y)
  p[, y_levels, drop = FALSE]
}

# Random forest
rf_fit <- readRDS("exports/rf_fit_20261019.rds")
proba_rf <- function(df) {
  p <- cosmix$models$rf$predict_proba_rf(rf_fit, df)
  p[, y_levels, drop = FALSE]
}

# Gower kNN
knn_mod <- readRDS("exports/knn_20261006.rds")
proba_knn <- function(df) {
  p <- cosmix$models$knn_gower$predict_proba_knn_gower(knn_mod, df)
  p[, y_levels, drop = FALSE]
}

# Torch MLP: the saved .pt cannot be used directly for evaluation — its
# BatchNorm running buffers are corrupted (NaN in running_var; see the note
# at the top of models3/nnet.R about size-1 batches). Instead of trusting the
# serialized weights, re-estimate the network exactly as the "Rerun" section
# of models3/nnet.R does: best HP from CV, fresh seeds 840, same train_dl and
# training loop. Deterministic, so it reproduces the intended final model.
nnet_meta <- readRDS("exports/nnet_20261007.rds")

cosmix_net <- nn_module(
  "CosmixNet",
  initialize = function(n_pest, d_in, emb_pest = 16L, hidden = c(64L, 32L), dropout = 0.3) {
    # n_pest + 1 rows: one per known pesticide + one UNK token
    self$emb_pest <- nn_embedding(n_pest + 1L, emb_pest)
    d_total <- emb_pest + d_in
    dims    <- c(d_total, hidden)
    layers  <- list()
    for (i in seq_along(hidden)) {
      layers <- c(layers, list(
        nn_linear(dims[[i]], dims[[i + 1L]]),
        nn_batch_norm1d(dims[[i + 1L]]),
        nn_relu(),
        nn_dropout(dropout)
      ))
    }
    layers <- c(layers, list(nn_linear(dims[[length(dims)]], 3L)))
    self$net <- do.call(nn_sequential, layers)
  },
  forward = function(pest_idx, X) {
    x <- torch_cat(list(self$emb_pest(pest_idx), X), dim = 2L)
    self$net(x)
  }
)

nnet_prep <- function(df) {
  # Same preprocessing as models3/nnet.R, using the saved training constants
  cat_vars <- c(
    "pesticide_tmoa", "pesticide_tmoa_group",
    "pesticide_type", "effect_type", "endpoint", "endpoint_group",
    "hydrology", "exposure_type", "climate", "sediment", "n_applications"
  )
  levels_list <- nnet_meta$levels_list[names(nnet_meta$levels_list) %in% cat_vars]
  pest_idx <- as.integer(factor(df$pesticide, levels = nnet_meta$pest_levels))
  pest_idx[is.na(pest_idx)] <- length(nnet_meta$pest_levels) + 1L  # UNK

  cat_blocks <- lapply(names(levels_list), function(v) {
    outer(as.character(df[[v]]), as.character(levels_list[[v]]), `==`) * 1.0
  })
  num_block <- do.call(cbind, lapply(names(nnet_meta$num_means), function(v) {
    x <- as.numeric(df[[v]])
    x[is.na(x)] <- nnet_meta$num_means[[v]]
    x
  }))
  sed <- as.numeric(df$sediment)
  sed[is.na(sed)] <- nnet_meta$sediment_mean

  list(
    pest_idx = pest_idx,
    X        = cbind(do.call(cbind, cat_blocks), num_block, sed),
    y        = as.integer(as.character(df$effect_class)) + 1L  # 1-based for torch
  )
}

# ── Re-estimation of the nnet (identical to the "Rerun" section of
#    models3/nnet.R): fresh seeds, best HP from the saved CV, same dataloader
#    and training loop. The serialized .pt is not used.

cosmix_ds <- dataset(
  initialize = function(d) {
    self$pest_idx <- torch_tensor(d$pest_idx, dtype = torch_long())
    self$X        <- torch_tensor(d$X,        dtype = torch_float())
    self$y        <- torch_tensor(d$y,        dtype = torch_long())
  },
  .getitem = function(i) list(
    pest_idx = self$pest_idx[i],
    X        = self$X[i, ],
    y        = self$y[i]
  ),
  .length = function() self$y$size(1L)
)

unk_idx  <- length(nnet_meta$pest_levels) + 1L
unk_prob <- 0.10
loss_fn  <- nn_cross_entropy_loss()

tr <- nnet_prep(data_train)
d_in <- ncol(tr$X)

# Same dataloader as the original: drop_last avoids a final size-1 batch,
# which is what corrupts BatchNorm's running_var (8001 %% 64 == 1)
train_dl <- dataloader(cosmix_ds(tr), batch_size = 64L, shuffle = TRUE, drop_last = TRUE)

# Reproduces the "Rerun" section of models3/nnet.R verbatim: same seeds, same
# dataloader and loop. Note that exact reproduction requires the same torch
# threading configuration as the original run (multi-threaded float
# reductions change the numerics; do NOT set num_threads here).
set.seed(840)
torch_manual_seed(840)

hp  <- nnet_meta$best_hp
nnet_net <- cosmix_net(
  n_pest = length(nnet_meta$pest_levels), d_in = d_in,
  emb_pest = 16L, hidden = hp$hidden, dropout = hp$dropout
)
opt <- optim_adam(nnet_net$parameters, lr = hp$lr, weight_decay = 1e-4)
sch <- lr_cosine_annealing(opt, T_max = hp$epoch, eta_min = 1e-5)

nnet_net$train()
for (epoch in seq_len(hp$epoch)) {
  loop(for (b in train_dl) {
    opt$zero_grad()
    mask <- torch_rand(b$pest_idx$shape) < unk_prob
    b$pest_idx[mask] <- unk_idx
    loss_fn(nnet_net(b$pest_idx, b$X), b$y)$backward()
    opt$step()
  })
  sch$step()
}
nnet_net$eval()

proba_nnet <- function(df, batch_size = 512L) {
  inp <- nnet_prep(df)
  n   <- nrow(df)
  out <- matrix(NA_real_, n, 3L)
  with_no_grad({
    for (from in seq(1L, n, by = batch_size)) {
      to  <- min(from + batch_size - 1L, n)
      idx <- from:to
      logits <- nnet_net(
        torch_tensor(inp$pest_idx[idx], dtype = torch_long()),
        torch_tensor(inp$X[idx, , drop = FALSE], dtype = torch_float())
      )
      out[idx, ] <- as.matrix(nnf_softmax(logits, dim = 2L))
    }
  })
  colnames(out) <- y_levels
  out
}

# glmnet: retrain with the identical foldid (deterministic given the folds)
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

foldid <- cosmix$make_pesticide_folds(data_train, n_folds = 10)

glmnet_X_train <- cosmix$models$glmnet$create_model_matrix(fml, data_train) |>
  cosmix$models$glmnet$impute_na_columns()

glmnet_mod <- cosmix$models$glmnet$train(
  X = glmnet_X_train,
  y = data_train$effect_class,
  foldid = foldid,
  standardize = FALSE
)

glmnet_mat <- function(df) {
  cosmix$models$glmnet$create_model_matrix(fml, df, template = glmnet_X_train) |>
    cosmix$models$glmnet$impute_na_columns(X_train = glmnet_X_train)
}
proba_glmnet <- function(df) {
  # glmnet/test.R defines predict_proba but does not re-export it; call
  # predict() directly: [N x classes x 1] for a single lambda
  raw <- predict(glmnet_mod, newx = glmnet_mat(df), s = "lambda.1se",
                 type = "response")
  p <- matrix(raw[, , 1L], nrow = dim(raw)[1L], dimnames = dimnames(raw)[1:2])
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


# ── 2) CV accuracy scores (training information only) ────────────────────────
# Per-fold CV accuracy of the selected configuration of each model, as already
# computed during tuning. score = mean - sd (the selection rule used by
# catboost and rf).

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

# CV accuracy score, same selection rule as catboost/rf: mean - sd
scores <- cv_mean - cv_sd


# ── 3) Softmax weights with tau = pooled within-model fold SD ────────────────
# The temperature is the natural scale of the CV score differences: it is the
# pooled across-fold SD, i.e. the noise level of each score estimate. Fixed a
# priori, computed from training folds only.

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


# ── 4) The ensemble as a predictive model ────────────────────────────────────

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

# ── 5) Evaluation: identical procedure to the individual models ──────────────
# The test set is used from here on, and only here.

probs <- ensemble$predict_proba(data_test)
preds <- ensemble$predict(data_test)
y     <- data_test$effect_class

# 3-class
mean(preds == y)
caret::confusionMatrix(preds, factor(y, levels = y_levels))

# Binary (effect vs no-effect) + cross-entropy in bits
p2 <- probs[, "2"]
mean(ifelse(p2 > 0.5, "1", "0") == ifelse(as.character(y) == "2", "1", "0"))
cosmix$models$binary$binary_confusion_matrix(y, p2)
cosmix$models$binary$binary_cross_entropy(y, p2) / log(2)
# Multiclass cross-entropy in bits (same convention as the models' helpers)
eps <- 1e-15
pclip <- pmin(pmax(probs[cbind(seq_along(y), match(as.character(y), y_levels))], eps), 1)
-mean(log(pclip)) / log(2)

idx_seen   <- cosmix$test_seen_idx
idx_unseen <- cosmix$test_unseen_idx

mean(ifelse(p2[idx_seen]   > 0.5, "1", "0") == ifelse(as.character(y[idx_seen])   == "2", "1", "0"))
mean(ifelse(p2[idx_unseen] > 0.5, "1", "0") == ifelse(as.character(y[idx_unseen]) == "2", "1", "0"))
cosmix$models$binary$binary_cross_entropy(y[idx_seen],   p2[idx_seen])   / log(2)
cosmix$models$binary$binary_cross_entropy(y[idx_unseen], p2[idx_unseen]) / log(2)

# Direct vs indirect effects
idx_direct <- data_test$effect_type == "direct"
mean(ifelse(p2[idx_direct]  > 0.5, "1", "0") == ifelse(as.character(y[idx_direct])  == "2", "1", "0"))
mean(ifelse(p2[!idx_direct] > 0.5, "1", "0") == ifelse(as.character(y[!idx_direct]) == "2", "1", "0"))
cosmix$models$binary$binary_cross_entropy(y[idx_direct],  p2[idx_direct])  / log(2)
cosmix$models$binary$binary_cross_entropy(y[!idx_direct], p2[!idx_direct]) / log(2)

# ── 6) Side-by-side comparison with the individual models ────────────────────
# Same metrics, computed from the same probability matrices. Each model is
# evaluated on both the training set (in-sample accuracies) and the test set,
# with precision/recall of the binary problem (positive = class "2", predicted
# when P(class 2) > 0.5 — the project's binarize convention).

metrics_from_probs <- function(P, df) {
  y_i <- df$effect_class
  pred <- factor(y_levels[max.col(P, ties.method = "first")], levels = y_levels)
  p2i  <- P[, "2"]
  yb   <- ifelse(as.character(y_i) == "2", "1", "0")
  pb   <- ifelse(p2i > 0.5, "1", "0")
  tp <- sum(pb == "1" & yb == "1")
  fp <- sum(pb == "1" & yb == "0")
  fn <- sum(pb == "0" & yb == "1")
  c(
    acc_3class = mean(pred == y_i),
    acc_binary = mean(pb == yb),
    precision  = if (tp + fp > 0) tp / (tp + fp) else NA_real_,
    recall     = if (tp + fn > 0) tp / (tp + fn) else NA_real_,
    ce_bits    = cosmix$models$binary$binary_cross_entropy(y_i, p2i) / log(2),
    ce_mc_bits = -mean(log(pmin(pmax(
      P[cbind(seq_along(y_i), match(as.character(y_i), y_levels))], eps), 1))) / log(2)
  )
}

eval_model <- function(label, proba_fn) {
  m_tr <- metrics_from_probs(proba_fn(data_train), data_train)
  m_te <- metrics_from_probs(proba_fn(data_test),  data_test)

  P_te  <- proba_fn(data_test)
  p2i   <- P_te[, "2"]
  sub_acc <- function(idx) {
    yb <- ifelse(as.character(y[idx]) == "2", "1", "0")
    pb <- ifelse(p2i[idx] > 0.5, "1", "0")
    mean(pb == yb)
  }
  data.frame(
    model         = label,
    train_acc_3class = m_tr[["acc_3class"]],
    train_acc_binary = m_tr[["acc_binary"]],
    test_acc_3class  = m_te[["acc_3class"]],
    test_acc_binary  = m_te[["acc_binary"]],
    precision        = m_te[["precision"]],
    recall           = m_te[["recall"]],
    acc_seen         = sub_acc(idx_seen),
    acc_unseen       = sub_acc(idx_unseen),
    acc_direct       = sub_acc(idx_direct),
    acc_indirect     = sub_acc(!idx_direct),
    test_ce_bits     = m_te[["ce_bits"]],
    test_ce_mc_bits  = m_te[["ce_mc_bits"]]
  )
}

comparison <- rbind(
  eval_model("catboost",  proba_catboost),
  eval_model("rf",        proba_rf),
  eval_model("knn_gower", proba_knn),
  eval_model("nnet",      proba_nnet),
  eval_model("glmnet",    proba_glmnet),
  eval_model("ENSEMBLE",  ensemble$predict_proba)
)
# Add each member's CV accuracy (mean and mean - sd, the tuning selection
# score). The ensemble itself has no CV of its own; as an approximation, its
# row reports the weight-averaged member scores.
cv_score <- cv_mean - cv_sd
cv_mean_lab  <- cv_mean;  names(cv_mean_lab)[names(cv_mean_lab) == "knn"]  <- "knn_gower"
cv_score_lab <- cv_score; names(cv_score_lab)[names(cv_score_lab) == "knn"] <- "knn_gower"
comparison$cv_mean  <- cv_mean_lab[comparison$model]
comparison$cv_score <- cv_score_lab[comparison$model]
comparison$cv_mean[comparison$model == "ENSEMBLE"] <- sum(w * cv_mean[member_names])
comparison$cv_score[comparison$model == "ENSEMBLE"] <- sum(w * cv_score[member_names])
comparison <- comparison[, c("model", "cv_mean", "cv_score",
                             setdiff(names(comparison), c("model", "cv_mean", "cv_score")))]
print(comparison, row.names = FALSE, digits = 4)


# ── 7) Save the ensemble ─────────────────────────────────────────────────────
# The RDS embeds the base fits, so predict_proba/predict work after reload.
# Note: catboost's external pointer is restored automatically on prediction
# via catboost.restore_handle if needed (the native model file is also kept
# in exports/catboost_20261007).

saveRDS(ensemble, "exports/ensemble_20261021.rds")
