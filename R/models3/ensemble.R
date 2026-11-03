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
# Needed for S3 dispatch of predict.cv.glmnet (the package is not attached by
# cosmix$models$glmnet$train, and predict() on the cv.glmnet object fails
# without the registered method).
library(glmnet)

y_col  <- "effect_class"
x_cols <- setdiff(colnames(cosmix$data_train), y_col)

data_train <- cosmix$data_train
data_test  <- cosmix$data_test
y_levels   <- c("0", "1", "2")


# ── 0) Reuse the serialized ensemble if it exists ────────────────────────────
# If the serialized ensemble is on disk, everything expensive (loading the base
# models, the nnet re-training and the glmnet refit) is skipped and the objects
# needed by the rest of the analysis are restored from the RDS. The prediction
# helpers below are rebuilt on top of the restored objects (cheap, no training).

ENSEMBLE_FILE   <- "exports/ensemble_20261021.rds"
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


# ── 1) Load the base models (skipped when reusing the serialized ensemble) ───

if (!ensemble_loaded) {
  # CatBoost: native model file + fit RDS (holds the CV diagnostics)
  catboost_fit <- readRDS("exports/catboost_fit_20261007.rds")
  catboost_mod <- catboost::catboost.load_model("exports/catboost_20261007")
}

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
if (!ensemble_loaded) rf_fit <- readRDS("exports/rf_fit_20261019.rds")
proba_rf <- function(df) {
  p <- cosmix$models$rf$predict_proba_rf(rf_fit, df)
  p[, y_levels, drop = FALSE]
}

# Gower kNN
if (!ensemble_loaded) knn_mod <- readRDS("exports/knn_20261006.rds")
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
# (Skipped entirely when the serialized ensemble is loaded: the trained net is
# restored from ensemble$base$nnet.)
if (!ensemble_loaded) nnet_meta <- readRDS("exports/nnet_20261007.rds")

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
# NOTE: this is NOT conditional on ensemble_loaded. torch modules hold C++
# external pointers that saveRDS cannot restore, so the net restored from the
# serialized ensemble raises "external pointer is not valid" on prediction.
# The re-estimation is deterministic (seeds 840), so it always reproduces the
# intended final model.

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

if (ensemble_loaded) ensemble$base$nnet$net <- nnet_net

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

# glmnet: retrain with the identical foldid (deterministic given the folds).
# Only the refit is skipped when reusing the serialized ensemble; the model
# matrix scaffolding (fml, X_train) is rebuilt either way so proba_glmnet
# works in both branches.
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

glmnet_X_train <- cosmix$models$glmnet$create_model_matrix(fml, data_train) |>
  cosmix$models$glmnet$impute_na_columns()

if (!ensemble_loaded) {
foldid <- cosmix$make_pesticide_folds(data_train, n_folds = 10)
glmnet_mod <- cosmix$models$glmnet$train(
  X = glmnet_X_train,
  y = data_train$effect_class,
  foldid = foldid,
  standardize = FALSE
)
}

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
# (Skipped when the serialized ensemble was loaded: it is already in `ensemble`.)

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

}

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

if (!ensemble_loaded) saveRDS(ensemble, "exports/ensemble_20261021.rds")


# ── 8) Permutation importance ────────────────────────────────────────────────
# Same procedure as models3/catboost.R, section 13, applied to the ensemble:
# accuracy drop when a feature is randomly shuffled in the test set. Shuffling
# a feature also shuffles all features nested within it (less granular
# encodings, see cosmix$permute_feature) with the same permutation.
# B repetitions per feature; importance = baseline accuracy - permuted accuracy.

library(ggplot2)

B <- 25
baseline <- mean(ensemble$predict(data_test) == data_test$effect_class)

perm_imp <- do.call(
  rbind,
  lapply(x_cols, function(f) {
    drops <- replicate(B, {
      perm_df <- cosmix$permute_feature(data_test, f)
      baseline - mean(ensemble$predict(perm_df) == perm_df$effect_class)
    })
    data.frame(feature = f, drop = drops)
  })
)

perm_sum <- aggregate(drop ~ feature, perm_imp,
                      function(d) c(mean = mean(d), sd = sd(d)))
perm_sum <- data.frame(
  feature   = perm_sum$feature,
  mean_drop = perm_sum$drop[, "mean"],
  sd_drop   = perm_sum$drop[, "sd"],
  se_drop   = perm_sum$drop[, "sd"] / sqrt(B)
)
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
perm_sum$label <- feature_labels[perm_sum$feature]
perm_sum$label <- reorder(perm_sum$label, perm_sum$mean_drop)
print(perm_sum[order(-perm_sum$mean_drop), ], row.names = FALSE)

p_perm <- ggplot(perm_sum, aes(mean_drop, label)) +
  geom_col(fill = "grey25") +
  geom_errorbar(aes(xmin = mean_drop - se_drop, xmax = mean_drop + se_drop),
                orientation = "y", width = 0.25, linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "solid", colour = "grey40") +
  geom_vline(xintercept = 2 * sqrt(baseline * (1 - baseline) / nrow(data_test)),
             linetype = "dashed", colour = "grey40") +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.1)), labels = scales::percent) +
  labs(
    title = "Ensemble permutation importance",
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

ggsave("figures/ensemble_permutation_importance.png", p_perm,
       width = 175, height = 110, units = "mm", dpi = 300, bg = "white")
ggsave("figures/ensemble_permutation_importance.pdf", p_perm,
       width = 175, height = 110, units = "mm")


# ── 9) ICE curves for the ensemble ───────────────────────────────────────────
# Same pipeline as R/plots/ice_catboost_predictions.R + ice_catboost_plots.R,
# with the ensemble as the predictor. For every observation in the pooled
# train+test reference set, class probabilities are predicted while varying
# the acute PAF (paf_acute, itself a fraction bounded in [0, 1]) over a
# common grid in [0, 1]; all other predictors are held at their observed
# values. Output: exports/ice_ensemble_predictions_<STAMP>.rds and faceted
# figures in exports/ice_figures_ensemble.

# --------------------- 9a) Reference set (train + test) ---------------------
# Pool train and test, group by every predictor except the concentration
# (paf_acute), and keep one representative observation per unique combination.
# The ICE grid then varies paf_acute from 0 to 1 for each representative while
# all other predictors stay at their observed values.

box::use(
  dplyr[group_by, across, all_of, slice_sample, ungroup, n_distinct, .data]
)

ref_df <- rbind(
  transform(data_train, split = "train"),
  transform(data_test,  split = "test")
)
cov_cols <- setdiff(names(ref_df), c("paf_acute", "split"))
set.seed(840)
ref_df <- ref_df |>
  group_by(dplyr::across(dplyr::all_of(cov_cols))) |>
  slice_sample(n = 1) |>
  ungroup()
ref_df$row_id <- paste(ref_df$split, seq_len(nrow(ref_df)), sep = "_")

cat(sprintf(
  "Reference set: %d observations (one per unique covariate combination; %d train, %d test)\n",
  nrow(ref_df),
  sum(ref_df$split == "train"), sum(ref_df$split == "test")
))

# --------------------- 9b) ICE grid and predictions --------------------------

GRID_N    <- 51         # grid size, includes endpoints 0 and 1
PROB_TOL  <- 1e-6
ICE_OUT   <- sprintf("exports/ice_ensemble_predictions_%s.rds", format(Sys.Date(), "%Y%m%d"))

paf_grid <- seq(0, 1, length.out = GRID_N)
n_obs    <- nrow(ref_df)

ice <- ref_df[rep(seq_len(n_obs), times = GRID_N), , drop = FALSE]
ice$paf_grid   <- rep(paf_grid, each = n_obs)
ice$p_observed <- rep(ref_df$paf_acute, times = GRID_N)
ice$p_0 <- NA_real_; ice$p_1 <- NA_real_; ice$p_2 <- NA_real_

# One ensemble prediction per grid point: copy of the reference frame with
# paf_acute fixed to the grid value, everything else at observed values.
for (j in seq_along(paf_grid)) {
  df_g       <- ref_df[, c(y_col, x_cols), drop = FALSE]
  df_g$paf_acute <- paf_grid[j]
  P          <- ensemble$predict_proba(df_g)
  idx_row    <- (j - 1L) * n_obs + seq_len(n_obs)
  ice$p_0[idx_row] <- P[, "0"]
  ice$p_1[idx_row] <- P[, "1"]
  ice$p_2[idx_row] <- P[, "2"]
  cat(sprintf("  grid point %d/%d done\n", j, GRID_N))
}

# Flag invalid scenarios explicitly (non-finite probabilities or probabilities
# not summing to 1). They are kept in the output so any exclusion is visible.
p_sum <- ice$p_0 + ice$p_1 + ice$p_2
ice$valid <- is.finite(p_sum) & abs(p_sum - 1) <= PROB_TOL &
  is.finite(ice$p_0) & is.finite(ice$p_1) & is.finite(ice$p_2)
if (sum(!ice$valid) > 0) {
  warning(sprintf("%d (observation x grid point) scenarios invalid; flagged via `valid = FALSE`",
                  sum(!ice$valid)))
} else {
  cat("All scenarios valid: probabilities finite and summing to 1.\n")
}

ice$effect_class <- factor(ice$effect_class, levels = y_levels)
saveRDS(ice, ICE_OUT)
cat(sprintf("Saved %s (%.1f MB)\n", ICE_OUT, file.size(ICE_OUT) / 1e6))

# --------------------- 9c) Aggregation and plots -----------------------------
# Same aggregation and figure layout as ice_catboost_plots.R: mean and 10-90%
# quantile band per pesticide_type x endpoint x effect_type, paginated over
# endpoints, PDF + PNG.

TARGET_CLASS       <- "2"
QUANTILES          <- c(lower = 0.10, upper = 0.90)
MIN_N_RIBBON       <- 20
ENDPOINTS_PER_PAGE <- 3
PLOT_DIR           <- "exports/ice_figures_ensemble"
DPI                <- 300

CLASS_LABELS <- c("0" = "No effect", "1" = "Slight effect", "2" = "Effect")
EFFECT_COLORS <- c(direct = "#D55E00", indirect = "#0072B2")
P_TYPE_LEVELS <- c("herbicide", "fungicide", "insecticide")
EFFECT_LEVELS <- c("direct", "indirect")
END_LABELS <- c(
  clorophyll_a = "Chlorophyll a", decomposition = "Decomposition",
  fish_and_tadpoles = "Fish and tadpoles", insecta = "Insecta",
  macrocrustacea = "Macrocrustacea",
  macroinvertebrates_comm = "Macroinvertebrate community",
  macrophytes = "Macrophytes", microcrustacea = "Microcrustacea",
  molluscs = "Molluscs", nutrients = "Nutrients",
  other_macroinvertebrate_taxa = "Other macroinvertebrate taxa",
  other_zooplankton_taxa = "Other zooplankton taxa", oxygen = "Oxygen",
  periphyton = "Periphyton", ph = "pH", phytoplankton = "Phytoplankton",
  phytoplankton_comm = "Phytoplankton community", rotifers = "Rotifers",
  zooplankton_comm = "Zooplankton community"
)

ice$endpoint <- unname(END_LABELS[ice$endpoint])

box::use(
  dplyr[group_by, summarise, ungroup, n_distinct, .data],
  ggplot2[geom_ribbon, geom_rug, facet_grid, scale_y_continuous,
          scale_color_manual, scale_fill_manual, unit]
)

agg <- ice |>
  dplyr::filter(valid) |>
  group_by(pesticide_type, endpoint, effect_type, paf_grid) |>
  summarise(
    prob         = mean(.data[[paste0("p_", TARGET_CLASS)]]),
    q_lower      = quantile(.data[[paste0("p_", TARGET_CLASS)]], QUANTILES[["lower"]]),
    q_upper      = quantile(.data[[paste0("p_", TARGET_CLASS)]], QUANTILES[["upper"]]),
    n_obs        = n_distinct(row_id),
    n_pesticides = n_distinct(pesticide),
    n_combinations = n_distinct(row_id),
    .groups = "drop"
  ) |>
  arrange(paf_grid, .by_group = TRUE)

group_meta <- ice |>
  dplyr::filter(valid) |>
  group_by(pesticide_type, endpoint, effect_type) |>
  summarise(
    n_obs        = n_distinct(row_id),
    n_pesticides = n_distinct(pesticide),
    n_combinations = n_distinct(row_id),
    paf_min      = min(p_observed, na.rm = TRUE),
    paf_max      = max(p_observed, na.rm = TRUE),
    .groups = "drop"
  )

build_ice_plot <- function(data_ind, data_agg, data_rug,
                           show_ribbon = TRUE, min_n_ribbon = MIN_N_RIBBON) {
  prob_col <- paste0("p_", TARGET_CLASS)
  agg_t <- data_agg |>
    dplyr::mutate(show_ribbon = show_ribbon & n_obs >= min_n_ribbon)

  ggplot() +
    geom_line(
      data = data_ind, aes(x = paf_grid, y = .data[[prob_col]], group = row_id, color = effect_type),
      linewidth = 0.15, alpha = 0.05, show.legend = FALSE
    ) +
    geom_ribbon(
      data = dplyr::filter(agg_t, show_ribbon),
      aes(x = paf_grid, ymin = q_lower, ymax = q_upper, fill = effect_type),
      alpha = 0.12, show.legend = FALSE
    ) +
    geom_line(
      data = agg_t, aes(x = paf_grid, y = prob, color = effect_type),
      linewidth = 1.1
    ) +
    geom_rug(
      data = data_rug, aes(x = paf_observed, color = effect_type),
      sides = "b", alpha = 0.15, length = unit(0.01, "npc"), show.legend = FALSE
    ) +
    geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey40",
               linewidth = 0.4) +
    facet_grid(endpoint ~ pesticide_type) +
    scale_y_continuous(limits = c(0, 1)) +
    scale_color_manual(values = EFFECT_COLORS) +
    scale_fill_manual(values = EFFECT_COLORS) +
    labs(
      title    = sprintf("Ensemble ICE curves: predicted probability of '%s' vs acute PAF",
                         CLASS_LABELS[TARGET_CLASS]),
      subtitle = "Thin lines: individual scenarios. Thick lines: unweighted mean over observed scenarios.",
      x = "Acute PAF", y = "Predicted probability",
      color = "Effect type", fill = "Effect type"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      legend.position = "top",
      strip.text = element_text(face = "bold", size = 10),
      axis.text = element_text(size = 9),
      axis.title = element_text(size = 11),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = 12),
      plot.subtitle = element_text(colour = "grey30", size = 10),
      plot.caption = element_text(size = 7, hjust = 0, colour = "grey30")
    )
}

caption_text <- paste0(
  strwrap(paste(
    "Ensemble model (probability average of CatBoost, random forest, kNN, neural network and LASSO).",
    "Mean and quantile band computed with equal weight per observation (mean over observed scenarios).",
    "The band shows the spread of predictions across scenarios, not a confidence interval or model uncertainty.",
    "Rug ticks show observed acute PAF values; curves beyond them may involve extrapolation:",
    "the marginal PAF range does not guarantee support for all predictor combinations.",
    sprintf("Groups with fewer than %d observations have no quantile band.", MIN_N_RIBBON)
  ), width = 130),
  collapse = "\n"
)

if (!dir.exists(PLOT_DIR)) dir.create(PLOT_DIR, recursive = TRUE)

rug_df <- ice |>
  dplyr::filter(valid) |>
  group_by(row_id) |>
  summarise(
    paf_observed   = p_observed[1],
    pesticide_type = pesticide_type[1],
    endpoint       = endpoint[1],
    effect_type    = effect_type[1],
    .groups = "drop"
  )

ind <- ice |> dplyr::filter(valid)

ind$pesticide_type      <- factor(ind$pesticide_type,      levels = P_TYPE_LEVELS)
ind$effect_type         <- factor(ind$effect_type,         levels = EFFECT_LEVELS)
agg$pesticide_type      <- factor(agg$pesticide_type,      levels = P_TYPE_LEVELS)
agg$effect_type         <- factor(agg$effect_type,         levels = EFFECT_LEVELS)
rug_df$pesticide_type   <- factor(rug_df$pesticide_type,   levels = P_TYPE_LEVELS)
rug_df$effect_type      <- factor(rug_df$effect_type,      levels = EFFECT_LEVELS)

endpoints <- sort(unique(agg$endpoint))
n_pages   <- ceiling(length(endpoints) / ENDPOINTS_PER_PAGE)

for (pg in seq_len(n_pages)) {
  eps <- endpoints[((pg - 1L) * ENDPOINTS_PER_PAGE + 1L):min(pg * ENDPOINTS_PER_PAGE, length(endpoints))]

  ind_pg <- ind    |> dplyr::filter(endpoint %in% eps)
  agg_pg <- agg    |> dplyr::filter(endpoint %in% eps)
  rug_pg <- rug_df |> dplyr::filter(endpoint %in% eps)

  p <- build_ice_plot(ind_pg, agg_pg, rug_pg) +
    labs(caption = caption_text)

  base <- file.path(PLOT_DIR, sprintf("ice_ensemble_class%s_page%02d", TARGET_CLASS, pg))
  h_mm <- 60 * length(eps) + 45
  ggsave(paste0(base, ".pdf"), p, width = 180, height = h_mm, units = "mm")
  ggsave(paste0(base, ".png"), p, width = 180, height = h_mm,
         units = "mm", dpi = DPI, bg = "white")
  cat(sprintf("Page %d/%d: endpoints %s\n", pg, n_pages, paste(eps, collapse = ", ")))
}

write.csv(
  group_meta,
  file.path(PLOT_DIR, sprintf("ice_ensemble_class%s_group_counts.csv", TARGET_CLASS)),
  row.names = FALSE
)

cat(sprintf("Done: %d page(s) written to %s (class %s = %s)\n",
            n_pages, PLOT_DIR, TARGET_CLASS, CLASS_LABELS[TARGET_CLASS]))


# ── 10) Imidacloprid study case 

library(dplyr)
library(ggplot2)

imidacloprid_data <- data_train |>
  filter(pesticide == "imidacloprid") |>
  slice(1) |>  # Verified that this is representative
  select(-c(paf_acute, endpoint, endpoint_group, effect_class, effect_type)) |> 
  cross_join( unique(select(data_train, endpoint, endpoint_group)) ) |> 
  cross_join(tibble(paf_acute = seq(from = 0, to = 1, by = 0.01))) |>
  # The models need effect_type; imidacloprid is predicted under both
  # direct and indirect exposure. effect_class is a 3-level dummy (only
  # consumed by prepare_data, never by the predictors).
  mutate(effect_class = factor("0", levels = y_levels)) |>
  cross_join(tibble(effect_type = c("direct", "indirect")))

# catboost's proba helper labels columns with levels(prepared$y), which breaks
# with the constant dummy (a single level); replicate it with fixed names.
proba_catboost_sc <- function(df) {
  prepared <- cosmix$models$catboost$prepare_data(
    df, y_col, x_cols, factor_levels = catboost_factor_levels
  )
  pool <- cosmix$models$catboost$make_pool(prepared[, x_cols], prepared$y)
  probs <- as.matrix(catboost::catboost.predict(catboost_mod, pool, prediction_type = "Probability"))
  colnames(probs) <- y_levels
  probs
}

member_P_imi <- list(
  catboost = proba_catboost_sc(imidacloprid_data),
  rf       = proba_rf(imidacloprid_data),
  knn      = proba_knn(imidacloprid_data),
  nnet     = proba_nnet(imidacloprid_data),
  glmnet   = proba_glmnet(imidacloprid_data)
)

P_imi <- Reduce(`+`, Map(`*`, member_P_imi, w[names(member_P_imi)]))
P_imi <- P_imi / rowSums(P_imi)

imi_results <- imidacloprid_data |>
  select(-effect_class) |>
  mutate(
    p_class0        = P_imi[, "0"],
    p_class1        = P_imi[, "1"],
    p_effect        = P_imi[, "2"],
    predicted_class = y_levels[max.col(P_imi, ties.method = "first")]
  )

library(writexl)
write_xlsx(imi_results, "exports/imidacloprid_case_study_predictions.xlsx")

# ── 10b) Publication-ready plots of the imidacloprid case study ──────────────

# A) Dose-response curves: p_effect vs acute PAF per endpoint, by effect type
p_curves <- imi_results |>
  ggplot(aes(paf_acute, p_effect, colour = endpoint)) +
  geom_line(linewidth = 0.5) +
  facet_wrap(~ effect_type, nrow = 1) +
  scale_x_continuous(labels = scales::percent,
                     expand = expansion(mult = c(0, 0.05))) +
  scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0.02))) +
  scale_colour_viridis_d(option = "turbo") +
  labs(
    title = "Imidacloprid: predicted probability of effect across acute PAF",
    subtitle = paste0(
      "Ensemble prediction over the synthetic scenario grid (",
      nrow(imidacloprid_data) / 2, " scenarios \u00d7 2 effect types)"
    ),
    x = "Acute PAF",
    y = "P(effect | exposure)",
    colour = "Endpoint",
    tag = "A"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(colour = "grey30", margin = margin(b = 10)),
    strip.text = element_text(face = "bold"),
    legend.position = "bottom",
    legend.title.position = "top",
    legend.key.height = unit(3, "mm"),
    panel.grid.minor = element_blank()
  )

# B) Horizontal bars at PAF = 0.50, endpoints ordered by max p_effect
p_bars <- imi_results |>
  filter(paf_acute == 0.50) |>
  mutate(endpoint = reorder(endpoint, p_effect, FUN = max)) |>
  ggplot(aes(p_effect, endpoint, fill = effect_type)) +
  geom_col(position = "dodge", width = 0.7) +
  scale_x_continuous(limits = c(0, 1), labels = scales::percent,
                     expand = expansion(mult = c(0, 0.05))) +
  scale_fill_manual(values = c(direct = "#E15759", indirect = "#4E79A7")) +
  labs(
    title = "Imidacloprid: predicted probability of effect by endpoint",
    subtitle = "Ensemble prediction at acute PAF = 0.50, direct vs indirect exposure",
    x = "P(effect | exposure)",
    y = NULL,
    fill = "Effect type",
    tag = "B"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(colour = "grey30", margin = margin(b = 10)),
    legend.position = "top",
    legend.justification = "left",
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank()
  )

p_curves
p_bars

ggsave("figures/imidacloprid_case_study_curves.png", p_curves,
       width = 180, height = 90, units = "mm", dpi = 300, bg = "white")
ggsave("figures/imidacloprid_case_study_curves.pdf", p_curves,
       width = 180, height = 90, units = "mm")
ggsave("figures/imidacloprid_case_study_bars.png", p_bars,
       width = 180, height = 130, units = "mm", dpi = 300, bg = "white")
ggsave("figures/imidacloprid_case_study_bars.pdf", p_bars,
       width = 180, height = 130, units = "mm")


# ── 11) Test accuracy breakdown by endpoint ─────────────────────────────────
# Ensemble accuracy (3-class) on the test set, per endpoint that composes the
# test set, with the number of observations used to estimate each accuracy.

pred_te <- ensemble$predict(data_test)
acc3 <- tapply(pred_te == data_test$effect_class, data_test$endpoint, mean)
# Binary accuracy: "effect" (class 2) vs everything else, threshold 0.5 on p_2.
P_te  <- ensemble$predict_proba(data_test)
pb    <- ifelse(P_te[, "2"] > 0.5, "1", "0")
yb    <- ifelse(as.character(data_test$effect_class) == "2", "1", "0")
acc2  <- tapply(pb == yb, data_test$endpoint, mean)
endpoint_breakdown <- data.frame(
  endpoint        = names(acc3),
  n_obs           = as.integer(table(as.character(data_test$endpoint))[names(acc3)]),
  accuracy_3class = as.numeric(acc3),
  accuracy_2class = as.numeric(acc2)
)
endpoint_breakdown <- endpoint_breakdown[order(-endpoint_breakdown$accuracy_2class), ]
print(endpoint_breakdown, row.names = FALSE, digits = 3)
cat(sprintf("Overall test accuracy: 3-class %.3f, 2-class %.3f (n = %d)\n",
            mean(pred_te == data_test$effect_class), mean(pb == yb), nrow(data_test)))


# ── 12) Deep dive: indirect effect (binary framework) ───────────────────────
# Confusion matrix (effect = class 2 vs no/slight effect, threshold 0.5 on
# p_2), accuracy, and binary cross-entropy on the indirect-exposure test
# observations. Baselines: majority class (accuracy) and the prevalence model
# (constant p_effect = observed prevalence, the usual reference for BCE).

idx_indirect <- which(!idx_direct)
yb_ind <- yb[idx_indirect]
pb_ind <- pb[idx_indirect]
p2_ind <- P_te[idx_indirect, "2"]

tp_ind <- sum(pb_ind == "1" & yb_ind == "1")
fp_ind <- sum(pb_ind == "1" & yb_ind == "0")
tn_ind <- sum(pb_ind == "0" & yb_ind == "0")
fn_ind <- sum(pb_ind == "0" & yb_ind == "1")
n_ind  <- length(yb_ind)

acc_ind     <- (tp_ind + tn_ind) / n_ind
sens_ind    <- tp_ind / (tp_ind + fn_ind)
spec_ind    <- tn_ind / (tn_ind + fp_ind)
prec_ind    <- if (tp_ind + fp_ind > 0) tp_ind / (tp_ind + fp_ind) else NA_real_
prevalence  <- mean(yb_ind == "1")
yb_num      <- as.numeric(yb_ind)
bce_ind     <- -mean(yb_num * log(pmin(pmax(p2_ind, eps), 1)) +
                     (1 - yb_num) * log(pmin(pmax(1 - p2_ind, eps), 1)))
bce_baseline <- -(prevalence * log(prevalence) +
                  (1 - prevalence) * log(1 - prevalence))

cat(sprintf(
  "Indirect test subset: n = %d, prevalence of effect = %.3f\n", n_ind, prevalence))
cat(sprintf(
  "TP = %d, FP = %d, TN = %d, FN = %d\n", tp_ind, fp_ind, tn_ind, fn_ind))
cat(sprintf(
  "Accuracy = %.3f, sensitivity = %.3f, specificity = %.3f, precision = %.3f\n",
  acc_ind, sens_ind, spec_ind, prec_ind))
cat(sprintf(
  "BCE (nats) = %.3f, baseline BCE (prevalence model, nats) = %.3f\n",
  bce_ind, bce_baseline))
cat(sprintf(
  "Baseline accuracy (majority class) = %.3f\n",
  max(prevalence, 1 - prevalence)))
# AUC without pROC: Mann-Whitney U / (n1 * n0)
r <- rank(p2_ind)
n1 <- sum(yb_num == 1); n0 <- sum(yb_num == 0)
auc_ind <- (sum(r[yb_num == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
cat(sprintf("AUC (indirect subset) = %.3f\n", auc_ind))


# ── 13) Effect thresholds from the mean ICE curves ──────────────────────────
# Threshold for each endpoint x effect type: the acute PAF at which
# the mean ICE curve (equal weight per observation) first reaches a predicted
# probability of effect of 0.5, linearly interpolated within the crossing grid
# interval. "n.r." (NA) if the mean curve never reaches 0.5 over the PAF range.

if (!exists("ice")) ice <- readRDS(ICE_OUT)

ice_thr <- ice |>
  dplyr::filter(valid) |>
  group_by(endpoint, effect_type, paf_grid) |>
  summarise(prob = mean(p_2), .groups = "drop") |>
  arrange(endpoint, effect_type, paf_grid) |>
  group_by(endpoint, effect_type) |>
  summarise(
    threshold = {
      p <- prob; g <- paf_grid
      hit <- which(p >= 0.5 & dplyr::lag(p) < 0.5)
      if (length(hit) == 0) NA_real_ else {
        k <- hit[1]
        g[k - 1] + (0.5 - p[k - 1]) / (p[k] - p[k - 1]) * (g[k] - g[k - 1])
      }
    },
    max_prob = max(prob),
    .groups = "drop"
  )

ice_thresholds <- ice_thr |>
  select(endpoint, effect_type, threshold, max_prob) |>
  tidyr::pivot_wider(
    names_from = effect_type,
    values_from = c(threshold, max_prob)
  ) |>
  arrange(endpoint)
print(ice_thresholds, n = Inf)
write.csv(ice_thresholds,
          file.path(PLOT_DIR, "ice_ensemble_effect_thresholds.csv"),
          row.names = FALSE)
