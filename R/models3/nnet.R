library(torch)
library(coro)

# ── Data preparation ───────────────────────────────────────────────────────────
# All factor levels and imputation values derived from training data only

cat_vars <- c(
  "pesticide_tmoa", "pesticide_tmoa_group",
  "pesticide_type", "effect_type", "endpoint", "endpoint_group",
  "hydrology", "exposure_type", "climate", "sediment", "n_applications"
)

pest_levels <- sort(unique(cosmix$data_train$pesticide))

num_vars <- c(
  "pesticide_log_henry", "pesticide_log_koc", "pesticide_log_kow",
  "paf_acute", "log_dt50"
)

# Levels for one-hot encoding (from training data)
levels_list <- lapply(cat_vars, function(v) sort(unique(cosmix$data_train[[v]])))
names(levels_list) <- cat_vars

# Imputation means for numeric variables (from training data)
num_means <- sapply(num_vars, function(v) mean(cosmix$data_train[[v]], na.rm = TRUE))

# Sediment imputation (logical → 0/1)
sediment_mean <- mean(as.numeric(cosmix$data_train$sediment), na.rm = TRUE)

prep_inputs <- function(df, levels_list, pest_levels, num_means, sediment_mean) {

  # Pesticide embedding index (1-based for torch); unknown pesticides → UNK index
  unk_idx  <- length(pest_levels) + 1L
  pest_idx <- as.integer(factor(df$pesticide, levels = pest_levels))
  pest_idx[is.na(pest_idx)] <- unk_idx

  # One-hot matrices for remaining categorical variables
  cat_blocks <- lapply(names(levels_list), function(v) {
    # Compare as character: factors with differing level sets can't use `==`
    outer(as.character(df[[v]]), as.character(levels_list[[v]]), `==`) * 1.0
  })

  # Numeric block: impute NAs with training means
  num_block <- do.call(cbind, lapply(names(num_means), function(v) {
    x <- as.numeric(df[[v]])
    x[is.na(x)] <- num_means[[v]]
    x
  }))

  # Logical sediment → 0/1
  sed <- as.numeric(df$sediment)
  sed[is.na(sed)] <- sediment_mean

  X <- cbind(do.call(cbind, cat_blocks), num_block, sed)

  list(
    pest_idx = pest_idx,
    X        = X,
    y        = as.integer(as.character(df$effect_class)) + 1L  # 1-based for torch
  )
}

tr <- prep_inputs(cosmix$data_train, levels_list, pest_levels, num_means, sediment_mean)

d_in <- ncol(tr$X)
cat(sprintf("Input dimension: %d\n", d_in))


# ── Dataset ────────────────────────────────────────────────────────────────────

cosmix_ds <- dataset(
  initialize = function(d) {
    self$pest_idx <- torch_tensor(d$pest_idx, dtype = torch_long())
    self$X        <- torch_tensor(d$X, dtype = torch_float())  # [N, d_in]
    self$y        <- torch_tensor(d$y, dtype = torch_long())
  },
  .getitem = function(i) list(
    pest_idx = self$pest_idx[i],
    X        = self$X[i, ],
    y        = self$y[i]
  ),
  .length = function() self$y$size(1L)
)

# drop_last: a final batch of size 1 makes BatchNorm's running_var NaN (8001 %% 64 == 1)
train_dl <- dataloader(cosmix_ds(tr), batch_size = 64L, shuffle = TRUE, drop_last = TRUE)


# ── Architecture ───────────────────────────────────────────────────────────────
# pesticide: embedding dim 16 (vocabulary = n_pest + 1 UNK token)
# remaining categoricals: one-hot encoded
# numerics + sediment: as-is
# Concatenated input: emb_pest (16) + d_in (one-hot + numeric) = d_total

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

# ── Loss
loss_fn <- nn_cross_entropy_loss()


# ── Helpers ────────────────────────────────────────────────────────────────────

# Binary problem: torch class 3 (= original class "2") vs. torch classes 1-2
# (= original "0"/"1"). Predict binary 1 iff P(torch class 3) > 0.5; the same
# probability is used for the binary cross-entropy in metrics_dl().
accuracy_dl <- function(net, dl, binarize = FALSE) {
  net$eval()
  correct <- total <- 0L
  with_no_grad({
    loop(for (b in dl) {
      logits <- net(b$pest_idx, b$X)
      y      <- b$y
      if (binarize) {
        p2   <- nnf_softmax(logits, dim = 2L)[, 3]
        pred <- (p2 > 0.5)$to(dtype = torch_long())
        y    <- (y == 3L)$to(dtype = torch_long())
      } else {
        pred <- logits$argmax(dim = 2L)
      }
      correct <- correct + as.integer((pred == y)$sum())
      total   <- total   + y$size(1L)
    })
  })
  correct / total
}

metrics_dl <- function(net, dl, binarize = FALSE, eps = 1e-15) {
  net$eval()

  preds <- ys <- integer()
  probs_binary <- numeric()

  with_no_grad({
    loop(for (b in dl) {

      logits <- net(b$pest_idx, b$X)
      pred   <- logits$argmax(dim = 2L)
      y      <- b$y

      if (binarize) {
        # torch class 3 = original class "2" (effect)
        # torch classes 1 + 2 = original "0"/"1" (merged)
        p2   <- nnf_softmax(logits, dim = 2L)[, 3]
        probs_binary <- c(probs_binary, as.numeric(p2))
        pred <- (p2 > 0.5)$to(dtype = torch_long())
        y    <- (y == 3L)$to(dtype = torch_long())
      }

      preds <- c(preds, as.integer(pred))
      ys    <- c(ys,    as.integer(y))
    })
  })

  classes <- sort(unique(c(ys, preds)))
  cm <- table(
    truth = factor(ys,    levels = classes),
    pred  = factor(preds, levels = classes)
  )

  accuracy  <- sum(diag(cm)) / sum(cm)
  precision <- diag(cm) / colSums(cm)
  recall    <- diag(cm) / rowSums(cm)

  out <- list(
    confusion_matrix = cm,
    accuracy  = accuracy,
    precision = precision,
    recall    = recall
  )

  if (binarize) {
    p <- pmax(pmin(probs_binary, 1 - eps), eps)
    out$cross_entropy <- -mean(ys * log(p) + (1 - ys) * log(1 - p))
  }

  out
}


# ── Constants ──────────────────────────────────────────────────────────────────

unk_idx  <- length(pest_levels) + 1L
unk_prob <- 0.10   # probability of replacing a known pesticide with UNK
foldid   <- cosmix$make_pesticide_folds(cosmix$data_train, n_folds = 10)
n_folds  <- max(foldid)
patience <- 25L


# ── train_nnet_cv ──────────────────────────────────────────────────────────────
# Greedy sequential CV tuning in 5 steps:
#
#   Step 1 – CV sweep over lr_grid      (hidden = init_hidden, dropout = init_dropout)
#   Step 2 – CV sweep over dropout_grid (hidden = init_hidden, lr from step 1)
#   Step 3 – CV sweep over hidden_grid  (lr and dropout from steps 1–2)
#   Step 4 – CV sweep over epoch grid   (all HP fixed; grid built from step-3 folds)
#   Step 5 – Retrain final model on full data_train with best HP + epoch
#
# Arguments:
#   lr_grid      numeric vector of candidate learning rates
#   dropout_grid numeric vector of candidate dropout rates
#   hidden_grid  list of integer vectors, each a hidden-layer config
#   max_epoch    epoch budget for early-stopping passes (steps 1–3)
#   init_hidden  hidden config used while sweeping lr and dropout (steps 1–2)
#   init_dropout dropout used while sweeping lr (step 1)
#
# Returns a list:
#   lr_cv, dropout_cv, hidden_cv  per-step CV results (see cv_sweep internals)
#   epoch_cv                      epoch-grid sweep results
#   best_hp                       list(hidden, lr, dropout, epoch)
#   net                           final trained CosmixNet

train_nnet_cv <- function(
  lr_grid = c(1e-2, 1e-3, 1e-4),
  dropout_grid = c(0.1, 0.2, 0.3, 0.4),
  hidden_grid = list(c(32L, 16L), c(64L, 32L), c(128L, 64L), c(32L, 16L, 8L), c(64L, 32L, 16L)),
  max_epoch = 200,
  init_hidden  = hidden_grid[[1]],
  init_dropout = dropout_grid[[1]]
) {

  # ── Internal: fold dataloaders ──────────────────────────────────────────────
  make_fold_dls <- function(k) {
    idx_tr  <- which(foldid != k)
    idx_val <- which(foldid == k)
    list(
      tr = dataloader(
        cosmix_ds(prep_inputs(cosmix$data_train[idx_tr,  ], levels_list, pest_levels, num_means, sediment_mean)),
        batch_size = 64L, shuffle = TRUE, drop_last = TRUE
      ),
      va = dataloader(
        cosmix_ds(prep_inputs(cosmix$data_train[idx_val, ], levels_list, pest_levels, num_means, sediment_mean)),
        batch_size = 512L
      )
    )
  }

  # ── Internal: train one fold with early stopping ────────────────────────────
  # Returns list(val_acc, best_epoch)
  train_one <- function(hp, dl_tr, dl_va) {
    net_k <- cosmix_net(
      n_pest = length(pest_levels), d_in = d_in,
      emb_pest = 16L, hidden = hp$hidden, dropout = hp$dropout
    )
    opt_k <- optim_adam(net_k$parameters, lr = hp$lr, weight_decay = 1e-4)
    sch_k <- lr_cosine_annealing(opt_k, T_max = max_epoch, eta_min = 1e-5)

    best_val_k <- 0; best_state_k <- NULL; best_epoch_k <- 1L; no_improve_k <- 0L

    for (epoch in seq_len(max_epoch)) {
      net_k$train()
      loop(for (b in dl_tr) {
        opt_k$zero_grad()
        mask <- torch_rand(b$pest_idx$shape) < unk_prob
        b$pest_idx[mask] <- unk_idx
        loss_fn(net_k(b$pest_idx, b$X), b$y)$backward()
        opt_k$step()
      })
      sch_k$step()

      if (epoch %% 5L == 0L || epoch == 1L) {
        va <- accuracy_dl(net_k, dl_va)
        if (va > best_val_k) {
          best_val_k   <- va
          best_state_k <- net_k$state_dict()
          best_epoch_k <- epoch
          no_improve_k <- 0L
        } else {
          no_improve_k <- no_improve_k + 5L
        }
        if (no_improve_k >= patience) break
      }
    }

    net_k$load_state_dict(best_state_k)
    list(val_acc = best_val_k, best_epoch = best_epoch_k)
  }

  # ── Internal: train one fold, checkpoint val acc at every epoch in grid ─────
  # Returns named numeric vector: names = epochs, values = val acc
  train_fold_epoch_grid <- function(hp, dl_tr, dl_va, epoch_grid) {
    net_k <- cosmix_net(
      n_pest = length(pest_levels), d_in = d_in,
      emb_pest = 16L, hidden = hp$hidden, dropout = hp$dropout
    )
    opt_k <- optim_adam(net_k$parameters, lr = hp$lr, weight_decay = 1e-4)
    sch_k <- lr_cosine_annealing(opt_k, T_max = max(epoch_grid), eta_min = 1e-5)

    val_accs <- setNames(numeric(length(epoch_grid)), as.character(epoch_grid))

    for (epoch in seq_len(max(epoch_grid))) {
      net_k$train()
      loop(for (b in dl_tr) {
        opt_k$zero_grad()
        mask <- torch_rand(b$pest_idx$shape) < unk_prob
        b$pest_idx[mask] <- unk_idx
        loss_fn(net_k(b$pest_idx, b$X), b$y)$backward()
        opt_k$step()
      })
      sch_k$step()
      if (epoch %in% epoch_grid) {
        val_accs[as.character(epoch)] <- accuracy_dl(net_k, dl_va)
      }
    }
    val_accs
  }

  # ── Internal: generic single-parameter CV sweep ─────────────────────────────
  # Iterates over param_grid; make_hp maps each value to a full hp list.
  # Returns list(
  #   results   – list, one entry per grid point:
  #                 param, mean_val_acc, sd_val_acc,
  #                 fold_val_accs [K], fold_best_epochs [K]
  #   best_param, best_idx
  # )
  cv_sweep <- function(param_label, param_grid, make_hp) {
    if (length(param_grid) == 0L)
      stop(sprintf("'%s' grid must have at least one value.", param_label))

    if (length(param_grid) == 1L) {
      cat(sprintf("\n══ %s = %s: single value, skipping CV ══\n",
                  param_label, paste(param_grid[[1L]], collapse = "-")))
      return(list(
        results = list(list(
          param            = param_grid[[1L]],
          mean_val_acc     = NA_real_,
          sd_val_acc       = NA_real_,
          fold_val_accs    = NA_real_,
          fold_best_epochs = NA_integer_
        )),
        best_param = param_grid[[1L]],
        best_idx   = 1L
      ))
    }

    cat(sprintf("\n══ CV sweep: %s ══\n", param_label))

    results <- lapply(seq_along(param_grid), function(i) {
      p     <- param_grid[[i]]
      hp    <- make_hp(p)
      p_str <- paste(p, collapse = "-")
      cat(sprintf("  %s = %s\n", param_label, p_str))

      fold_metrics <- lapply(seq_len(n_folds), function(k) {
        dls <- make_fold_dls(k)
        r   <- train_one(hp, dls$tr, dls$va)
        cat(sprintf("    fold %d  val_acc=%.4f  epoch=%d\n", k, r$val_acc, r$best_epoch))
        r
      })

      val_accs    <- sapply(fold_metrics, `[[`, "val_acc")
      best_epochs <- sapply(fold_metrics, `[[`, "best_epoch")

      list(
        param            = p,
        mean_val_acc     = mean(val_accs),
        sd_val_acc       = sd(val_accs),
        fold_val_accs    = val_accs,
        fold_best_epochs = best_epochs
      )
    })

    mean_accs <- sapply(results, `[[`, "mean_val_acc")
    best_i    <- which.max(mean_accs)
    cat(sprintf("  → best: %s  (mean val acc = %.4f)\n",
                paste(param_grid[[best_i]], collapse = "-"), mean_accs[[best_i]]))

    list(results = results, best_param = param_grid[[best_i]], best_idx = best_i)
  }

  # ── Step 1: tune lr ─────────────────────────────────────────────────────────
  lr_cv   <- cv_sweep("lr", as.list(lr_grid),
                       function(lr) list(hidden = init_hidden, dropout = init_dropout, lr = lr))
  best_lr <- lr_cv$best_param

  # ── Step 2: tune dropout ────────────────────────────────────────────────────
  dropout_cv   <- cv_sweep("dropout", as.list(dropout_grid),
                            function(dr) list(hidden = init_hidden, dropout = dr, lr = best_lr))
  best_dropout <- dropout_cv$best_param

  # ── Step 3: tune hidden ─────────────────────────────────────────────────────
  hidden_cv   <- cv_sweep("hidden", hidden_grid,
                           function(hid) list(hidden = hid, dropout = best_dropout, lr = best_lr))
  best_hidden <- hidden_cv$best_param

  best_hp <- list(hidden = best_hidden, dropout = best_dropout, lr = best_lr)

  # ── Step 4: tune epoch ──────────────────────────────────────────────────────
  # Epoch grid: 5 to 2 * max(per-fold best epochs from step 3), step 5.
  # Each fold is trained once up to max(grid); val acc recorded at every grid point.
  # The epoch that maximises mean CV accuracy across folds is selected.
  fold_best_epochs <- hidden_cv$results[[hidden_cv$best_idx]]$fold_best_epochs
  epoch_upper      <- if (anyNA(fold_best_epochs)) max_epoch else 2L * max(fold_best_epochs)
  epoch_grid       <- seq(5L, epoch_upper, by = 5L)

  cat(sprintf("\n══ CV sweep: epoch (5 to %d, step 5) ══\n", max(epoch_grid)))

  epoch_fold_accs <- lapply(seq_len(n_folds), function(k) {
    dls  <- make_fold_dls(k)
    accs <- train_fold_epoch_grid(best_hp, dls$tr, dls$va, epoch_grid)
    cat(sprintf("  fold %d done\n", k))
    accs
  })

  epoch_acc_mat  <- sapply(epoch_fold_accs, identity)  # rows = epochs, cols = folds
  mean_epoch_acc <- rowMeans(epoch_acc_mat)
  best_epoch     <- epoch_grid[[which.max(mean_epoch_acc)]]

  cat(sprintf("  → best epoch: %d  (mean CV val acc = %.4f)\n",
              best_epoch, max(mean_epoch_acc)))

  # ── Step 5: retrain final model on full data_train ───────────────────────────
  cat("\nRetraining final model on full data_train...\n")
  net <- cosmix_net(
    n_pest = length(pest_levels), d_in = d_in,
    emb_pest = 16L, hidden = best_hp$hidden, dropout = best_hp$dropout
  )
  opt <- optim_adam(net$parameters, lr = best_hp$lr, weight_decay = 1e-4)
  sch <- lr_cosine_annealing(opt, T_max = best_epoch, eta_min = 1e-5)

  net$train()
  for (epoch in seq_len(best_epoch)) {
    loop(for (b in train_dl) {
      opt$zero_grad()
      mask <- torch_rand(b$pest_idx$shape) < unk_prob
      b$pest_idx[mask] <- unk_idx
      loss_fn(net(b$pest_idx, b$X), b$y)$backward()
      opt$step()
    })
    sch$step()
  }

  list(
    lr_cv      = lr_cv,
    dropout_cv = dropout_cv,
    hidden_cv  = hidden_cv,
    epoch_cv   = list(
      epoch_grid = epoch_grid,
      fold_accs  = epoch_acc_mat,   # [n_epochs_grid x n_folds] matrix
      mean_acc   = mean_epoch_acc,
      best_epoch = best_epoch
    ),
    best_hp = c(best_hp, list(epoch = best_epoch)),
    net     = net
  )
}


# ── Run ────────────────────────────────────────────────────────────────────────

set.seed(840)
torch_manual_seed(840)

cv_fit <- train_nnet_cv()

net <- cv_fit$net

# ── Final evaluation ───────────────────────────────────────────────────────────
# Test data is only touched here, after all training and HP selection is done.
te      <- prep_inputs(cosmix$data_test, levels_list, pest_levels, num_means, sediment_mean)
test_dl <- dataloader(cosmix_ds(te), batch_size = 512L)

cat("\n── Results ────────────────────────────────────────────────────────\n")
cat("Train acc (3-class):", round(accuracy_dl(net, train_dl), 4), "\n")
cat("Test  acc (3-class):", round(accuracy_dl(net, test_dl),  4), "\n")
cat("Test  acc (binary): ", round(accuracy_dl(net, test_dl, binarize = TRUE), 4), "\n")

# Seen / unseen pesticides
test_ds_seen   <- cosmix_ds(prep_inputs(
  cosmix$data_test[cosmix$test_seen_idx, ],   levels_list, pest_levels, num_means, sediment_mean))
test_ds_unseen <- cosmix_ds(prep_inputs(
  cosmix$data_test[cosmix$test_unseen_idx, ], levels_list, pest_levels, num_means, sediment_mean))
test_ds_direct <- cosmix_ds(prep_inputs(
  cosmix$data_test[cosmix$data_test$effect_type == "direct", ],   levels_list, pest_levels, num_means, sediment_mean))
test_ds_indirect <- cosmix_ds(prep_inputs(
  cosmix$data_test[cosmix$data_test$effect_type == "indirect", ],   levels_list, pest_levels, num_means, sediment_mean))



cat("Test  acc (seen):   ", round(accuracy_dl(net, dataloader(test_ds_seen,   batch_size = 512L), binarize = TRUE), 4), "\n")
cat("Test  acc (unseen): ", round(accuracy_dl(net, dataloader(test_ds_unseen, batch_size = 512L), binarize = TRUE), 4), "\n")
cat("Test  acc (direct): ", round(accuracy_dl(net, dataloader(test_ds_direct, batch_size = 512L), binarize = TRUE), 4), "\n")
cat("Test  acc (indirect): ", round(accuracy_dl(net, dataloader(test_ds_indirect, batch_size = 512L), binarize = TRUE), 4), "\n")
m <- metrics_dl(net, test_dl, binarize = TRUE)
m


# ── Save fit ─────────────────────────────────────────────────────────────────
# Torch tensors cannot go through saveRDS, so the network is written with
# torch_save(); the CV results and preprocessing constants are plain R objects
# and saved separately as RDS.

# if (!dir.exists("exports")) dir.create("exports")

torch_save(net, "exports/nnet_20261007.pt")

saveRDS(
  list(
    best_hp       = cv_fit$best_hp,   # hidden, dropout, lr, epoch
    cv            = cv_fit[c("lr_cv", "dropout_cv", "hidden_cv", "epoch_cv")],
    cat_vars      = cat_vars,
    num_vars      = num_vars,
    levels_list   = levels_list,
    pest_levels   = pest_levels,
    num_means     = num_means,
    sediment_mean = sediment_mean,
    d_in          = d_in
  ),
  "exports/nnet_20261007.rds"
)


# ── Restore fit (in a new session) ───────────────────────────────────────────
# Run everything above the "Run" section first so the helpers (prep_inputs,
# cosmix_ds, accuracy_dl, metrics_dl) and the data objects are defined, then:
#
  library(torch)
  library(coro)

  net  <- torch_load("exports/nnet_20261007.pt")
  net$eval()
  meta <- readRDS("exports/nnet_20261007.rds")

  # Score data with the saved preprocessing constants, e.g. the test set:
  te      <- prep_inputs(cosmix$data_test, meta$levels_list, meta$pest_levels,
                         meta$num_means, meta$sediment_mean)
  test_dl <- dataloader(cosmix_ds(te), batch_size = 512L)
  accuracy_dl(net, test_dl, binarize = TRUE)




### Rerun
set.seed(840); torch_manual_seed(840)
hp  <- meta$best_hp
net <- cosmix_net(n_pest = length(pest_levels), d_in = d_in,
                  emb_pest = 16L, hidden = hp$hidden, dropout = hp$dropout)
opt <- optim_adam(net$parameters, lr = hp$lr, weight_decay = 1e-4)
sch <- lr_cosine_annealing(opt, T_max = hp$epoch, eta_min = 1e-5)
net$train()
for (epoch in seq_len(hp$epoch)) {
  loop(for (b in train_dl) {
    opt$zero_grad()
    mask <- torch_rand(b$pest_idx$shape) < unk_prob
    b$pest_idx[mask] <- unk_idx
    loss_fn(net(b$pest_idx, b$X), b$y)$backward()
    opt$step()
  })
  sch$step()
}
