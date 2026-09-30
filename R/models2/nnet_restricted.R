library(torch)
library(coro)

# ── Data preparation ───────────────────────────────────────────────────────────
# Restricted predictor set to reduce overfitting.
# The pesticide IDENTITY (71-level factor) is deliberately NOT used: there is no
# pesticide embedding. Pesticide information enters only through the chemistry
# descriptors (tmoa, tmoa group, type), so the model must generalise across
# pesticides rather than memorise them.
# Dropout (0.2) and lr (0.001) are fixed from prior tuning; only hidden and
# epoch are tuned via CV.

cat_vars <- c(
  "endpoint", "endpoint_group",
  "pesticide_tmoa", "pesticide_tmoa_group",
  "pesticide_type"
)

num_vars <- "hu_log"

# Levels for one-hot encoding (from training data)
levels_list <- lapply(cat_vars, function(v) sort(unique(cosmix$data_train[[v]])))
names(levels_list) <- cat_vars

# Imputation mean for hu_log (from training data)
num_means <- sapply(num_vars, function(v) mean(cosmix$data_train[[v]], na.rm = TRUE))

prep_inputs <- function(df, levels_list, num_means) {

  # One-hot matrices for categorical variables
  cat_blocks <- lapply(names(levels_list), function(v) {
    outer(df[[v]], levels_list[[v]], `==`) * 1.0
  })

  # Numeric block: impute NAs with training means
  num_block <- do.call(cbind, lapply(names(num_means), function(v) {
    x <- as.numeric(df[[v]])
    x[is.na(x)] <- num_means[[v]]
    x
  }))

  X <- cbind(do.call(cbind, cat_blocks), num_block)

  list(
    X = X,
    y = as.integer(as.character(df$effect_class)) + 1L  # 1-based for torch
  )
}

tr <- prep_inputs(cosmix$data_train, levels_list, num_means)

d_in <- ncol(tr$X)
cat(sprintf("Input dimension: %d\n", d_in))


# ── Dataset ────────────────────────────────────────────────────────────────────

cosmix_ds <- dataset(
  initialize = function(d) {
    self$X <- torch_tensor(d$X, dtype = torch_float())
    self$y <- torch_tensor(d$y, dtype = torch_long())
  },
  .getitem = function(i) list(
    X = self$X[i, ],
    y = self$y[i]
  ),
  .length = function() self$y$size(1L)
)

train_dl <- dataloader(cosmix_ds(tr), batch_size = 64L, shuffle = TRUE)


# ── Architecture ───────────────────────────────────────────────────────────────
# Plain MLP over the one-hot categoricals + numeric block. No pesticide
# embedding: the input is exactly the feature matrix X.

cosmix_net <- nn_module(
  "CosmixNetRestricted",
  initialize = function(d_in, hidden = c(64L, 32L), dropout = 0.2) {
    dims   <- c(d_in, hidden)
    layers <- list()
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
  forward = function(X) {
    self$net(X)
  }
)

loss_fn <- nn_cross_entropy_loss()


# ── Helpers ────────────────────────────────────────────────────────────────────

accuracy_dl <- function(net, dl, binarize = FALSE) {
  net$eval()
  correct <- total <- 0L
  with_no_grad({
    loop(for (b in dl) {
      pred <- net(b$X)$argmax(dim = 2L)
      y    <- b$y
      if (binarize) {
        pred <- (pred > 1L)$to(dtype = torch_long())
        y    <- (y    > 1L)$to(dtype = torch_long())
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

      logits <- net(b$X)
      pred   <- logits$argmax(dim = 2L)
      y      <- b$y

      if (binarize) {
        probs <- nnf_softmax(logits, dim = 2L)
        p_effect <- 1 - probs[, 1]
        probs_binary <- c(probs_binary, as.numeric(p_effect))
        pred <- (pred > 1L)$to(dtype = torch_long())
        y    <- (y    > 1L)$to(dtype = torch_long())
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

foldid   <- cosmix$make_pesticide_folds(cosmix$data_train, n_folds = 10)
n_folds  <- max(foldid)
patience <- 25L

# Fixed hyperparameters from prior tuning
fixed_dropout <- 0.2
fixed_lr      <- 0.001


# ── train_nnet_cv_restricted ───────────────────────────────────────────────────
# Dropout and lr are fixed. CV tunes hidden (step 1) and epoch (step 2).
# Same hidden_grid and epoch-derivation logic as nnet.R.
#
# Returns a list:
#   hidden_cv   per-step CV results
#   epoch_cv    epoch-grid sweep results
#   best_hp     list(hidden, lr, dropout, epoch)
#   net         final trained CosmixNetRestricted

train_nnet_cv_restricted <- function(
  hidden_grid = list(c(32L, 16L), c(64L, 32L), c(128L, 64L), c(32L, 16L, 8L), c(64L, 32L, 16L)),
  max_epoch   = 200L
) {

  # ── Internal: fold dataloaders ──────────────────────────────────────────────
  make_fold_dls <- function(k) {
    idx_tr  <- which(foldid != k)
    idx_val <- which(foldid == k)
    list(
      tr = dataloader(
        cosmix_ds(prep_inputs(cosmix$data_train[idx_tr,  ], levels_list, num_means)),
        batch_size = 64L, shuffle = TRUE
      ),
      va = dataloader(
        cosmix_ds(prep_inputs(cosmix$data_train[idx_val, ], levels_list, num_means)),
        batch_size = 512L
      )
    )
  }

  # ── Internal: train one fold with early stopping ────────────────────────────
  train_one <- function(hp, dl_tr, dl_va) {
    net_k <- cosmix_net(d_in = d_in, hidden = hp$hidden, dropout = hp$dropout)
    opt_k <- optim_adam(net_k$parameters, lr = hp$lr, weight_decay = 1e-4)
    sch_k <- lr_cosine_annealing(opt_k, T_max = max_epoch, eta_min = 1e-5)

    best_val_k <- 0; best_state_k <- NULL; best_epoch_k <- 1L; no_improve_k <- 0L

    for (epoch in seq_len(max_epoch)) {
      net_k$train()
      loop(for (b in dl_tr) {
        opt_k$zero_grad()
        loss_fn(net_k(b$X), b$y)$backward()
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
  train_fold_epoch_grid <- function(hp, dl_tr, dl_va, epoch_grid) {
    net_k <- cosmix_net(d_in = d_in, hidden = hp$hidden, dropout = hp$dropout)
    opt_k <- optim_adam(net_k$parameters, lr = hp$lr, weight_decay = 1e-4)
    sch_k <- lr_cosine_annealing(opt_k, T_max = max(epoch_grid), eta_min = 1e-5)

    val_accs <- setNames(numeric(length(epoch_grid)), as.character(epoch_grid))

    for (epoch in seq_len(max(epoch_grid))) {
      net_k$train()
      loop(for (b in dl_tr) {
        opt_k$zero_grad()
        loss_fn(net_k(b$X), b$y)$backward()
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

  # ── Step 1: tune hidden ──────────────────────────────────────────────────────
  hidden_cv   <- cv_sweep("hidden", hidden_grid,
                           function(hid) list(hidden = hid, dropout = fixed_dropout, lr = fixed_lr))
  best_hidden <- hidden_cv$best_param

  best_hp <- list(hidden = best_hidden, dropout = fixed_dropout, lr = fixed_lr)

  # ── Step 2: tune epoch ──────────────────────────────────────────────────────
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

  epoch_acc_mat  <- sapply(epoch_fold_accs, identity)  # [n_epochs_grid x n_folds]
  mean_epoch_acc <- rowMeans(epoch_acc_mat)
  best_epoch     <- epoch_grid[[which.max(mean_epoch_acc)]]

  cat(sprintf("  → best epoch: %d  (mean CV val acc = %.4f)\n",
              best_epoch, max(mean_epoch_acc)))

  # ── Step 3: retrain final model on full data_train ───────────────────────────
  cat("\nRetraining final model on full data_train...\n")
  net <- cosmix_net(d_in = d_in, hidden = best_hp$hidden, dropout = best_hp$dropout)
  opt <- optim_adam(net$parameters, lr = best_hp$lr, weight_decay = 1e-4)
  sch <- lr_cosine_annealing(opt, T_max = best_epoch, eta_min = 1e-5)

  net$train()
  for (epoch in seq_len(best_epoch)) {
    loop(for (b in train_dl) {
      opt$zero_grad()
      loss_fn(net(b$X), b$y)$backward()
      opt$step()
    })
    sch$step()
  }

  list(
    hidden_cv = hidden_cv,
    epoch_cv  = list(
      epoch_grid = epoch_grid,
      fold_accs  = epoch_acc_mat,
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

cv_fit_restricted <- train_nnet_cv_restricted()

net <- cv_fit_restricted$net


# ── Final evaluation ───────────────────────────────────────────────────────────
# Test data is only touched here, after all training and HP selection is done.
te      <- prep_inputs(cosmix$data_test, levels_list, num_means)
test_dl <- dataloader(cosmix_ds(te), batch_size = 512L)

cat("\n── Results ────────────────────────────────────────────────────────\n")
cat("Train acc (3-class):", round(accuracy_dl(net, train_dl), 4), "\n")
cat("Test  acc (3-class):", round(accuracy_dl(net, test_dl),  4), "\n")
cat("Test  acc (binary): ", round(accuracy_dl(net, test_dl, binarize = TRUE), 4), "\n")

# Seen / unseen pesticides
test_ds_seen   <- cosmix_ds(prep_inputs(
  cosmix$data_test[cosmix$test_seen_idx, ],   levels_list, num_means))
test_ds_unseen <- cosmix_ds(prep_inputs(
  cosmix$data_test[cosmix$test_unseen_idx, ], levels_list, num_means))

cat("Test  acc (seen):   ", round(accuracy_dl(net, dataloader(test_ds_seen,   batch_size = 512L)), 4), "\n")
cat("Test  acc (unseen): ", round(accuracy_dl(net, dataloader(test_ds_unseen, batch_size = 512L)), 4), "\n")

m <- metrics_dl(net, test_dl, binarize = TRUE)
m
