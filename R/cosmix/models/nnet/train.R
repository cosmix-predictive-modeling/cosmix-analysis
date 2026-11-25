# ==============================================================================
# Training: torch feed-forward network with a pesticide embedding
#
# This module deliberately does NOT import torch or coro via box::use, and
# torch is never evaluated when the box module itself is loaded.  Torch and
# coro functions are called with explicit `torch::` / `coro::` prefixes, which
# resolve lazily at call time — the calling session must have both packages
# loaded first (library(torch); library(coro)).
#
# Architecture: pesticide embedding (dim `emb_pest`, vocabulary = n_pest + 1
# UNK token) concatenated with one-hot categoricals and numeric predictors,
# followed by fully connected blocks with BatchNorm, ReLU and dropout.
#
# Greedy sequential CV tuning in 5 steps:
#
#   Step 1 – CV sweep over lr_grid      (hidden = init_hidden, dropout = init_dropout)
#   Step 2 – CV sweep over dropout_grid (hidden = init_hidden, lr from step 1)
#   Step 3 – CV sweep over hidden_grid  (lr and dropout from steps 1–2)
#   Step 4 – CV sweep over epoch grid   (all HP fixed; grid built from step-3 folds)
#   Step 5 – Retrain final model on full data_train with best HP + epoch
# ==============================================================================

box::use(./utils[preprocess_specs, prep_inputs, make_dataloader, ensure_pkgs_loaded])


#' Train the torch nnet with sequential CV hyperparameter tuning.
#'
#' @param data_train   Training data frame (also the source of all
#'   preprocessing constants; validation and test data are never seen here).
#' @param foldid       Integer vector of fold assignments (same length as
#'   `nrow(data_train)`).  Pass the result of `cosmix$make_pesticide_folds()`
#'   for pesticide-aware splits.  If `NULL`, simple K-fold assignment is used.
#' @param n_folds      Number of folds when `foldid` is `NULL` (default 10).
#' @param lr_grid      Numeric vector of candidate learning rates.
#' @param dropout_grid Numeric vector of candidate dropout rates.
#' @param hidden_grid  List of integer vectors, each a hidden-layer config.
#' @param max_epoch    Epoch budget for early-stopping passes (steps 1–3).
#' @param init_hidden  Hidden config used while sweeping lr and dropout (steps 1–2).
#' @param init_dropout Dropout used while sweeping lr (step 1).
#' @param emb_pest     Pesticide embedding dimension.
#' @param batch_size   Training batch size.
#' @param unk_prob     Probability of replacing a known pesticide with the UNK
#'   token during training (regularisation for unseen pesticides).
#' @param weight_decay Adam weight decay.
#' @param patience     Early-stopping patience, in epochs (val acc is checked
#'   every 5 epochs).
#' @param seed         Seed for R and torch RNGs (default 840).
#'
#' @return A `"cosmix_nnet"` list:
#'   \describe{
#'     \item{net}{Final `CosmixNet` trained on the full training data.}
#'     \item{classes}{Character vector of class levels ("0", "1", "2").}
#'     \item{specs}{Preprocessing constants ([preprocess_specs()]).}
#'     \item{d_in, emb_pest}{Input dimension and embedding size.}
#'     \item{best_hp}{List(hidden, dropout, lr, epoch).}
#'     \item{cv}{Per-step CV results: `lr_cv`, `dropout_cv`, `hidden_cv`,
#'       `epoch_cv`.}
#'   }
#'
#' @export
train <- function(data_train,
                  foldid,
                  n_folds      = 10L,
                  lr_grid      = c(1e-2, 1e-3, 1e-4),
                  dropout_grid = c(0.1, 0.2, 0.3, 0.4),
                  hidden_grid  = list(c(32L, 16L), c(64L, 32L), c(128L, 64L),
                                      c(32L, 16L, 8L), c(64L, 32L, 16L)),
                  max_epoch    = 200,
                  init_hidden  = hidden_grid[[1]],
                  init_dropout = dropout_grid[[1]],
                  emb_pest     = 16L,
                  batch_size   = 64L,
                  unk_prob     = 0.10,
                  weight_decay = 1e-4,
                  patience     = 25L,
                  seed         = 840L) {

  ensure_pkgs_loaded()

  withr::with_seed(seed, {
    torch::torch_manual_seed(seed)

    # ── Architecture and loss (created at call time: the module must not
    #    evaluate torch code at load time) ─────────────────────────────────────
    cosmix_net <- .make_net_generator()

    loss_fn <- torch::nn_cross_entropy_loss()

    if (is.null(foldid)) {
      n <- nrow(data_train)
      foldid <- integer(n)
      foldid[sample(n)] <- rep_len(seq_len(n_folds), n)
    }
    n_folds <- max(foldid)

    # ── Data preparation ──────────────────────────────────────────────────────
    # All factor levels and imputation values derived from training data only
    specs   <- preprocess_specs(data_train)
    unk_idx <- length(specs$pest_levels) + 1L
    tr      <- prep_inputs(data_train, specs)
    d_in    <- ncol(tr$X)
    classes <- sort(unique(as.character(data_train$effect_class)))

    cat(sprintf("Input dimension: %d\n", d_in))

    # drop_last: a final batch of size 1 makes BatchNorm's running_var NaN
    train_dl <- make_dataloader(tr, batch_size = batch_size, shuffle = TRUE, drop_last = TRUE)

    # ── Internal: fold dataloaders ────────────────────────────────────────────
    make_fold_dls <- function(k) {
      idx_tr  <- which(foldid != k)
      idx_val <- which(foldid == k)
      list(
        tr = make_dataloader(
          prep_inputs(data_train[idx_tr, ], specs),
          batch_size = batch_size, shuffle = TRUE, drop_last = TRUE
        ),
        va = make_dataloader(
          prep_inputs(data_train[idx_val, ], specs),
          batch_size = 512L
        )
      )
    }

    # ── Internal: train one fold with early stopping ──────────────────────────
    # Returns list(val_acc, best_epoch)
    train_one <- function(hp, dl_tr, dl_va) {
      net_k <- cosmix_net(
        n_pest = length(specs$pest_levels), d_in = d_in,
        emb_pest = emb_pest, hidden = hp$hidden, dropout = hp$dropout
      )
      opt_k <- torch::optim_adam(net_k$parameters, lr = hp$lr, weight_decay = weight_decay)
      sch_k <- torch::lr_cosine_annealing(opt_k, T_max = max_epoch, eta_min = 1e-5)

      best_val_k <- 0; best_state_k <- NULL; best_epoch_k <- 1L; no_improve_k <- 0L

      for (epoch in seq_len(max_epoch)) {
        net_k$train()
        coro::loop(for (b in dl_tr) {
          opt_k$zero_grad()
          mask <- torch::torch_rand(b$pest_idx$shape) < unk_prob
          b$pest_idx[mask] <- unk_idx
          loss_fn(net_k(b$pest_idx, b$X), b$y)$backward()
          opt_k$step()
        })
        sch_k$step()

        if (epoch %% 5L == 0L || epoch == 1L) {
          va <- .accuracy_dl(net_k, dl_va)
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

    # ── Internal: train one fold, checkpoint val acc at every epoch in grid ───
    # Returns named numeric vector: names = epochs, values = val acc
    train_fold_epoch_grid <- function(hp, dl_tr, dl_va, epoch_grid) {
      net_k <- cosmix_net(
        n_pest = length(specs$pest_levels), d_in = d_in,
        emb_pest = emb_pest, hidden = hp$hidden, dropout = hp$dropout
      )
      opt_k <- torch::optim_adam(net_k$parameters, lr = hp$lr, weight_decay = weight_decay)
      sch_k <- torch::lr_cosine_annealing(opt_k, T_max = max(epoch_grid), eta_min = 1e-5)

      val_accs <- numeric(length(epoch_grid))
      names(val_accs) <- as.character(epoch_grid)

      for (epoch in seq_len(max(epoch_grid))) {
        net_k$train()
        coro::loop(for (b in dl_tr) {
          opt_k$zero_grad()
          mask <- torch::torch_rand(b$pest_idx$shape) < unk_prob
          b$pest_idx[mask] <- unk_idx
          loss_fn(net_k(b$pest_idx, b$X), b$y)$backward()
          opt_k$step()
        })
        sch_k$step()
        if (epoch %in% epoch_grid) {
          val_accs[as.character(epoch)] <- .accuracy_dl(net_k, dl_va)
        }
      }
      val_accs
    }

    # ── Internal: generic single-parameter CV sweep ───────────────────────────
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

    # ── Step 1: tune lr ───────────────────────────────────────────────────────
    lr_cv   <- cv_sweep("lr", as.list(lr_grid),
                        function(lr) list(hidden = init_hidden, dropout = init_dropout, lr = lr))
    best_lr <- lr_cv$best_param

    # ── Step 2: tune dropout ──────────────────────────────────────────────────
    dropout_cv   <- cv_sweep("dropout", as.list(dropout_grid),
                             function(dr) list(hidden = init_hidden, dropout = dr, lr = best_lr))
    best_dropout <- dropout_cv$best_param

    # ── Step 3: tune hidden ───────────────────────────────────────────────────
    hidden_cv   <- cv_sweep("hidden", hidden_grid,
                            function(hid) list(hidden = hid, dropout = best_dropout, lr = best_lr))
    best_hidden <- hidden_cv$best_param

    best_hp <- list(hidden = best_hidden, dropout = best_dropout, lr = best_lr)

    # ── Step 4: tune epoch ────────────────────────────────────────────────────
    # Epoch grid: 5 to 2 * max(per-fold best epochs from step 3), step 5.
    # Each fold is trained once up to max(grid); val acc recorded at every grid point.
    # The epoch that maximises mean CV accuracy across folds is selected.
    fold_best_epochs <- hidden_cv$results[[hidden_cv$best_idx]]$fold_best_epochs
    epoch_upper      <- if (anyNA(fold_best_epochs)) max_epoch else 2L * max(fold_best_epochs)
    epoch_upper      <- max(epoch_upper, 5L)  # guard: keep seq() valid when folds stop at epoch 1
    epoch_grid       <- seq(5L, epoch_upper, by = 5L)

    cat(sprintf("\n══ CV sweep: epoch (5 to %d, step 5) ══\n", max(epoch_grid)))

    epoch_fold_accs <- lapply(seq_len(n_folds), function(k) {
      dls  <- make_fold_dls(k)
      accs <- train_fold_epoch_grid(best_hp, dls$tr, dls$va, epoch_grid)
      cat(sprintf("  fold %d done\n", k))
      accs
    })

    epoch_acc_mat  <- do.call(cbind, epoch_fold_accs)  # rows = epochs, cols = folds
    mean_epoch_acc <- rowMeans(epoch_acc_mat)
    best_epoch     <- epoch_grid[[which.max(mean_epoch_acc)]]

    cat(sprintf("  → best epoch: %d  (mean CV val acc = %.4f)\n",
                best_epoch, max(mean_epoch_acc)))

    # ── Step 5: retrain final model on full data_train ────────────────────────
    cat("\nRetraining final model on full data_train...\n")
    fit <- .fit_final(
      data_train, specs, d_in, classes, c(best_hp, list(epoch = best_epoch)),
      emb_pest, batch_size, unk_prob, weight_decay, train_dl
    )
    fit$cv <- list(
      lr_cv      = lr_cv,
      dropout_cv = dropout_cv,
      hidden_cv  = hidden_cv,
      epoch_cv   = list(
        epoch_grid = epoch_grid,
        fold_accs  = epoch_acc_mat,   # [n_epochs_grid x n_folds] matrix
        mean_acc   = mean_epoch_acc,
        best_epoch = best_epoch
      )
    )
    fit
  })
}


# ── Architecture factory ──────────────────────────────────────────────────────
# Concatenated input: emb_pest (pesticide embedding) + d_in (one-hot + numeric)
# = d_total.  Created at call time because the module must not evaluate torch
# code at load time.

.make_net_generator <- function() {
  torch::nn_module(
    "CosmixNet",
    initialize = function(n_pest, d_in, emb_pest = 16L, hidden = c(64L, 32L), dropout = 0.3) {
      # n_pest + 1 rows: one per known pesticide + one UNK token
      self$emb_pest <- torch::nn_embedding(n_pest + 1L, emb_pest)
      d_total <- emb_pest + d_in
      dims    <- c(d_total, hidden)
      layers  <- list()
      for (i in seq_along(hidden)) {
        layers <- c(layers, list(
          torch::nn_linear(dims[[i]], dims[[i + 1L]]),
          torch::nn_batch_norm1d(dims[[i + 1L]]),
          torch::nn_relu(),
          torch::nn_dropout(dropout)
        ))
      }
      layers <- c(layers, list(torch::nn_linear(dims[[length(dims)]], 3L)))
      self$net <- do.call(torch::nn_sequential, layers)
    },
    forward = function(pest_idx, X) {
      x <- torch::torch_cat(list(self$emb_pest(pest_idx), X), dim = 2L)
      self$net(x)
    }
  )
}


# ── Internal: train the final network on the full training data ───────────────
# Shared by train() (step 5) and refit().
.fit_final <- function(data_train, specs, d_in, classes, best_hp,
                       emb_pest, batch_size, unk_prob, weight_decay,
                       train_dl = NULL) {
  cosmix_net <- .make_net_generator()
  loss_fn    <- torch::nn_cross_entropy_loss()

  if (is.null(train_dl)) {
    # drop_last: a final batch of size 1 makes BatchNorm's running_var NaN
    train_dl <- make_dataloader(prep_inputs(data_train, specs),
                                batch_size = batch_size, shuffle = TRUE, drop_last = TRUE)
  }

  unk_idx <- length(specs$pest_levels) + 1L
  net <- cosmix_net(
    n_pest = length(specs$pest_levels), d_in = d_in,
    emb_pest = emb_pest, hidden = best_hp$hidden, dropout = best_hp$dropout
  )
  opt <- torch::optim_adam(net$parameters, lr = best_hp$lr, weight_decay = weight_decay)
  sch <- torch::lr_cosine_annealing(opt, T_max = best_hp$epoch, eta_min = 1e-5)

  net$train()
  for (epoch in seq_len(best_hp$epoch)) {
    coro::loop(for (b in train_dl) {
      opt$zero_grad()
      mask <- torch::torch_rand(b$pest_idx$shape) < unk_prob
      b$pest_idx[mask] <- unk_idx
      loss_fn(net(b$pest_idx, b$X), b$y)$backward()
      opt$step()
    })
    sch$step()
  }

  structure(
    list(
      net      = net,
      classes  = classes,
      specs    = specs,
      d_in     = d_in,
      emb_pest = emb_pest,
      best_hp  = best_hp
    ),
    class = "cosmix_nnet"
  )
}


#' Refit the final network on the full training data with given hyperparameters.
#'
#' Trains a fresh `CosmixNet` on the complete training data with the given
#' hyperparameters (the `best_hp` list returned by [train()]), without
#' repeating the CV sweep.  Use this to rebuild a saved model whose `.pt` file
#' is unusable (e.g. legacy exports with NaN BatchNorm running stats), or to
#' refit after hyperparameters were selected elsewhere.
#'
#' @param data_train Training data frame.
#' @param best_hp    List(hidden, dropout, lr, epoch).
#' @param emb_pest   Pesticide embedding dimension.
#' @param batch_size Training batch size.
#' @param unk_prob   Probability of replacing a known pesticide with the UNK
#'   token during training.
#' @param weight_decay Adam weight decay.
#' @param seed       Seed for R and torch RNGs (default 840).
#'
#' @return A `"cosmix_nnet"` model (without a `cv` element).
#'
#' @export
refit <- function(data_train, best_hp, emb_pest = 16L, batch_size = 64L,
                  unk_prob = 0.10, weight_decay = 1e-4, seed = 840L) {
  ensure_pkgs_loaded()

  withr::with_seed(seed, {
    torch::torch_manual_seed(seed)

    specs   <- preprocess_specs(data_train)
    tr      <- prep_inputs(data_train, specs)
    d_in    <- ncol(tr$X)
    classes <- sort(unique(as.character(data_train$effect_class)))

    .fit_final(data_train, specs, d_in, classes, best_hp,
               emb_pest, batch_size, unk_prob, weight_decay)
  })
}


#' Save a trained "cosmix_nnet" model to disk.
#'
#' Serializes the network weights (including BatchNorm running statistics),
#' the preprocessing constants and the hyperparameters with [torch::torch_save()].
#' The resulting file can be reloaded in any session with [load_nnet()] —
#' no retraining or refitting required.  Plain `saveRDS()` must NOT be used:
#' torch tensors hold external pointers that do not survive R serialization.
#'
#' @param model A `"cosmix_nnet"` model returned by [train()] or [refit()].
#' @param path  Destination file path (any extension; `.pt` is conventional).
#'
#' @return Invisibly, `path`.
#'
#' @export
save_nnet <- function(model, path) {
  ensure_pkgs_loaded()
  torch::torch_save(
    list(
      state_dict = model$net$state_dict(),
      specs      = model$specs,
      classes    = model$classes,
      d_in       = model$d_in,
      emb_pest   = model$emb_pest,
      best_hp    = model$best_hp
    ),
    path
  )
  invisible(path)
}


#' Load a "cosmix_nnet" model saved with [save_nnet()].
#'
#' Rebuilds the `CosmixNet` architecture from the stored hyperparameters and
#' restores the exact weights, so predictions are bit-for-bit identical to the
#' session in which the model was trained.
#'
#' @param path Path to a file written by [save_nnet()].
#'
#' @return A `"cosmix_nnet"` model.
#'
#' @export
load_nnet <- function(path) {
  ensure_pkgs_loaded()
  ckpt <- torch::torch_load(path)
  cosmix_net <- .make_net_generator()
  net <- cosmix_net(
    n_pest   = length(ckpt$specs$pest_levels),
    d_in     = ckpt$d_in,
    emb_pest = ckpt$emb_pest,
    hidden   = ckpt$best_hp$hidden,
    dropout  = ckpt$best_hp$dropout
  )
  net$load_state_dict(ckpt$state_dict)
  net$eval()
  structure(
    list(
      net      = net,
      classes  = ckpt$classes,
      specs    = ckpt$specs,
      d_in     = ckpt$d_in,
      emb_pest = ckpt$emb_pest,
      best_hp  = ckpt$best_hp
    ),
    class = "cosmix_nnet"
  )
}


# ── Internal: 3-class accuracy of a dataloader ────────────────────────────────
.accuracy_dl <- function(net, dl) {
  net$eval()
  correct <- total <- 0L
  torch::with_no_grad({
    coro::loop(for (b in dl) {
      pred <- net(b$pest_idx, b$X)$argmax(dim = 2L)
      correct <- correct + as.integer((pred == b$y)$sum())
      total   <- total   + b$y$size(1L)
    })
  })
  correct / total
}
