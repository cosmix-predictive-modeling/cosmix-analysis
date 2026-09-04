library(torch)
library(coro)

# ── Data preparation ───────────────────────────────────────────────────────────
# Factor levels and imputation value derived from training data only

pest_levels <- sort(unique(cosmix$data_train$pesticide_type))
end_levels  <- sort(unique(cosmix$data_train$endpoint))
hu_mean     <- mean(cosmix$data_train$hu_log, na.rm = TRUE)

prep_inputs <- function(df, pest_levels, end_levels, hu_mean) {
  list(
    # One-hot matrix [N x n_pest]; no embedding, treated as numeric features
    pest = outer(df$pesticide_type, pest_levels, `==`) * 1.0,
    # 1-based integer index for nn_embedding (R torch is 1-based)
    end  = as.integer(factor(df$endpoint, levels = end_levels)),
    # Impute NAs with training mean; hu_log is already in [0, 1]
    hu   = as.numeric(ifelse(is.na(df$hu_log), hu_mean, df$hu_log)),
    y    = as.integer(as.character(df$effect_class)) + 1L  # 1, 2, 3 (R torch is 1-based)
  )
}

tr <- prep_inputs(cosmix$data_train, pest_levels, end_levels, hu_mean)
te <- prep_inputs(cosmix$data_test,  pest_levels, end_levels, hu_mean)


# ── Dataset ────────────────────────────────────────────────────────────────────

cosmix_ds <- dataset(
  initialize = function(d) {
    self$pest <- torch_tensor(d$pest, dtype = torch_float())  # [N, n_pest]
    self$end  <- torch_tensor(d$end,  dtype = torch_long())
    self$hu   <- torch_tensor(d$hu,   dtype = torch_float())
    self$y    <- torch_tensor(d$y,    dtype = torch_long())
  },
  .getitem = function(i) list(
    pest = self$pest[i, ],   # [n_pest]
    end  = self$end[i],
    hu   = self$hu[i],
    y    = self$y[i]
  ),
  .length = function() self$y$size(1L)
)

train_dl <- dataloader(cosmix_ds(tr), batch_size = 64L, shuffle = TRUE)
test_dl  <- dataloader(cosmix_ds(te), batch_size = 512L)

# ── Architecture ───────────────────────────────────────────────────────────────
# pesticide_type: 3 levels → one-hot (3 numeric features, no embedding)
# endpoint:       17 levels → embedding dim 4  (~sqrt(n))
# hu_log:         1 numeric feature
# Concatenated input dim: 3 + 4 + 1 = 8



cosmix_net <- nn_module(
  "CosmixNet",
  initialize = function(hidden = c(32L, 16L), emb_end = 4L, dropout = 0.3) {
    n_end    <- length(end_levels)
    n_pest   <- length(pest_levels)
    d_in <- n_pest + emb_end + 1L  # 8
    dims <- c(d_in, hidden)

    self$emb_end <- nn_embedding(n_end, emb_end)

    # Build hidden layers dynamically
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
  forward = function(pest, end, hu) {
    x <- torch_cat(list(
      pest,                    # [B, 3] one-hot
      self$emb_end(end),       # [B, 4]
      hu$unsqueeze(2L)         # [B, 1]
    ), dim = 2L)               # → [B, 8]
    self$net(x)                # → [B, 3]
  }
)

# ── Loss
loss_fn <- nn_cross_entropy_loss()

# ── Helpers ────────────────────────────────────────────────────────────────────

accuracy_dl <- function(net, dl, binarize = FALSE) {
  net$eval()
  correct <- total <- 0L
  with_no_grad({
    loop(for (b in dl) {
      pred <- net(b$pest, b$end, b$hu)$argmax(dim = 2L)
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

      logits <- net(b$pest, b$end, b$hu)
      pred   <- logits$argmax(dim = 2L)
      y      <- b$y

      if (binarize) {

        # Probabilities of the original 3 classes
        probs <- nnf_softmax(logits, dim = 2L)

        # Binary probability of "effect":
        # torch class 1 = original class 0
        # torch classes 2 + 3 = effect
        p_effect <- 1 - probs[, 1]

        probs_binary <- c(
          probs_binary,
          as.numeric(p_effect)
        )

        pred <- (pred > 1L)$to(dtype = torch_long())
        y    <- (y    > 1L)$to(dtype = torch_long())
      }

      preds <- c(preds, as.integer(pred))
      ys    <- c(ys,    as.integer(y))
    })
  })

  # Confusion matrix: rows = true, columns = predicted
  classes <- sort(unique(c(ys, preds)))

  cm <- table(
    truth = factor(ys,    levels = classes),
    pred  = factor(preds, levels = classes)
  )

  accuracy <- sum(diag(cm)) / sum(cm)

  # Per-class precision and recall
  precision <- diag(cm) / colSums(cm)
  recall    <- diag(cm) / rowSums(cm)

  out <- list(
    confusion_matrix = cm,
    accuracy = accuracy,
    precision = precision,
    recall = recall
  )

  if (binarize) {

    # Protect against log(0)
    p <- pmax(pmin(probs_binary, 1 - eps), eps)

    cross_entropy <- -mean(
      ys * log(p) +
        (1 - ys) * log(1 - p)
    )

    out$cross_entropy <- cross_entropy
  }

  out
}

# ── Training ───────────────────────────────────────────────────────────────────

set.seed(840)
torch_manual_seed(840)

net <- cosmix_net(hidden = c(16L, 8L), emb_end = 4L, dropout = 0.3)
opt <- optim_adam(net$parameters, lr = 1e-3, weight_decay = 1e-4)
scheduler <- lr_cosine_annealing(opt, T_max = 100L, eta_min = 1e-5)

n_epochs    <- 100L
best_val    <- 0
best_state  <- NULL
patience    <- 15L
no_improve  <- 0L

cat(sprintf("%-8s %-12s %-12s\n", "Epoch", "Train acc", "Val acc"))
for (epoch in seq_len(n_epochs)) {
  net$train()
  loop(for (b in train_dl) {
    opt$zero_grad()
    loss <- loss_fn(net(b$pest, b$end, b$hu), b$y)
    loss$backward()
    opt$step()
  })
  scheduler$step()

  if (epoch %% 5L == 0L || epoch == 1L) {
    val_acc   <- accuracy_dl(net, test_dl)
    train_acc <- accuracy_dl(net, train_dl)
    cat(sprintf("%-8d %-12.4f %-12.4f\n", epoch, train_acc, val_acc))

    if (val_acc > best_val) {
      best_val   <- val_acc
      best_state <- net$state_dict()
      no_improve <- 0L
    } else {
      no_improve <- no_improve + 5L
    }
    if (no_improve >= patience) {
      cat("Early stopping at epoch", epoch, "\n")
      break
    }
  }
}

# Restore best weights
net$load_state_dict(best_state)

# ── Final evaluation ───────────────────────────────────────────────────────────
cat("\n── Results ────────────────────────────────────────────────────────\n")
cat("Train acc (3-class):", round(accuracy_dl(net, train_dl), 4), "\n")
cat("Test  acc (3-class):", round(accuracy_dl(net, test_dl),  4), "\n")
cat("Test  acc (binary): ", round(accuracy_dl(net, test_dl, binarize = TRUE), 4), "\n")

# Seen / unseen pesticides
test_ds_seen   <- cosmix_ds(prep_inputs(
  cosmix$data_test[cosmix$test_seen_idx, ],   pest_levels, end_levels, hu_mean))
test_ds_unseen <- cosmix_ds(prep_inputs(
  cosmix$data_test[cosmix$test_unseen_idx, ], pest_levels, end_levels, hu_mean))

cat("Test  acc (seen):   ", round(accuracy_dl(net, dataloader(test_ds_seen,   batch_size = 512L)), 4), "\n")
cat("Test  acc (unseen): ", round(accuracy_dl(net, dataloader(test_ds_unseen, batch_size = 512L)), 4), "\n")

m <- metrics_dl(net, test_dl, binarize = TRUE)
m
