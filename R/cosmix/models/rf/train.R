#' Train a multiclass random forest (ranger) with pesticide-aware CV tuning.
#'
#' Probability forest (`probability = TRUE`), so class probabilities feed the
#' binary metrics and cross-entropy the same way as for the other models.
#'
#' ## Algorithm
#'
#' 1. For each fold `k` (from [make_pesticide_folds()][cosmix::make_pesticide_folds]):
#'    capture factor levels on the fold-training rows only, so pesticides held
#'    out in fold `k` are genuinely unseen and map to UNK, exactly as unseen
#'    test pesticides will.
#' 2. Fit one forest per point of the full `mtry x min_node_size` grid and
#'    record validation accuracy (3-class) and binary cross-entropy.
#' 3. Pick the grid point with `select`: `"max"` (highest mean CV accuracy) or
#'    `"mean_minus_sd"` (highest mean - sd, the conservative rule used in the
#'    catboost script).
#' 4. Refit a final forest on all rows with the selected hyperparameters.
#'
#' `num_trees` is not tuned: adding trees does not overfit a random forest, it
#' only reduces Monte Carlo noise. The OOB error is not used for selection
#' because rows from the same pesticide share bootstrap samples, which makes
#' OOB estimates optimistic for unseen pesticides.
#'
#' @param df       Training data frame (e.g. `cosmix$data_train`).
#' @param y_col    Outcome column name.
#' @param x_cols   Predictor column names.
#' @param foldid   Integer fold assignments, length `nrow(df)`.
#' @param mtry_grid          Candidate `mtry` values.
#' @param min_node_size_grid Candidate `min.node.size` values.
#' @param num_trees Number of trees per forest.
#' @param unk_cols, unk_prob See [prepare_x()].
#' @param select   Selection rule, `"max"` or `"mean_minus_sd"`.
#' @param importance Importance mode for the final fit (passed to ranger).
#' @param seed     Integer seed (forests and UNK masking).
#' @param num_threads Threads for ranger; `NULL` uses ranger's default.
#' @param verbose  Print per-fold progress.
#'
#' @return A `cosmix_rf` list:
#'   \describe{
#'     \item{model}{Final ranger forest.}
#'     \item{best_hp}{list(mtry, min_node_size, num_trees, unk_prob).}
#'     \item{cv}{`grid` (data frame of hyperparameters), `fold_acc` and
#'       `fold_ce` (`[n_grid x n_folds]` matrices), and `summary` (grid with
#'       mean/sd of both metrics).}
#'     \item{levels, x_cols, y_col, classes, unk_cols, unk_token}{Preprocessing
#'       state used by the predict functions.}
#'     \item{foldid, n_folds, select}{CV bookkeeping.}
#'   }
#'
#' @export
train <- function(df,
                  y_col,
                  x_cols,
                  foldid,
                  mtry_grid          = c(2L, 3L, 4L, 6L, 8L, 12L),
                  min_node_size_grid = c(1L, 5L, 10L, 20L, 50L),
                  num_trees   = 500L,
                  unk_cols    = "pesticide",
                  unk_prob    = 0.10,
                  select      = c("max", "mean_minus_sd"),
                  importance  = "permutation",
                  seed        = 840L,
                  num_threads = NULL,
                  verbose     = TRUE) {
  box::use(
    ranger[ranger],
    stats[predict, sd],
    withr[with_seed]
  )
  box::use(./utils[get_levels, prepare_x])
  box::use(../binary[binary_cross_entropy, prob_class2])

  select <- match.arg(select)
  stopifnot(
    length(foldid) == nrow(df),
    all(foldid >= 1L),
    all(mtry_grid <= length(x_cols))
  )

  unk_token <- "<UNK>"
  classes   <- sort(unique(as.character(df[[y_col]])))
  y_all     <- factor(as.character(df[[y_col]]), levels = classes)
  n_folds   <- max(foldid)

  grid <- expand.grid(
    mtry          = as.integer(mtry_grid),
    min_node_size = as.integer(min_node_size_grid)
  )
  n_grid <- nrow(grid)

  fit_forest <- function(x, y, mtry, min_node_size, importance = "none") {
    ranger(
      x = x, y = y,
      num.trees     = num_trees,
      mtry          = mtry,
      min.node.size = min_node_size,
      probability   = TRUE,
      respect.unordered.factors = "order",
      importance    = importance,
      num.threads   = num_threads,
      seed          = seed
    )
  }

  # ── CV over the full grid ───────────────────────────────────────────────────
  fold_acc <- matrix(NA_real_, n_grid, n_folds)
  fold_ce  <- matrix(NA_real_, n_grid, n_folds)

  for (k in seq_len(n_folds)) {
    idx_tr  <- which(foldid != k)
    idx_val <- which(foldid == k)

    lv_k <- get_levels(df[idx_tr, ], x_cols)
    x_tr <- with_seed(seed + k, prepare_x(
      df[idx_tr, ], x_cols, lv_k, unk_cols, unk_token, unk_prob = unk_prob
    ))
    x_va <- prepare_x(df[idx_val, ], x_cols, lv_k, unk_cols, unk_token, unk_prob = 0)
    y_tr <- y_all[idx_tr]
    y_va <- y_all[idx_val]

    for (g in seq_len(n_grid)) {
      fit_g <- fit_forest(x_tr, y_tr, grid$mtry[g], grid$min_node_size[g])
      probs <- predict(fit_g, x_va, num.threads = num_threads)$predictions
      pred  <- colnames(probs)[max.col(probs, ties.method = "first")]

      fold_acc[g, k] <- mean(pred == as.character(y_va))
      fold_ce[g, k]  <- binary_cross_entropy(y_va, prob_class2(probs))
    }

    if (verbose) {
      message(sprintf("[rf] fold %d/%d  best fold acc = %.4f",
                      k, n_folds, max(fold_acc[, k])))
    }
  }

  summary <- cbind(
    grid,
    mean_acc = rowMeans(fold_acc),
    sd_acc   = apply(fold_acc, 1, sd),
    mean_ce  = rowMeans(fold_ce),
    sd_ce    = apply(fold_ce, 1, sd)
  )
  score  <- if (select == "max") summary$mean_acc else summary$mean_acc - summary$sd_acc
  best_g <- which.max(score)

  best_hp <- list(
    mtry          = grid$mtry[best_g],
    min_node_size = grid$min_node_size[best_g],
    num_trees     = num_trees,
    unk_prob      = unk_prob
  )

  if (verbose) {
    message(sprintf("[rf] best (%s): mtry = %d, min.node.size = %d  (mean CV acc = %.4f, sd = %.4f)",
                    select, best_hp$mtry, best_hp$min_node_size,
                    summary$mean_acc[best_g], summary$sd_acc[best_g]))
  }

  # ── Refit on all rows ───────────────────────────────────────────────────────
  levels <- get_levels(df, x_cols)
  x_full <- with_seed(seed, prepare_x(df, x_cols, levels, unk_cols, unk_token, unk_prob = unk_prob))
  model  <- fit_forest(x_full, y_all, best_hp$mtry, best_hp$min_node_size, importance = importance)

  structure(
    list(
      model     = model,
      best_hp   = best_hp,
      cv        = list(grid = grid, fold_acc = fold_acc, fold_ce = fold_ce, summary = summary),
      levels    = levels,
      x_cols    = x_cols,
      y_col     = y_col,
      classes   = classes,
      unk_cols  = unk_cols,
      unk_token = unk_token,
      foldid    = foldid,
      n_folds   = n_folds,
      select    = select
    ),
    class = "cosmix_rf"
  )
}
