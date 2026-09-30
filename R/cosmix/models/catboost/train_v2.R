#' Train a multiclass CatBoost model with CV-based early stopping.
#'
#' Unlike [train()], which trains for a fixed number of iterations with no
#' stopping rule, `train_v2()` uses cross-validation to choose the number of
#' boosting iterations. It reuses the pesticide-aware folds produced by
#' [make_pesticide_folds()][cosmix::make_pesticide_folds] (the same scheme used
#' by the other models) so that overfitting is detected against held-out
#' pesticides rather than random rows.
#'
#' ## Algorithm
#'
#' 1. For each fold `k`, train on `foldid != k` for the full `iterations`
#'    budget (with `use_best_model = FALSE`, so every tree is kept) and use the
#'    held-out fold `foldid == k` as the evaluation pool.
#' 2. Replay each fold model's staged validation metric with
#'    [catboost::catboost.eval_metrics()], giving a validation curve over tree
#'    counts.
#' 3. Average the validation curves across folds and pick the iteration count
#'    that optimises the mean CV metric (max for accuracy-like metrics, min for
#'    loss-like metrics). This is the "early-stopping" point: where the mean CV
#'    curve stops improving and begins to overfit.
#' 4. Refit a single final model on all supplied rows using that iteration
#'    count.
#'
#' @param X_df A data frame of predictors with factor columns already aligned to
#'   the training-set factor universe (e.g. the `x_cols` of a [prepare_data()]
#'   result). Slicing rows preserves the factor levels, so folds share a
#'   consistent encoding.
#' @param y Response vector (factor), aligned row-for-row with `X_df`.
#' @param foldid Integer fold assignments in `1:n_folds`, typically
#'   `cosmix$make_pesticide_folds(cosmix$data_train)`. Length must match `y`.
#' @param iterations Upper bound on boosting iterations (the budget explored per
#'   fold).
#' @param params Named list of additional CatBoost parameters (e.g.
#'   `learning_rate`, `depth`, `l2_leaf_reg`, `class_weights`). Overrides the
#'   defaults; `loss_function` defaults to `"MultiClass"`.
#' @param eval_metric Metric used to build the CV curve (default `"Accuracy"`).
#' @param maximize Direction of `eval_metric`: `"auto"` (default) infers it from
#'   the metric name, or force `"max"` / `"min"`.
#' @param eval_period Granularity (in trees) at which the validation curve is
#'   evaluated. Smaller is finer but slower.
#' @param random_seed Integer seed for reproducibility.
#' @param verbose If `TRUE`, print per-fold progress and the selected iteration
#'   count.
#'
#' @return A list with components:
#'   \describe{
#'     \item{model}{The final CatBoost model, refit on all rows at
#'       `best_iterations`. Pass this to [predict_catboost()], [accuracy()],
#'       etc.}
#'     \item{best_iterations}{CV-selected number of boosting iterations.}
#'     \item{eval_metric, higher_better}{Metric used and its direction.}
#'     \item{cv}{List of `iterations` (tree-count grid), `fold_metric`
#'       (`[n_points x n_folds]` matrix), and `mean_metric` (averaged curve).}
#'     \item{foldid, n_folds}{The fold assignments used.}
#'   }
#'
#' @export
train_v2 <- function(X_df,
                     y,
                     foldid,
                     iterations   = 1000L,
                     params       = list(),
                     eval_metric  = "Accuracy",
                     maximize     = "auto",
                     eval_period  = 10L,
                     random_seed  = 840L,
                     verbose      = FALSE) {
  box::use(
    catboost[catboost.train, catboost.eval_metrics],
    withr[with_seed],
    utils[modifyList]
  )
  box::use(./utils[make_pool])

  stopifnot(
    nrow(X_df) == length(y),
    length(foldid) == length(y),
    all(foldid >= 1L)
  )

  n_folds <- max(foldid)

  # Direction of the metric: higher-is-better unless it is a loss/error metric.
  maximize <- match.arg(maximize, c("auto", "max", "min"))
  higher_better <- if (maximize == "auto") {
    !grepl("logloss|loss|rmse|mae|error|entropy", eval_metric, ignore.case = TRUE)
  } else {
    maximize == "max"
  }

  base_params <- modifyList(
    list(
      loss_function  = "MultiClass",
      eval_metric    = eval_metric,
      iterations     = iterations,
      # Keep every tree so the full validation curve can be traced.
      use_best_model = FALSE,
      random_seed    = random_seed,
      verbose        = 0
    ),
    params
  )

  # ── Cross-validated validation curve ──────────────────────────────────────
  fold_curves <- vector("list", n_folds)
  grid <- NULL

  for (k in seq_len(n_folds)) {
    idx_val <- which(foldid == k)
    idx_tr  <- which(foldid != k)

    learn_pool <- make_pool(X_df[idx_tr,  , drop = FALSE], y[idx_tr])
    val_pool   <- make_pool(X_df[idx_val, , drop = FALSE], y[idx_val])

    model_k <- with_seed(random_seed, {
      catboost.train(learn_pool, val_pool, params = base_params)
    })

    ntrees <- model_k$tree_count
    curve  <- catboost.eval_metrics(
      model_k, val_pool, eval_metric, eval_period = eval_period
    )[[eval_metric]]

    # Tree-count grid aligned to the staged metric (0 = baseline, no trees).
    if (is.null(grid)) {
      grid <- unique(round(seq(0, ntrees, length.out = length(curve))))
    }
    fold_curves[[k]] <- curve

    if (verbose) {
      message(sprintf("[catboost_v2] fold %d/%d trained (%d trees)",
                      k, n_folds, ntrees))
    }
  }

  curve_mat  <- do.call(cbind, fold_curves)  # [n_points x n_folds]
  mean_curve <- rowMeans(curve_mat)

  # Ignore the 0-tree baseline when picking the best iteration count.
  keep     <- grid > 0
  best_pos <- if (higher_better) {
    which(keep)[which.max(mean_curve[keep])]
  } else {
    which(keep)[which.min(mean_curve[keep])]
  }
  best_iterations <- max(grid[best_pos], 1L)

  if (verbose) {
    message(sprintf("[catboost_v2] best iterations = %d  (mean CV %s = %.4f)",
                    best_iterations, eval_metric, mean_curve[best_pos]))
  }

  # ── Refit final model on all rows at the CV-selected iteration count ───────
  final_params <- base_params
  final_params$iterations     <- best_iterations
  final_params$use_best_model <- FALSE

  full_pool <- make_pool(X_df, y)
  model <- with_seed(random_seed, {
    catboost.train(full_pool, params = final_params)
  })

  list(
    model           = model,
    best_iterations = best_iterations,
    eval_metric     = eval_metric,
    higher_better   = higher_better,
    cv = list(
      iterations  = grid,
      fold_metric = curve_mat,
      mean_metric = mean_curve
    ),
    foldid  = foldid,
    n_folds = n_folds
  )
}
