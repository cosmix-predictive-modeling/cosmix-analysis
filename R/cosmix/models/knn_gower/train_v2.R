# ==============================================================================
# Training v2: kNN with diagonal Gower distance — coordinate-wise grid search
#
# The locally-constant nature of the accuracy objective makes smooth numerical
# optimisers (Nelder-Mead, L-BFGS-B) unreliable: they see a flat landscape and
# stop at the starting point.  A grid search sidesteps this entirely.
#
# Full cross-product search is O(G^P) and only tractable for tiny P.  Instead
# we use coordinate-wise grid search (a discrete analogue of coordinate
# descent):
#
#   1. Initialise all weights to `init_weight`.
#   2. For each feature p in turn, evaluate every value in `weight_values`
#      while keeping all other weights fixed.  Update w_p to the best value.
#   3. Repeat for `n_passes` passes (or until no weight changes).
#
# This is O(passes × P × G × n_folds × n_val × k_max) — fast, exact over the
# supplied grid, and robust to flat regions.
#
# Within each weight evaluation, k is also selected: for each candidate weight
# vector we compute CV accuracy for k = 1..kmax and take the (k, w) pair that
# jointly maximises it.
# ==============================================================================

box::use(./utils[gower_feature_names, chars_to_factors])
box::use(gower[gower_topn])


# Internal: reused from train.R — CV accuracy for every k given weights w.
.cv_acc_per_k_v2 <- function(folds, w, kmax, n_classes) {
  n_folds <- length(folds)
  acc_mat <- matrix(0, nrow = n_folds, ncol = kmax)

  # browser()
  for (f in seq_len(n_folds)) {
    fd    <- folds[[f]]
    k_eff <- min(kmax, nrow(fd$train_df))

    topn  <- gower_topn(
      x       = fd$val_df,
      y       = fd$train_df,
      n       = k_eff,
      weights = w
    )

    n_val <- ncol(topn$index)
    y_tr  <- fd$y_train

    for (i in seq_len(n_val)) {
      votes <- integer(n_classes)
      for (k in seq_len(k_eff)) {
        nb <- topn$index[k, i]
        if (is.na(nb)) break
        votes[y_tr[nb]] <- votes[y_tr[nb]] + 1L
        acc_mat[f, k] <- acc_mat[f, k] + (which.max(votes) == fd$y_val[i])
      }
    }

    acc_mat[f, ] <- acc_mat[f, ] / n_val
  }

  colMeans(acc_mat)
}


#' Fit a kNN model using diagonal Gower distance — coordinate-wise grid search.
#'
#' Replaces the Nelder-Mead optimiser from [train()] with an explicit grid
#' search that is robust to the locally-constant accuracy objective.  For each
#' feature in turn, every candidate weight in `weight_values` is tried while
#' all other weights are held fixed; the best value is kept and the search
#' moves on to the next feature.  This is repeated for `n_passes` passes.
#' Within each evaluation the number of neighbours `k` is also grid-searched
#' over `1:kmax`, so both hyperparameters are selected jointly.
#'
#' A weight of `0` completely removes a feature from the distance computation,
#' so including `0` in `weight_values` gives implicit feature selection.
#'
#' @param data          A data frame containing all predictor columns referenced
#'   by `formula`.
#' @param formula       A one-sided formula selecting predictors.
#' @param y             Response vector (factor or character).
#' @param weight_values Named list mapping feature names to their individual
#'   candidate weight grids, e.g.
#'   `list(hu_log = c(0, 1, 9), endpoint = c(1, 3, 9))`.
#'   Features absent from the list use `default_grid`.  `NULL` (default) applies
#'   `default_grid` to every feature.  Only relative magnitudes matter (Gower
#'   normalises by the sum of active weights).  Include `0` in a feature's grid
#'   to allow that feature to be dropped entirely.
#' @param default_grid Numeric vector used as the candidate grid for any feature
#'   not explicitly named in `weight_values`. Default: `c(0, 1, 3, 9, 27)`.
#' @param kmax          Maximum number of neighbours to consider (default 30).
#' @param foldid        Optional integer fold-assignment vector.  Pass the
#'   result of `cosmix$make_pesticide_folds()` for pesticide-aware splits.
#' @param n_folds       Number of folds when `foldid` is `NULL` (default 10).
#' @param n_passes      Number of coordinate-wise passes (default 3).  One pass
#'   visits every feature once; extra passes refine weights that interact.
#' @param cv_threshold  Minimum improvement in mean CV accuracy required to
#'   accept a new weight value for a feature.  If the best grid value improves
#'   CV accuracy by less than this amount over the current weight, the weight is
#'   left unchanged.  Default: `0.001`.
#' @param init_weight   Starting weight for all features before the first pass
#'   (default `1`).  Must be one of the values in `weight_values`.
#' @param seed          Random seed for fold assignment.
#' @param verbose       If `TRUE`, print per-pass progress.
#'
#' @return A `"cosmix_knn_gower"` list (same structure as [train()]), compatible
#'   with [predict_knn_gower()], [accuracy()], and [confusion_matrix()].
#'
#' @export
train_v2 <- function(data,
                     formula,
                     y,
                     weight_values = NULL,
                     default_grid  = c(0, 1, 3, 9, 27),
                     kmax          = 30L,
                     foldid        = NULL,
                     n_folds       = 10L,
                     n_passes      = 3L,
                     init_weight   = 1,
                     cv_threshold  = 0.001,
                     seed          = 840L,
                     verbose       = TRUE) {

  withr::with_seed(seed, {

    classes   <- levels(as.factor(y))
    n_classes <- length(classes)
    y_int     <- as.integer(factor(y, levels = classes))
    n         <- nrow(data)

    # ── Feature subset ────────────────────────────────────────────────────────
    feat_names <- gower_feature_names(data, formula)
    P          <- length(feat_names)
    if (P == 0L) stop("No valid predictor columns found in data.")

    # ── Resolve per-feature weight grids ──────────────────────────────────────
    # weight_values is a named list mapping feature names to candidate grids.
    # Any feature not listed falls back to default_grid.
    if (!is.null(weight_values)) {
      unknown <- setdiff(names(weight_values), feat_names)
      if (length(unknown) > 0L)
        warning("weight_values contains names not in formula, ignoring: ",
                paste(unknown, collapse = ", "))
    }

    grids <- stats::setNames(
      lapply(feat_names, function(nm) {
        if (!is.null(weight_values) && nm %in% names(weight_values))
          weight_values[[nm]]
        else
          default_grid
      }),
      feat_names
    )

    # Starting weight: use init_weight for each feature if present in its grid,
    # otherwise fall back to the first value in that feature's grid.
    w_start <- vapply(feat_names, function(nm) {
      g <- grids[[nm]]
      if (init_weight %in% g) init_weight else g[[1L]]
    }, numeric(1L))

    message(sprintf("[knn_gower_v2] %d features: %s", P, paste(feat_names, collapse = ", ")))
    message(sprintf("[knn_gower_v2] passes: %d  |  kmax: %d", n_passes, kmax))
    if (verbose) {
      message("[knn_gower_v2] Per-feature grids:")
      message(paste(
        sprintf("  %-30s {%s}", feat_names, vapply(grids, function(g) paste(g, collapse = ", "), character(1L))),
        collapse = "\n"
      ))
    }

    feature_df <- chars_to_factors(data[, feat_names, drop = FALSE])

    # ── Fold assignment ────────────────────────────────────────────────────────
    if (is.null(foldid)) {
      foldid <- integer(n)
      foldid[sample(n)] <- rep_len(seq_len(n_folds), n)
    }
    n_folds <- max(foldid)

    folds <- lapply(seq_len(n_folds), function(f) {
      val_idx   <- which(foldid == f)
      train_idx <- which(foldid != f)
      list(
        val_df   = feature_df[val_idx,   , drop = FALSE],
        train_df = feature_df[train_idx, , drop = FALSE],
        y_val    = y_int[val_idx],
        y_train  = y_int[train_idx]
      )
    })

    # ── Coordinate-wise grid search ───────────────────────────────────────────
    w_current <- w_start
    best_acc  <- -Inf
    best_k    <- 1L

    for (pass in seq_len(n_passes)) {
      changed <- FALSE

      for (p in seq_len(P)) {
        best_val_p       <- w_current[p]
        best_acc_p       <- -Inf
        best_k_p         <- best_k
        acc_at_current_p <- -Inf   # CV acc at the current weight for feature p

        for (val in grids[[feat_names[p]]]) {
          w_try      <- w_current
          w_try[p]   <- val

          # Guard: if all weights are 0, gower has nothing to compute
          if (all(w_try == 0)) next

          acc_per_k  <- .cv_acc_per_k_v2(folds, w_try, kmax, n_classes)
          this_acc   <- max(acc_per_k)
          this_k     <- which.max(acc_per_k)

          # Track accuracy at the current weight value as the baseline
          if (val == w_current[p]) acc_at_current_p <- this_acc

          if (this_acc > best_acc_p ||
              (this_acc == best_acc_p && this_k < best_k_p)) {
            best_acc_p <- this_acc
            best_k_p   <- this_k
            best_val_p <- val
          }
        }

        if (best_val_p != w_current[p] &&
            best_acc_p >= acc_at_current_p + cv_threshold) {
          if (verbose)
            message(sprintf(
              "  [pass %d] %-25s  w: %g -> %g  |  CV acc: %.4f  k: %d",
              pass, feat_names[p], w_current[p], best_val_p, best_acc_p, best_k_p
            ))
          w_current[p]  <- best_val_p
          best_k        <- best_k_p
          best_acc      <- best_acc_p
          changed       <- TRUE
        }
      }

      if (verbose)
        message(sprintf("[knn_gower_v2] End of pass %d  |  best CV acc so far: %.4f", pass, best_acc))

      if (!changed) {
        message(sprintf("[knn_gower_v2] Converged after %d pass(es).", pass))
        break
      }
    }

    # Final CV accuracy curve at converged weights (for diagnostic use)
    acc_per_k <- .cv_acc_per_k_v2(folds, w_current, kmax, n_classes)
    k_opt     <- which.max(acc_per_k)
    cv_acc    <- max(acc_per_k)

    w_norm            <- w_current / sum(w_current)
    names(w_norm)     <- feat_names
    names(w_current)  <- feat_names

    message(sprintf("[knn_gower_v2] Final k = %d  |  CV accuracy = %.3f", k_opt, cv_acc))
    message("[knn_gower_v2] Final weights:")
    message(paste(
      sprintf("  %-30s %g  (normalised: %.4f)", feat_names, w_current, w_norm),
      collapse = "\n"
    ))

    structure(
      list(
        feature_names = feat_names,
        train_df      = feature_df,
        y_train       = y_int,
        classes       = classes,
        weights       = w_current,
        weights_norm  = w_norm,
        k             = k_opt,
        cv_acc_per_k  = acc_per_k
      ),
      class = "cosmix_knn_gower"
    )
  })
}
