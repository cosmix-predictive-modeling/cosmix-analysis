# ==============================================================================
# Training v3: kNN with diagonal Gower distance — coordinate-wise optimisation
#
# Replaces the full Cartesian grid search (v2) with coordinate descent:
# each pass sweeps through every feature weight in turn, performing a 1-D
# grid search while holding all other weights fixed.
#
#   Evaluations per pass:  P × |grid_1d|
#   vs full Cartesian:     |grid_1d|^P
#
# With P = 20 and |grid_1d| = 30: 600 vs 3.5 × 10^44  evaluations per pass.
#
# Multiple random restarts are supported via `n_restarts` to mitigate
# convergence to poor local optima.
#
# Weights may be exactly 0 (feature exclusion) because the 1-D grid always
# includes 0 as a candidate value.
# ==============================================================================

box::use(./utils[gower_feature_names, chars_to_factors])
box::use(utils[flush.console])
box::use(gower[gower_topn])


# ==============================================================================
# Internal: CV accuracy vector across k = 1..kmax for a given weight vector
# ==============================================================================

.cv_acc_per_k_v3 <- function(folds, w, kmax, n_classes) {

  n_folds <- length(folds)
  acc_mat  <- matrix(0, nrow = n_folds, ncol = kmax)

  for (f in seq_len(n_folds)) {

    fd    <- folds[[f]]
    k_eff <- min(kmax, nrow(fd$train_df))

    topn <- gower_topn(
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
        acc_mat[f, k]   <- acc_mat[f, k] + (which.max(votes) == fd$y_val[i])
      }
    }

    acc_mat[f, ] <- acc_mat[f, ] / n_val
  }

  colMeans(acc_mat)
}


# Internal: best (acc, k) summary for a weight vector
.eval_weights <- function(w, folds, kmax, n_classes) {
  acc_per_k <- .cv_acc_per_k_v3(folds, w, kmax, n_classes)
  list(
    acc       = max(acc_per_k),
    k         = which.max(acc_per_k),
    acc_per_k = acc_per_k
  )
}


# Internal: one full coordinate-descent pass.
# Returns updated weight vector and the best accuracy achieved.
.cd_pass <- function(w, grid_1d, folds, kmax, n_classes, verbose, pass_num, P, feat_names) {

  for (p in seq_len(P)) {

    best_acc_p <- -Inf
    best_val_p <- w[p]

    for (val in grid_1d) {
      w_try    <- w
      w_try[p] <- val

      # Skip degenerate case where every weight is zero
      if (all(w_try == 0)) next

      acc <- .eval_weights(w_try, folds, kmax, n_classes)$acc

      if (acc > best_acc_p ||
          (acc == best_acc_p && val < best_val_p)) {
        best_acc_p <- acc
        best_val_p <- val
      }
    }

    w[p] <- best_val_p

    if (verbose) {
      cat(sprintf(
        "\r[knn_gower_v3] Pass %d | feature %d/%d (%-30s) | best acc so far: %.4f   ",
        pass_num, p, P, feat_names[p], best_acc_p
      ))
      flush.console()
    }
  }

  if (verbose) cat("\n")

  list(w = w, acc = .eval_weights(w, folds, kmax, n_classes)$acc)
}


# ==============================================================================
# Fit kNN model — coordinate-wise weight optimisation
# ==============================================================================

#' Fit a kNN model using diagonal Gower distance — coordinate-wise optimisation.
#'
#' Optimises per-feature Gower weights and the number of neighbours jointly by
#' cross-validated accuracy.  Weights are found by **coordinate descent**: each
#' pass sweeps through every feature in turn and picks the 1-D optimum from a
#' candidate grid, holding all other weights fixed.  This scales linearly in
#' the number of features instead of exponentially (as in the full grid search
#' of `train_v2`).
#'
#' A weight of exactly 0 excludes the feature from the Gower distance
#' (implicit feature selection), because 0 is always included in the 1-D grid.
#'
#' @param data         A data frame containing all predictor columns referenced
#'   by `formula`.
#' @param formula      A one-sided formula selecting predictors, e.g.
#'   `~ hu_log + endpoint + pesticide_type`.
#' @param y            Response vector (factor or character).
#' @param grid_1d      Numeric vector of candidate weight values tried per
#'   coordinate per pass.  Defaults to 0 plus 29 log-spaced values from 0.01
#'   to 10. Adjust the upper bound or density to suit your problem.
#' @param kmax         Maximum number of neighbours considered during CV
#'   (default 30).
#' @param n_passes     Maximum number of full coordinate-descent passes
#'   (default 5).  Terminates early if weights do not change between passes.
#' @param n_restarts   Number of random starting points to try (default 3).
#'   The best solution across all restarts is returned.
#' @param foldid       Optional integer vector of fold assignments (same length
#'   as `nrow(data)`).  Pass the result of `cosmix$make_pesticide_folds()` for
#'   pesticide-aware splits.  If `NULL`, simple K-fold assignment is used.
#' @param n_folds      Number of folds when `foldid` is `NULL` (default 10).
#' @param seed         Random seed for fold assignment and restart
#'   initialisation (default 840).
#' @param verbose      If `TRUE`, print per-feature progress and summaries.
#'
#' @return A `"cosmix_knn_gower"` list compatible with the existing prediction
#'   and evaluation functions:
#'   \describe{
#'     \item{feature_names}{Character vector of predictor column names.}
#'     \item{train_df}{Training feature data frame.}
#'     \item{y_train}{Integer-coded training labels.}
#'     \item{classes}{Character vector of class levels.}
#'     \item{weights}{Optimised feature weights (raw, non-negative).}
#'     \item{weights_norm}{Weights normalised to sum to 1.}
#'     \item{k}{CV-selected number of neighbours.}
#'     \item{cv_acc_per_k}{Mean CV accuracy for each k at optimal weights.}
#'   }
#'
#' @export
train_v3 <- function(data,
                     formula,
                     y,
                     grid_1d    = c(0, exp(seq(log(0.01), log(10), length.out = 29L))),
                     kmax       = 30L,
                     n_passes   = 5L,
                     n_restarts = 3L,
                     foldid     = NULL,
                     n_folds    = 10L,
                     seed       = 840L,
                     verbose    = TRUE) {

  withr::with_seed(seed, {

    # ==========================================================================
    # Response preparation
    # ==========================================================================

    classes   <- levels(as.factor(y))
    n_classes <- length(classes)
    y_int     <- as.integer(factor(y, levels = classes))
    n         <- nrow(data)

    # ==========================================================================
    # Feature subset
    # ==========================================================================

    feat_names <- gower_feature_names(data, formula)
    P          <- length(feat_names)

    if (P == 0L) stop("No valid predictor columns found in data.")

    x_df <- chars_to_factors(data[, feat_names, drop = FALSE])

    message(sprintf("[knn_gower_v3] %d features: %s", P, paste(feat_names, collapse = ", ")))
    message(sprintf("[knn_gower_v3] grid_1d: %d values in [%.3g, %.3g]",
                    length(grid_1d), min(grid_1d), max(grid_1d)))
    message(sprintf("[knn_gower_v3] %d restart(s) × up to %d pass(es), kmax = %d",
                    n_restarts, n_passes, kmax))

    # ==========================================================================
    # Fold assignment
    # ==========================================================================

    if (is.null(foldid)) {
      foldid <- integer(n)
      foldid[sample(n)] <- rep_len(seq_len(n_folds), n)
    }
    n_folds <- max(foldid)

    folds <- lapply(seq_len(n_folds), function(f) {
      val_idx   <- which(foldid == f)
      train_idx <- which(foldid != f)
      list(
        val_df   = x_df[val_idx,   , drop = FALSE],
        train_df = x_df[train_idx, , drop = FALSE],
        y_val    = y_int[val_idx],
        y_train  = y_int[train_idx]
      )
    })

    # ==========================================================================
    # Coordinate descent with random restarts
    # ==========================================================================

    global_best_acc <- -Inf
    global_best_w   <- NULL

    # Positive (non-zero) candidates for random initialisation
    grid_pos <- grid_1d[grid_1d > 0]
    if (length(grid_pos) == 0L) grid_pos <- 1

    for (restart in seq_len(n_restarts)) {

      if (verbose) {
        message(sprintf("\n[knn_gower_v3] ── Restart %d / %d ──", restart, n_restarts))
      }

      # ── Starting weights ────────────────────────────────────────────────────
      # Restart 1: uniform weights (1 for every feature).
      # Subsequent restarts: draw independently from grid_pos.
      w <- if (restart == 1L) {
        rep(1, P)
      } else {
        sample(grid_pos, P, replace = TRUE)
      }
      names(w) <- feat_names

      # ── Coordinate descent passes ────────────────────────────────────────────
      for (pass in seq_len(n_passes)) {

        if (verbose) {
          message(sprintf("[knn_gower_v3] Pass %d / %d", pass, n_passes))
        }

        w_prev <- w

        result <- .cd_pass(
          w          = w,
          grid_1d    = grid_1d,
          folds      = folds,
          kmax       = kmax,
          n_classes  = n_classes,
          verbose    = verbose,
          pass_num   = pass,
          P          = P,
          feat_names = feat_names
        )

        w <- result$w

        if (verbose) {
          message(sprintf("[knn_gower_v3] Pass %d done | acc = %.4f", pass, result$acc))
        }

        # Early stopping: no weight changed
        if (identical(w, w_prev)) {
          if (verbose) message("[knn_gower_v3] Weights unchanged — stopping early.")
          break
        }
      }

      # ── Update global best ──────────────────────────────────────────────────
      if (result$acc > global_best_acc) {
        global_best_acc <- result$acc
        global_best_w   <- w
        if (verbose) {
          message(sprintf("[knn_gower_v3] New global best: acc = %.4f", global_best_acc))
        }
      }
    }

    # ==========================================================================
    # Final k selection at global-best weights
    # ==========================================================================

    acc_per_k <- .cv_acc_per_k_v3(folds, global_best_w, kmax, n_classes)
    k_opt     <- which.max(acc_per_k)
    cv_acc    <- max(acc_per_k)

    w_norm        <- global_best_w / sum(global_best_w)
    names(w_norm) <- feat_names
    names(global_best_w) <- feat_names

    # ==========================================================================
    # Summary
    # ==========================================================================

    message(sprintf(
      "\n[knn_gower_v3] CV-selected k = %d  |  CV accuracy = %.4f",
      k_opt, cv_acc
    ))
    message("[knn_gower_v3] Final weights (sorted by normalised weight):")

    ord <- order(w_norm, decreasing = TRUE)
    message(paste(
      sprintf("  %-30s %8.4f  (raw: %g)",
              feat_names[ord], w_norm[ord], global_best_w[ord]),
      collapse = "\n"
    ))

    # ==========================================================================
    # Return
    # ==========================================================================

    structure(
      list(
        feature_names = feat_names,
        train_df      = x_df,
        y_train       = y_int,
        classes       = classes,
        weights       = global_best_w,
        weights_norm  = w_norm,
        k             = k_opt,
        cv_acc_per_k  = acc_per_k
      ),
      class = "cosmix_knn_gower"
    )
  })
}
