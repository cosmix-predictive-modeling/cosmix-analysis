# ==============================================================================
# Training: kNN with diagonal Gower distance (via the {gower} package)
#
# Both the per-feature weights (w_p) and the number of neighbours (k) are
# selected jointly by cross-validated accuracy.
#
# Optimisation strategy
# ─────────────────────
# Weights are parameterised on the log scale: w_p = exp(theta_p).  This
# enforces non-negativity and makes the search scale-invariant (only relative
# magnitudes matter because Gower distance is already normalised per feature).
# The starting point theta = 0 corresponds to uniform weights.
#
# For each candidate theta, the objective calls gower::gower_topn() on every
# CV fold, sweeps k = 1..kmax via incremental vote updates, and returns
# -max_k(mean CV accuracy), so weights and k are optimised jointly.
#
# After convergence a single clean pass over the optimal weights selects k.
# ==============================================================================

box::use(./utils[gower_feature_names])
box::use(gower[gower_topn])


# Internal: mean CV accuracy per k given weights w.
# folds: list of lists with val_df, train_df, y_val (int), y_train (int).
# Returns numeric vector of length kmax.
#
.cv_acc_per_k <- function(folds, w, kmax, n_classes) {
  n_folds <- length(folds)
  acc_mat <- matrix(0, nrow = n_folds, ncol = kmax)

  for (f in seq_len(n_folds)) {
    fd    <- folds[[f]]
    n_tr  <- nrow(fd$train_df)
    k_eff <- min(kmax, n_tr)

    topn  <- gower_topn(
      x       = fd$x_df_val,
      y       = fd$x_df_train,
      n       = k_eff,
      weights = w
    )
    # topn$index:    k_eff × n_val integer matrix (row indices into train_df)
    # topn$distance: k_eff × n_val numeric matrix

    n_val <- ncol(topn$index)
    y_tr  <- fd$y_int_train

    for (i in seq_len(n_val)) {
      votes <- integer(n_classes)
      names(votes)
      for (k in seq_len(k_eff)) {
        nb <- topn$index[k, i]
        if (is.na(nb)) break
        votes[y_tr[nb]] <- votes[y_tr[nb]] + 1L
        acc_mat[f, k] <- acc_mat[f, k] + (which.max(votes) == fd$y_int_val[i])
      }
    }

    acc_mat[f, ] <- acc_mat[f, ] / n_val
  }

  colMeans(acc_mat)
}


#' Fit a kNN model using diagonal Gower distance with CV-optimised weights and k.
#'
#' Feature weights in the Gower distance and the number of neighbours are
#' selected jointly by cross-validated accuracy.  Mixed-type predictors (numeric
#' and categorical) are handled natively by [gower::gower_topn()]; missing
#' values propagate correctly without any imputation.
#'
#' @param data      A data frame containing all predictor columns referenced by
#'   `formula`.  Typically `cosmix$data_train` (already preprocessed).
#' @param formula   A one-sided formula selecting predictors, e.g.
#'   `~ hu_log + endpoint + pesticide_type`.  Each main-effect term gets its
#'   own Gower weight; interaction terms are ignored.
#' @param y         Response vector (factor or character) of length `nrow(data)`.
#' @param kmax      Maximum number of neighbours to consider during CV
#'   (default 30).
#' @param foldid    Optional integer vector of fold assignments (same length as
#'   `nrow(data)`, values in `1:n_folds`).  Pass the result of
#'   `cosmix$make_pesticide_folds()` for pesticide-aware splits.  If `NULL`
#'   (default), simple K-fold assignment is used.
#' @param n_folds   Number of folds when `foldid` is `NULL` (default 10).
#' @param max_iter  Maximum Nelder-Mead iterations for weight optimisation
#'   (default 500).  Increase for more thorough search at the cost of speed.
#' @param seed      Random seed for fold assignment and reproducibility.
#' @param verbose   If `TRUE`, print Nelder-Mead trace and a weight summary.
#'
#' @return A `"cosmix_knn_gower"` list with:
#'   \describe{
#'     \item{feature_names}{Character vector of predictor column names.}
#'     \item{train_df}{Training feature data frame (needed at prediction time).}
#'     \item{y_train}{Integer-coded training labels.}
#'     \item{classes}{Character vector of class levels.}
#'     \item{weights}{Optimised feature weights (raw, positive).}
#'     \item{weights_norm}{Weights normalised to sum to 1.}
#'     \item{k}{CV-selected number of neighbours.}
#'     \item{cv_acc_per_k}{Mean CV accuracy for each k at optimal weights.}
#'   }
#'
#' @export
train <- function(data,
                  formula,
                  y,
                  kmax     = 30L,
                  foldid   = NULL,
                  n_folds  = 10L,
                  method  = "SANN",
                  max_iter = 500L,
                  seed     = 840L,
                  ...,
                  verbose  = FALSE) {

  withr::with_seed(seed, {

    classes   <- levels(as.factor(y))
    n_classes <- length(classes)
    y_int     <- as.integer(factor(y, levels = classes))
    n         <- nrow(data)

    # ── Feature subset ────────────────────────────────────────────────────────
    feat_names <- gower_feature_names(data, formula)
    P          <- length(feat_names)
    if (P == 0L) stop("No valid predictor columns found in data.")

    x_df <- data[, feat_names, drop = FALSE]

    message(sprintf("[knn_gower] %d features: %s", P, paste(feat_names, collapse = ", ")))

    # ── Fold assignment ────────────────────────────────────────────────────────
    if (is.null(foldid)) {
      foldid <- integer(n)
      foldid[sample(n)] <- rep_len(seq_len(n_folds), n)
    }
    n_folds <- max(foldid)

    # ── Pre-slice data per fold ────────────────────────────────────────────────
    # Store the subsetted data frames so the optimisation loop only calls
    # gower_topn() — no distance pre-computation required.
    folds <- lapply(seq_len(n_folds), function(f) {
      val_idx   <- which(foldid == f)
      train_idx <- which(foldid != f)
      list(
        x_df_val   = x_df[val_idx,   , drop = FALSE],
        x_df_train = x_df[train_idx, , drop = FALSE],
        y_int_val    = y_int[val_idx],
        y_int_train  = y_int[train_idx]
      )
    })

    # ── Objective: -max_k(mean CV accuracy) ───────────────────────────────────
    objective <- function(theta) {
      w <- exp(theta)
      -max(.cv_acc_per_k(folds, w, kmax, n_classes))
    }

    message(sprintf(
      "[knn_gower] Optimising %d weights via Nelder-Mead (max_iter = %d) ...",
      P, max_iter
    ))

    # Start at rep(1, P): equivalent to uniform weights after normalisation,
    # but avoids the degenerate Nelder-Mead simplex that arises from rep(0, P).
    # When par[i] = 0, optim perturbs by only 2.5e-4 (a near-invisible step in
    # log-weight space); when par[i] = 1, the perturbation is 0.05 x 1 = 0.05,
    # so the simplex properly explores the weight landscape.
    opt <- stats::optim(
      par     = rep(1, P),
      fn      = objective,
      method  = "SANN",
      control = list(
        maxit  = max_iter,
        reltol = 1e-5,
        trace  = as.integer(verbose),
        ...
      )
    )

    if (opt$convergence != 0L)
      warning("Nelder-Mead did not fully converge (code ", opt$convergence,
              "). Consider increasing max_iter.")

    w_opt <- exp(opt$par)

    # ── Final k selection at optimal weights ──────────────────────────────────
    acc_per_k <- .cv_acc_per_k(folds, w_opt, kmax, n_classes)
    k_opt     <- which.max(acc_per_k)
    cv_acc    <- max(acc_per_k)

    w_norm <- w_opt / sum(w_opt)
    names(w_norm) <- feat_names

    message(sprintf("[knn_gower] CV-selected k = %d  |  CV accuracy = %.3f", k_opt, cv_acc))
    message("[knn_gower] Normalised feature weights:")
    message(paste(
      sprintf("  %-30s %.4f", feat_names, w_norm),
      collapse = "\n"
    ))

    structure(
      list(
        feature_names = feat_names,
        x_df          = x_df,
        y_int         = y_int,
        classes       = classes,
        weights       = w_opt,
        weights_norm  = w_norm,
        k             = k_opt,
        cv_acc_per_k  = acc_per_k
      ),
      class = "cosmix_knn_gower"
    )
  })
}
