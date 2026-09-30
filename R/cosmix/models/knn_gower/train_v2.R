# ==============================================================================
# Training v2: kNN with diagonal Gower distance — full Cartesian grid search
#
# Every combination of feature weights in the supplied grids is evaluated.
#
# For each candidate weight vector:
#
#   1. Compute cross-validated accuracy for k = 1..kmax.
#   2. Select the best k for that weight vector.
#   3. Compare the resulting accuracy against the current global optimum.
#
# The final model therefore selects the (weights, k) combination that maximises
# mean cross-validated accuracy over the full supplied grid.
#
# IMPORTANT:
#
# The number of weight combinations grows as:
#
#   prod(length(grid_p))
#
# so a full grid search can become very expensive with many features.
# ==============================================================================

box::use(./utils[gower_feature_names, chars_to_factors])
box::use(utils[flush.console])
box::use(gower[gower_topn])


# ==============================================================================
# Internal helper: CV accuracy for every k given weights w
# ==============================================================================

.cv_acc_per_k_v2 <- function(folds, w, kmax, n_classes) {
  
  n_folds <- length(folds)
  
  acc_mat <- matrix(
    0,
    nrow = n_folds,
    ncol = kmax
  )
  
  for (f in seq_len(n_folds)) {
    
    fd <- folds[[f]]
    
    k_eff <- min(
      kmax,
      nrow(fd$train_df)
    )
    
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
        
        if (is.na(nb)) {
          break
        }
        
        votes[y_tr[nb]] <- votes[y_tr[nb]] + 1L
        
        acc_mat[f, k] <-
          acc_mat[f, k] +
          (which.max(votes) == fd$y_val[i])
      }
    }
    
    acc_mat[f, ] <- acc_mat[f, ] / n_val
  }
  
  colMeans(acc_mat)
}


# ==============================================================================
# Fit kNN model using diagonal Gower distance — full grid search
# ==============================================================================

#' Fit a kNN model using diagonal Gower distance — full grid search.
#'
#' Evaluates the complete Cartesian product of the supplied per-feature weight
#' grids. For each weight vector, cross-validation is performed for all values
#' of k from 1 to `kmax`. The combination of weights and k giving the highest
#' mean CV accuracy is selected.
#'
#' A weight of 0 completely removes a feature from the Gower distance.
#'
#' @param data
#'   A data frame containing all predictor columns referenced by `formula`.
#'
#' @param formula
#'   A one-sided formula selecting predictors.
#'
#' @param y
#'   Response vector, either factor or character.
#'
#' @param weight_values
#'   Named list mapping feature names to individual candidate weight grids.
#'   For example:
#'
#'   list(
#'     hu_log   = c(0, 1, 3, 9),
#'     endpoint = c(1, 3, 9)
#'   )
#'
#'   Features absent from the list use `default_grid`.
#'   If NULL, `default_grid` is used for every feature.
#'
#' @param default_grid
#'   Numeric vector used as the candidate grid for features not explicitly
#'   present in `weight_values`.
#'
#' @param kmax
#'   Maximum number of neighbours to consider.
#'
#' @param foldid
#'   Optional integer vector assigning observations to CV folds.
#'
#' @param n_folds
#'   Number of folds when `foldid` is NULL.
#'
#' @param seed
#'   Random seed used when folds must be generated.
#'
#' @param verbose
#'   If TRUE, print grid information and live progress.
#'
#' @return
#'   A `"cosmix_knn_gower"` object compatible with the existing prediction and
#'   evaluation functions.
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
                     seed          = 840L,
                     verbose       = TRUE) {
  
  withr::with_seed(seed, {
    
    # ==========================================================================
    # Response preparation
    # ==========================================================================
    
    classes <- levels(as.factor(y))
    
    n_classes <- length(classes)
    
    y_int <- as.integer(
      factor(
        y,
        levels = classes
      )
    )
    
    n <- nrow(data)
    
    
    # ==========================================================================
    # Feature subset
    # ==========================================================================
    
    feat_names <- gower_feature_names(
      data,
      formula
    )
    
    P <- length(feat_names)
    
    if (P == 0L) {
      stop("No valid predictor columns found in data.")
    }
    
    
    # ==========================================================================
    # Resolve per-feature weight grids
    # ==========================================================================
    
    if (!is.null(weight_values)) {
      
      unknown <- setdiff(
        names(weight_values),
        feat_names
      )
      
      if (length(unknown) > 0L) {
        
        warning(
          "weight_values contains names not in formula, ignoring: ",
          paste(
            unknown,
            collapse = ", "
          )
        )
      }
    }
    
    
    grids <- stats::setNames(
      lapply(
        feat_names,
        function(nm) {
          
          if (
            !is.null(weight_values) &&
            nm %in% names(weight_values)
          ) {
            
            weight_values[[nm]]
            
          } else {
            
            default_grid
          }
        }
      ),
      feat_names
    )
    
    
    # ==========================================================================
    # Display grid information
    # ==========================================================================
    
    message(
      sprintf(
        "[knn_gower_v2] %d features: %s",
        P,
        paste(
          feat_names,
          collapse = ", "
        )
      )
    )
    
    message(
      sprintf(
        "[knn_gower_v2] kmax: %d",
        kmax
      )
    )
    
    if (verbose) {
      
      message(
        "[knn_gower_v2] Per-feature grids:"
      )
      
      message(
        paste(
          sprintf(
            "  %-30s {%s}",
            feat_names,
            vapply(
              grids,
              function(g) {
                paste(
                  g,
                  collapse = ", "
                )
              },
              character(1L)
            )
          ),
          collapse = "\n"
        )
      )
    }
    
    
    # ==========================================================================
    # Predictor data
    # ==========================================================================
    
    feature_df <- chars_to_factors(
      data[
        ,
        feat_names,
        drop = FALSE
      ]
    )
    
    
    # ==========================================================================
    # Fold assignment
    # ==========================================================================
    
    if (is.null(foldid)) {
      
      foldid <- integer(n)
      
      foldid[sample(n)] <-
        rep_len(
          seq_len(n_folds),
          n
        )
    }
    
    n_folds <- max(foldid)
    
    
    folds <- lapply(
      seq_len(n_folds),
      function(f) {
        
        val_idx <- which(
          foldid == f
        )
        
        train_idx <- which(
          foldid != f
        )
        
        list(
          val_df =
            feature_df[
              val_idx,
              ,
              drop = FALSE
            ],
          
          train_df =
            feature_df[
              train_idx,
              ,
              drop = FALSE
            ],
          
          y_val =
            y_int[val_idx],
          
          y_train =
            y_int[train_idx]
        )
      }
    )
    
    
    # ==========================================================================
    # Construct full Cartesian weight grid
    # ==========================================================================
    browser()
    
    grid_df <- expand.grid(
      grids,
      KEEP.OUT.ATTRS = FALSE,
      stringsAsFactors = FALSE
    )
    
    
    # Remove the invalid case in which every feature has weight zero.
    grid_df <- grid_df[
      rowSums(grid_df != 0) > 0,
      ,
      drop = FALSE
    ]
    
    
    n_combinations <- nrow(grid_df)
    
    
    message(
      sprintf(
        "[knn_gower_v2] Full grid search: %s weight combinations",
        format(
          n_combinations,
          big.mark = ","
        )
      )
    )
    
    
    # ==========================================================================
    # Full grid search
    # ==========================================================================
    
    best_acc <- -Inf
    best_k   <- 1L
    best_w   <- NULL
    
    for (i in seq_len(n_combinations)) {
      
      # ------------------------------------------------------------------------
      # Current weight vector
      # ------------------------------------------------------------------------
      
      w_try <- as.numeric(
        grid_df[i, ]
      )
      
      names(w_try) <- feat_names
      
      
      # ------------------------------------------------------------------------
      # Cross-validation over k
      # ------------------------------------------------------------------------
      
      acc_per_k <- .cv_acc_per_k_v2(
        folds      = folds,
        w          = w_try,
        kmax       = kmax,
        n_classes  = n_classes
      )
      
      
      this_acc <- max(
        acc_per_k
      )
      
      this_k <- which.max(
        acc_per_k
      )
      
      
      # ------------------------------------------------------------------------
      # Update global optimum
      #
      # If accuracy ties, prefer smaller k.
      # ------------------------------------------------------------------------
      
      if (
        this_acc > best_acc ||
        (
          this_acc == best_acc &&
          this_k < best_k
        )
      ) {
        
        best_acc <- this_acc
        best_k   <- this_k
        best_w   <- w_try
      }
      
      
      # ------------------------------------------------------------------------
      # Progress
      # ------------------------------------------------------------------------
      
      if (verbose) {
        
        pct <- 100 * i / n_combinations
        
        cat(
          sprintf(
            paste0(
              "\r",
              "[knn_gower_v2] Progress: %6.2f%%",
              "  (%s/%s)",
              "  |  best acc: %.4f",
              "  |  best k: %d"
            ),
            pct,
            format(
              i,
              big.mark = ","
            ),
            format(
              n_combinations,
              big.mark = ","
            ),
            best_acc,
            best_k
          )
        )
        
        flush.console()
      }
    }
    
    
    if (verbose) {
      cat("\n")
    }
    
    
    # ==========================================================================
    # Final optimum
    # ==========================================================================
    
    w_current <- best_w
    
    
    # Recompute the full k curve at the optimum.
    acc_per_k <- .cv_acc_per_k_v2(
      folds      = folds,
      w          = w_current,
      kmax       = kmax,
      n_classes  = n_classes
    )
    
    
    k_opt <- which.max(
      acc_per_k
    )
    
    cv_acc <- max(
      acc_per_k
    )
    
    
    # ==========================================================================
    # Normalised weights
    # ==========================================================================
    
    w_norm <- w_current / sum(
      w_current
    )
    
    names(w_norm) <- feat_names
    names(w_current) <- feat_names
    
    
    # ==========================================================================
    # Final output
    # ==========================================================================
    
    message(
      sprintf(
        "[knn_gower_v2] Final k = %d  |  CV accuracy = %.3f",
        k_opt,
        cv_acc
      )
    )
    
    
    message(
      "[knn_gower_v2] Final weights:"
    )
    
    
    message(
      paste(
        sprintf(
          "  %-30s %g  (normalised: %.4f)",
          feat_names,
          w_current,
          w_norm
        ),
        collapse = "\n"
      )
    )
    
    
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