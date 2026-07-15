library(dplyr)
library(rsample)
library(mlpack)

# --------------------------------------------------------------------
# Utilities
# --------------------------------------------------------------------

make_row_id <- function(df) {
  df %>% mutate(.row_id = dplyr::row_number())
}

get_fold_indices <- function(split_obj) {
  tr <- rsample::analysis(split_obj)
  va <- rsample::assessment(split_obj)
  list(tr_idx = tr$.row_id, va_idx = va$.row_id)
}

acc <- function(pred_i, truth_i) mean(pred_i == truth_i)

# mlpack knn neighbors -> majority vote
knn_predict_from_neighbors <- function(neighbors, y_train_int) {
  nn <- neighbors

  pred <- integer(nrow(nn))
  
  for (j in seq_len(nrow(nn))) {
    labs <- y_train_int[ nn[j, ] ]
    pred[j] <- as.integer(names(which.max(table(labs))))
  }
  pred
}

# --------------------------------------------------------------------
# One fold evaluation
# --------------------------------------------------------------------

eval_one_fold <- function(X_train_ohe, 
                          y_train_i,
                          tr_idx, 
                          va_idx,
                          k,
                          regularization,
                          verbose = FALSE) {
  # subset (NOTE: here X_train_ohe is row-major: n x p)
  Xtr <- X_train_ohe[tr_idx, , drop = FALSE]
  Xva <- X_train_ohe[va_idx, , drop = FALSE]
  ytr <- y_train_i[tr_idx] |> as.matrix(ncol = 1)
  yva <- y_train_i[va_idx]  |> as.matrix(ncol = 1)
  
  # fit metric model
  ### TODO el tiempo se pasa aqui...
  mm <- mlpack::lmnn(
    input = Xtr,
    labels = ytr,
    k = k,
    regularization = regularization,
    verbose = verbose,
    
    
    batch_size = 50,
    center = FALSE,
    distance = NA,
    linear_scan = FALSE,
    max_iterations = 100000,
    normalize = FALSE,
    optimizer = "amsgrad",
    passes = NA,
    print_accuracy = FALSE,
    rank = NA,
    seed = NA,
    step_size = 0.01, # Default 0.01
    tolerance = 1e-7, # Default 1e-7,
    update_interval = NA
  )
  

  # transform
  Ztr <- mm$transformed_data
  Zva <- Xva %*% mm$output
  
  # knn and predict
  nn <- mlpack::knn(reference = Ztr, query = Zva, k = k, verbose = verbose)
  pred_i <- knn_predict_from_neighbors(nn$neighbors, ytr)
  
  acc(pred_i, yva)
}

# --------------------------------------------------------------------
# CV over folds for a single hyperparameter setting
# --------------------------------------------------------------------

cv_score_setting <- function(X_train_ohe, 
                             y_train_i,
                             folds,
                             k,
                             regularization,
                             verbose = FALSE) 
{
  fold_acc <- numeric(length(folds$splits))
  
  for (fi in seq_along(folds$splits)) {
    cat("\tComputing fold #", fi)
    
    idx <- get_fold_indices(folds$splits[[fi]])
    
    fold_acc[fi] <- eval_one_fold(
      X_train_ohe = X_train_ohe,
      y_train_i = y_train_i,
      tr_idx = idx$tr_idx,
      va_idx = idx$va_idx,
      k = k,
      regularization = regularization,
      verbose = verbose
    )
  }
  
  list(mean_acc = mean(fold_acc), fold_acc = fold_acc)
}

# --------------------------------------------------------------------
# Grid search drivers
# --------------------------------------------------------------------

tune_lmnn <- function(X_train_ohe, 
                      y_train_i, 
                      folds,
                      k_grid = c(3, 5, 7),
                      regularization_grid = c(0.1, 0.3, 0.5, 0.7),
                      verbose = FALSE) {
  
  res <- list()
  ii <- 0L
  
  
  for (k in k_grid) {
    for (regularization in regularization_grid) {
      cat("Computing (k, reg) = (", k, ", ", regularization, ")")
      ii <- ii + 1L
      sc <- cv_score_setting(
        X_train_ohe = X_train_ohe,
        y_train_i = y_train_i,
        folds = folds,
        k = k,
        regularization = regularization,
        verbose = verbose)
      
      res[[ii]] <- data.frame(
        k = k,
        regularization = regularization,
        mean_acc = sc$mean_acc
      )
    }
  }

  
  bind_rows(res) %>% arrange(desc(mean_acc))
}
