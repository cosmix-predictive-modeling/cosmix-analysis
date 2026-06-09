#' Fit a kNN model with optional metric learning and automatic k selection.
#'
#' Variants supported:
#' - `metric = "lmnn"`: LMNN metric learning.
#' - `metric = "nca"`: NCA metric learning.
#' - `metric = "standardize"`: standardize features only.
#' - `metric = "none"`: no transformation.
#' - `weighted = FALSE`: no distance weighting in kNN.
#' - `classical = TRUE`: bypass metric learning and weighting, i.e. classical kNN.
#'
#' @export
train <- function(X,
                  y,
                  metric         = c("lmnn", "nca", "standardize", "none"),
                  classical      = FALSE,
                  weighted       = TRUE,
                  k_lmnn         = 5,
                  kmax           = 30,
                  regularization = 0.5,
                  kernel         = "triangular",
                  seed           = NULL,
                  optimizer      = "amsgrad",
                  max_iterations = 100000,
                  step_size      = 0.01,
                  tolerance      = 1e-7,
                  verbose        = FALSE) {
  box::use(kknn[train.kknn])
  
  metric <- match.arg(metric)
  
  if (classical) {
    metric   <- "none"
    weighted <- FALSE
  }
  
  if (!weighted) {
    kernel <- "rectangular"
  }
  
  if (!is.null(seed)) set.seed(seed)
  
  classes <- levels(as.factor(y))
  y_i     <- as.integer(factor(y, levels = classes))
  
  X_dense <- as.matrix(X)
  
  # ---------------------------------------------------------------------------
  # Stage 1: optional transformation
  # ---------------------------------------------------------------------------
  
  metric_output <- NULL
  center        <- NULL
  scale         <- NULL
  
  if (metric == "lmnn") {
    box::use(mlpack[lmnn])
    
    mm <- lmnn(
      input           = X_dense,
      labels          = as.matrix(y_i),
      k               = k_lmnn,
      regularization  = regularization,
      optimizer       = optimizer,
      max_iterations  = max_iterations,
      step_size       = step_size,
      tolerance       = tolerance,
      verbose         = verbose,
      batch_size      = 50,
      center          = FALSE,
      distance        = NA,
      linear_scan     = FALSE,
      normalize       = FALSE,
      passes          = NA,
      print_accuracy  = FALSE,
      rank            = NA,
      seed            = NA,
      update_interval = NA
    )
    
    Z <- mm$transformed_data
    metric_output <- mm$output
  }
  
  if (metric == "nca") {
    box::use(mlpack[nca])
    
    mm <- nca(
      input           = X_dense,
      labels          = as.matrix(y_i),
      optimizer       = optimizer,
      max_iterations  = max_iterations,
      step_size       = step_size,
      tolerance       = tolerance,
      verbose         = verbose,
      batch_size      = 50,
      distance        = NA,
      linear_scan     = FALSE,
      normalize       = FALSE,
      passes          = NA,
      seed            = NA,
      update_interval = NA
    )
    
    Z <- mm$transformed_data
    metric_output <- mm$output
  }
  
  if (metric == "standardize") {
    center <- colMeans(X_dense, na.rm = TRUE)
    scale  <- apply(X_dense, 2, stats::sd, na.rm = TRUE)
    
    scale[is.na(scale) | scale == 0] <- 1
    
    Z <- sweep(X_dense, 2, center, "-")
    Z <- sweep(Z, 2, scale, "/")
  }
  
  if (metric == "none") {
    Z <- X_dense
  }
  
  # ---------------------------------------------------------------------------
  # Stage 2: select k_nn via leave-one-out CV
  # ---------------------------------------------------------------------------
  
  Z_train <- as.data.frame(Z)
  colnames(Z_train) <- paste0("V", seq_len(ncol(Z_train)))
  Z_train$y <- factor(classes[y_i], levels = classes)
  
  kknn_cv <- train.kknn(
    formula = y ~ .,
    data    = Z_train,
    kmax    = kmax,
    kernel  = kernel,
    scale   = FALSE
  )
  
  k_nn <- kknn_cv$best.parameters$k
  
  cat("Metric:", metric, "\n")
  cat("Weighted prediction:", weighted, "\n")
  cat("CV-selected k_nn:", k_nn, "\n")
  
  structure(
    list(
      metric        = metric,
      metric_output = metric_output,
      center        = center,
      scale         = scale,
      kknn_train_df = Z_train,
      kknn_cv       = kknn_cv,
      classes       = classes,
      k_lmnn        = if (metric == "lmnn") k_lmnn else NULL,
      k_nn          = k_nn,
      kernel        = kernel,
      weighted      = weighted,
      classical     = classical
    ),
    class = "cosmix_knn"
  )
}
