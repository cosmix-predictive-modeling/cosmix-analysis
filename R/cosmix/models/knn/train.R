#' Fit an LMNN-transformed kNN model with automatic k selection.
#'
#' Two-stage training:
#' 1. **Metric learning**: [mlpack::lmnn()] learns a transformation of the
#'    feature space using `k_lmnn` target neighbours.
#' 2. **k selection**: [kknn::train.kknn()] performs leave-one-out CV on the
#'    *transformed* training data to select the best number of neighbours
#'    (`k_nn`) up to `kmax`.
#'
#' The two `k` values serve different roles and should be tuned independently.
#'
#' @param X Dense or sparse model matrix (rows = observations). Sparse matrices
#'   are automatically converted to dense for LMNN.
#' @param y Factor or character response vector.
#' @param k_lmnn Number of target neighbours for the LMNN metric learning step.
#' @param kmax Maximum number of neighbours considered during kknn CV; the
#'   best value is stored as `k_nn` in the returned model.
#' @param regularization LMNN regularization parameter (weight of the pull
#'   term; 0 = push only, 1 = pull only).
#' @param kernel kknn kernel type passed to [kknn::train.kknn()].
#' @param seed Optional integer seed for reproducibility.
#' @param optimizer LMNN optimiser (`"amsgrad"` or `"sgd"`).
#' @param max_iterations Maximum LMNN iterations.
#' @param step_size LMNN step size.
#' @param tolerance LMNN convergence tolerance.
#' @param verbose Logical; print LMNN progress.
#'
#' @return A list of class `"cosmix_knn"` containing the LMNN transformation
#'   matrix, the transformed training data frame, class labels,
#'   the kknn CV object (`kknn_cv`), and the CV-selected `k_nn`.
#'
#' @export
train <- function(X,
                  y,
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
  box::use(mlpack[lmnn], kknn[train.kknn])

  if (!is.null(seed)) set.seed(seed)

  classes <- levels(as.factor(y))
  y_i     <- as.integer(factor(y, levels = classes))

  # LMNN requires a dense numeric matrix
  X_dense <- as.matrix(X)

  # --- Stage 1: learn the metric ---
  mm <- lmnn(
    input          = X_dense,
    labels         = as.matrix(y_i),
    k              = k_lmnn,
    regularization = regularization,
    optimizer      = optimizer,
    max_iterations = max_iterations,
    step_size      = step_size,
    tolerance      = tolerance,
    verbose        = verbose,
    batch_size     = 50,
    center         = FALSE,
    distance       = NA,
    linear_scan    = FALSE,
    normalize      = FALSE,
    passes         = NA,
    print_accuracy = FALSE,
    rank           = NA,
    seed           = NA,
    update_interval = NA
  )

  # Build training data frame in the learned metric space
  Z_train <- as.data.frame(mm$transformed_data)
  colnames(Z_train) <- paste0("V", seq_len(ncol(Z_train)))
  Z_train$y <- factor(classes[y_i], levels = classes)

  # --- Stage 2: select k_nn via leave-one-out CV ---
  kknn_cv <- train.kknn(
    formula = y ~ .,
    data    = Z_train,
    kmax    = kmax,
    kernel  = kernel,
    scale   = FALSE  # already in the learned metric space
  )

  k_nn <- kknn_cv$best.parameters$k

  cat("CV-selected k_nn:", k_nn, "\n")

  structure(
    list(
      lmnn_output   = mm$output,   # (p x d) transformation matrix
      kknn_train_df = Z_train,
      kknn_cv       = kknn_cv,
      classes       = classes,
      k_lmnn        = k_lmnn,
      k_nn          = k_nn,
      kernel        = kernel
    ),
    class = "cosmix_knn"
  )
}
