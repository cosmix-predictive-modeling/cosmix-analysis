#' Drop-one term importance via accuracy decrease.
#'
#' For each term in `formula`, refits a cv.glmnet model with that term
#' removed and records the drop in accuracy on both the training and test
#' sets relative to the full-model baseline.
#'
#' A positive value means accuracy decreased when that term was dropped
#' (i.e. the term is useful). A negative value means dropping the term
#' actually *improved* accuracy (likely noise / overfitting).
#'
#' @param formula Model formula used to build design matrices.
#' @param data_train Training data frame.
#' @param data_test  Test data frame.
#' @param y_train    Response vector for training set.
#' @param y_test     Response vector for test set.
#' @param baseline_train Optional pre-computed baseline accuracy on the
#'   training set. If `NULL`, the full model is fitted internally.
#' @param baseline_test  Optional pre-computed baseline accuracy on the
#'   test set. If `NULL`, the full model is fitted internally.
#' @param alpha      Elastic-net mixing parameter passed to [train()].
#' @param nfolds     Number of CV folds passed to [train()].
#' @param seed       Optional integer seed for reproducibility. The same
#'   seed is re-set before each refitted model so results are comparable.
#'
#' @return A data frame with columns `dropped_term`, `importance_train`,
#'   and `importance_test`.
#'
#' @export
drop_one_importance <- function(formula,
                                data_train,
                                data_test,
                                y_train,
                                y_test,
                                baseline_train = NULL,
                                baseline_test  = NULL,
                                alpha          = 0.5,
                                nfolds         = 10,
                                seed           = NULL) {
  box::use(
    ./utils[create_model_matrix, impute_na_columns], 
    ./train[train], 
    ./test[accuracy],
    stats[terms, as.formula]
  )

  formula_terms <- attr(terms(formula), "term.labels")
  response      <- deparse(formula[[2]])

  # Compute baselines from the full model if not provided
  if (is.null(baseline_train) || is.null(baseline_test)) {
    X_full_train <- create_model_matrix(formula, data_train) |>
      impute_na_columns ()
    X_full_test  <- create_model_matrix(formula, data_test, template = X_full_train) |>
      impute_na_columns ()

    full_model <- train(X_full_train, y_train, alpha = alpha, nfolds = nfolds, seed = seed)

    if (is.null(baseline_train))
      baseline_train <- accuracy(full_model, X_full_train, y_train)
    if (is.null(baseline_test))
      baseline_test  <- accuracy(full_model, X_full_test, y_test)
  }

  result <- data.frame(
    dropped_term     = formula_terms,
    importance_train = NA_real_,
    importance_test  = NA_real_
  )

  for (j in seq_along(formula_terms)) {
    cat("Processing term", j, "of", length(formula_terms), ":", formula_terms[j], "\n")

    fml_j <- paste(response, "~ 1 +",
                   paste(formula_terms[-j], collapse = " + ")) |>
      as.formula()

    X_j_train <- create_model_matrix(fml_j, data_train) |>
      impute_na_columns ()
    X_j_test  <- create_model_matrix(fml_j, data_test, template = X_j_train) |>
      impute_na_columns ()

    mod_j <- train(X_j_train, y_train, alpha = alpha, nfolds = nfolds, seed = seed)

    result$importance_train[j] <- baseline_train - accuracy(mod_j, X_j_train, y_train)
    result$importance_test[j]  <- baseline_test  - accuracy(mod_j, X_j_test,  y_test)

    cat("  importance_train:", round(result$importance_train[j], 4),
        " importance_test:",  round(result$importance_test[j],  4), "\n")
  }

  result
}


#' Drop-predictor importance via accuracy decrease.
#'
#' For each base predictor appearing in `formula`, refits a cv.glmnet model
#' with that predictor **and every interaction term involving it** removed,
#' then records the drop in accuracy on both the training and test sets
#' relative to the full-model baseline.
#'
#' A positive value means accuracy decreased when that predictor was dropped
#' (i.e. the predictor is useful). A negative value means dropping it
#' actually *improved* accuracy (likely noise / overfitting).
#'
#' @param formula Model formula used to build design matrices.
#' @param data_train Training data frame.
#' @param data_test  Test data frame.
#' @param y_train    Response vector for training set.
#' @param y_test     Response vector for test set.
#' @param baseline_train Optional pre-computed baseline accuracy on the
#'   training set. If `NULL`, the full model is fitted internally.
#' @param baseline_test  Optional pre-computed baseline accuracy on the
#'   test set. If `NULL`, the full model is fitted internally.
#' @param alpha      Elastic-net mixing parameter passed to [train()].
#' @param nfolds     Number of CV folds passed to [train()].
#' @param seed       Optional integer seed for reproducibility.
#'
#' @return A data frame with columns `dropped_predictor`, `n_terms_dropped`,
#'   `importance_train`, and `importance_test`.
#'
#' @export
drop_predictor_importance <- function(formula,
                                      data_train,
                                      data_test,
                                      y_train,
                                      y_test,
                                      baseline_train = NULL,
                                      baseline_test  = NULL,
                                      alpha          = 0.5,
                                      nfolds         = 10,
                                      seed           = NULL) {
  box::use(
    ./utils[create_model_matrix, impute_na_columns],
    ./train[train],
    ./test[accuracy],
    stats[terms, as.formula]
  )

  all_terms  <- attr(terms(formula), "term.labels")
  response   <- deparse(formula[[2]])

  # Base predictors are terms without ':'
  predictors <- all_terms[!grepl(":", all_terms, fixed = TRUE)]

  # Compute baselines from the full model if not provided
  if (is.null(baseline_train) || is.null(baseline_test)) {
    X_full_train <- create_model_matrix(formula, data_train) |>
      impute_na_columns()
    X_full_test  <- create_model_matrix(formula, data_test, template = X_full_train) |>
      impute_na_columns()

    full_model <- train(X_full_train, y_train, alpha = alpha, nfolds = nfolds, seed = seed)

    if (is.null(baseline_train))
      baseline_train <- accuracy(full_model, X_full_train, y_train)
    if (is.null(baseline_test))
      baseline_test  <- accuracy(full_model, X_full_test, y_test)
  }

  result <- data.frame(
    dropped_predictor = predictors,
    n_terms_dropped   = NA_integer_,
    importance_train  = NA_real_,
    importance_test   = NA_real_
  )

  for (j in seq_along(predictors)) {
    pred <- predictors[j]
    cat("Processing predictor", j, "of", length(predictors), ":", pred, "\n")

    # Drop all terms that involve this predictor (main effect + interactions)
    involves_pred <- vapply(
      all_terms,
      function(t) pred %in% strsplit(t, ":", fixed = TRUE)[[1]],
      logical(1)
    )
    remaining_terms <- all_terms[!involves_pred]
    result$n_terms_dropped[j] <- sum(involves_pred)

    fml_j <- if (length(remaining_terms) == 0) {
      as.formula(paste(response, "~ 1"))
    } else {
      as.formula(paste(response, "~ 1 +", paste(remaining_terms, collapse = " + ")))
    }

    X_j_train <- create_model_matrix(fml_j, data_train) |>
      impute_na_columns()
    X_j_test  <- create_model_matrix(fml_j, data_test, template = X_j_train) |>
      impute_na_columns()

    mod_j <- train(X_j_train, y_train, alpha = alpha, nfolds = nfolds, seed = seed)

    result$importance_train[j] <- baseline_train - accuracy(mod_j, X_j_train, y_train)
    result$importance_test[j]  <- baseline_test  - accuracy(mod_j, X_j_test,  y_test)

    cat("  terms dropped:", result$n_terms_dropped[j],
        " importance_train:", round(result$importance_train[j], 4),
        " importance_test:",  round(result$importance_test[j],  4), "\n")
  }

  result
}
