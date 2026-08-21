#' Fit a Naive Bayes model with cross-validated feature selection.
#'
#' Features are ranked by univariate association with the response:
#' - Factor predictors: chi-squared statistic.
#' - Numeric predictors: one-way ANOVA F-statistic.
#'
#' Cross-validation is then used to select the optimal subset size from
#' `sizes`. The final model is fitted on the full training data with the
#' selected features using [naivebayes::naive_bayes()], which fits a proper
#' categorical (multinomial) distribution for factor columns and a Gaussian
#' for numeric columns.
#'
#' Data preparation (factor coercion, level alignment, imputation) is handled
#' internally; callers pass the raw data frame directly.
#'
#' @param formula  A formula of the form `response ~ predictor1 + predictor2 + ...`.
#' @param data     A data frame containing both predictors and the response.
#' @param sizes    Integer vector of feature subset sizes to evaluate.
#' @param nfolds   Number of CV folds. Ignored when `foldid` is supplied.
#' @param foldid   Optional integer vector of length `nrow(data)` assigning
#'   each observation to a fold. Use [cosmix$make_pesticide_folds()] for a
#'   pesticide-aware assignment.
#' @param laplace    Non-negative smoothing value passed to [naivebayes::naive_bayes()].
#' @param usekernel  If `TRUE`, kernel density estimation is used for numeric
#'   predictors; passed to [naivebayes::naive_bayes()].
#' @param usepoisson If `TRUE`, a Poisson distribution is assumed for
#'   non-negative integer predictors; passed to [naivebayes::naive_bayes()].
#' @param metric Currently unused; kept for API compatibility.
#' @param seed   Optional integer seed for reproducibility.
#' @param ...    Additional arguments forwarded to [naivebayes::naive_bayes()].
#'
#' @return A list of class `"cosmix_naivebayes"` containing the fitted model
#'   and selection metadata.
#'
#' @export
train <- function(formula,
                  data,
                  sizes      = c(2, 4, 6, 8),
                  nfolds     = 10,
                  foldid     = NULL,
                  laplace    = 0,
                  usekernel  = FALSE,
                  usepoisson = FALSE,
                  metric     = "Accuracy",
                  seed       = 840,
                  ...) {
  box::use(naivebayes[naive_bayes], withr[with_seed])
  box::use(./utils[prepare_nb_data, impute_nb_data])
  box::use(stats[...])

  # ── 0. Prepare typed + imputed predictor matrix ───────────────────────────
  X        <- prepare_nb_data(formula, data)
  X        <- impute_nb_data(X)

  response_name <- all.vars(formula[[2]])
  y_factor      <- as.factor(data[[response_name]])
  all_cols      <- names(X)

  # ── 1. Rank features by univariate association with y ─────────────────────
  scores <- vapply(all_cols, function(col) {
    if (is.factor(X[[col]])) {
      chisq.test(table(X[[col]], y_factor), correct = FALSE)$statistic
    } else {
      summary(aov(X[[col]] ~ y_factor))[[1]][["F value"]][1]
    }
  }, numeric(1))

  ranked_cols <- names(sort(scores, decreasing = TRUE))

  # ── 2. Build folds if not supplied ────────────────────────────────────────
  if (is.null(foldid)) {
    withr::with_seed(seed,
      foldid <- sample(rep(seq_len(nfolds), length.out = nrow(X)))
    )
  }
  k <- max(foldid)

  # ── 3. CV accuracy for each subset size ───────────────────────────────────
  cv_acc <- withr::with_seed(seed, {
    vapply(sizes, function(s) {
      cols_s <- ranked_cols[seq_len(min(s, length(ranked_cols)))]
      fml_s  <- reformulate(cols_s, response = response_name)
      fold_acc <- vapply(seq_len(k), function(f) {
        tr    <- which(foldid != f)
        vl    <- which(foldid == f)
        tr_df <- cbind(X[tr, cols_s, drop = FALSE],
                       setNames(data.frame(y_factor[tr]), response_name))
        fit   <- naive_bayes(fml_s, data = tr_df,
                             laplace = laplace, usekernel = usekernel,
                             usepoisson = usepoisson, ...)
        preds <- predict(fit, newdata = X[vl, cols_s, drop = FALSE])
        mean(preds == y_factor[vl])
      }, numeric(1))
      mean(fold_acc)
    }, numeric(1))
  })

  # ── 4. Select best size and refit on full training data ───────────────────
  best_size <- sizes[which.max(cv_acc)]
  best_cols <- ranked_cols[seq_len(min(best_size, length(ranked_cols)))]
  best_fml  <- reformulate(best_cols, response = response_name)
  full_df   <- cbind(X[, best_cols, drop = FALSE],
                     setNames(data.frame(y_factor), response_name))
  final_fit <- naive_bayes(best_fml, data = full_df,
                           laplace = laplace, usekernel = usekernel,
                           usepoisson = usepoisson, ...)

  structure(
    list(
      model          = final_fit,
      formula        = formula,
      X_train        = X,
      features       = best_cols,
      ranked_cols    = ranked_cols,
      feature_scores = scores[ranked_cols],
      cv_accuracy    = setNames(cv_acc, sizes),
      best_size      = best_size,
      classes        = levels(y_factor),
      sizes          = sizes,
      nfolds         = k,
      metric         = metric
    ),
    class = "cosmix_naivebayes"
  )
}
