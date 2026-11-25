# ── Data preparation ──────────────────────────────────────────────────────────

# Needed for S3 dispatch of predict.cv.glmnet / plot.cv.glmnet when the model
# is restored from exports/lasso.rds (the package is not attached by
# cosmix$models$lasso$train).
library(glmnet)

fml <- effect_class ~
  effect_type * endpoint * pesticide_type * paf_acute +
  effect_type * endpoint * pesticide_tmoa_group * paf_acute +
  effect_type * endpoint * pesticide_tmoa * paf_acute +
  effect_type * endpoint * pesticide * paf_acute +
  effect_type * endpoint_group * pesticide_type * paf_acute +
  effect_type * endpoint_group * pesticide_tmoa_group * paf_acute +
  effect_type * endpoint_group * pesticide_tmoa * paf_acute +
  effect_type * endpoint_group * pesticide * paf_acute +
  . +
  . ^ 2

X_train <- cosmix$data_train |>
  cosmix$models$lasso$create_model_matrix(formula = fml, data = _) |>
  cosmix$models$lasso$impute_na_columns()
y_train <- cosmix$data_train$effect_class

X_test <- cosmix$data_test |>
  cosmix$models$lasso$create_model_matrix(fml, data = _, template = X_train) |>
  cosmix$models$lasso$impute_na_columns(X_train = X_train)
y_test <- cosmix$data_test$effect_class
foldid <- cosmix$make_pesticide_folds(cosmix$data_train)

EXPORT_FILENAME <- "exports/lasso.rds"

# ── Model fit ─────────────────────────────────────────────────────────────────

if (!file.exists(EXPORT_FILENAME)) {
  mod <- cosmix$models$lasso$train(X = X_train, y = y_train, foldid = foldid,
                                   standardize = FALSE)
  saveRDS(mod, EXPORT_FILENAME)
} else {
  mod <- readRDS(EXPORT_FILENAME)
}

plot(mod)

# ── Evaluation ────────────────────────────────────────────────────────────────

probs_train <- cosmix$models$lasso$predict_proba(mod, X_train, "lambda.1se")
probs_test  <- cosmix$models$lasso$predict_proba(mod, X_test,  "lambda.1se")

# In-sample (overfitting check) and test report: all metrics + both confusion
# matrices (ternary and binary).
cosmix$evaluation$evaluate_predictions(probs_train, y_train)
cosmix$evaluation$evaluate_predictions(probs_test,  y_test)

# Direct vs indirect effects
idx_direct <- cosmix$data_test$effect_type == "direct"
cosmix$evaluation$evaluate_predictions(probs_test[idx_direct, ],   y_test[idx_direct])
cosmix$evaluation$evaluate_predictions(probs_test[!idx_direct, ],  y_test[!idx_direct])

# ── Non-zero Lasso coefficients ───────────────────────────────────────────────

coef_tidy <- function(mod, s) {
  coef_list <- coef(mod, s = s)
  # coef() on cv.lasso returns a list of sparse matrices (one per class)
  # for multinomial, or a single matrix for binomial.
  if (!is.list(coef_list)) coef_list <- list(coef_list)

  purrr::map(names(coef_list), \(cls) {
    mat <- coef_list[[cls]]
    tibble::tibble(
      class = cls,
      term  = rownames(mat),
      coef  = as.numeric(mat)
    )
  }) |>
    purrr::list_rbind() |>
    dplyr::filter(coef != 0, term != "(Intercept)") |>
    dplyr::arrange(class, dplyr::desc(abs(coef)))
}

coefs_1se <- coef_tidy(mod, "lambda.1se")

coefs_1se
