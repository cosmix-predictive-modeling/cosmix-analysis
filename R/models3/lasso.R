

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
  cosmix $ models $ glmnet $ create_model_matrix(formula = fml, data = _) |>  
  cosmix $ models $ glmnet $ impute_na_columns ()
y_train <- cosmix $ data_train $ effect_class

X_test <- cosmix$data_test |>
  cosmix $ models $ glmnet $ create_model_matrix(fml, data = _, template = X_train) |>
  cosmix $ models $ glmnet $ impute_na_columns(X_train = X_train)
y_test <- cosmix $ data_test $ effect_class

# ── Pesticide-aware CV folds ──────────────────────────────────────────────────
# Each fold's validation set contains ~50% pesticides exclusive to that fold
# (unseen during training) and ~50% pesticides shared with other folds (seen).
foldid <- cosmix $ make_pesticide_folds(cosmix $ data_train)

mod <- cosmix $ models $ glmnet $ train(X = X_train, y = y_train, foldid = foldid, standardize = FALSE)

plot(mod)

# ── Evaluation
probs_train <- cosmix$models$glmnet$predict_proba(mod, X_train, "lambda.1se")
probs_test  <- cosmix$models$glmnet$predict_proba(mod, X_test,  "lambda.1se")

# In-sample (overfitting check) and test report: all metrics + both confusion
# matrices (ternary and binary).
cosmix$evaluation$evaluate_predictions(probs_train, y_train)
cosmix$evaluation$evaluate_predictions(probs_test,  y_test)

# Direct vs indirect effects
idx_direct <- cosmix$data_test$effect_type == "direct"
cosmix$evaluation$evaluate_predictions(probs_test[idx_direct, ],   y_test[idx_direct])
cosmix$evaluation$evaluate_predictions(probs_test[!idx_direct, ], y_test[!idx_direct])

baseline_train <- cosmix$evaluation$evaluate_predictions(probs_train, y_train)$metrics[["acc_3class"]]
baseline_test  <- cosmix$evaluation$evaluate_predictions(probs_test,  y_test)$metrics[["acc_3class"]]







# ── Non-zero Lasso coefficients ───────────────────────────────────────────────

coef_tidy <- function(mod, s) {
  coef_list <- coef(mod, s = s)
  # coef() on cv.glmnet returns a list of sparse matrices (one per class)
  # for multinomial, or a single matrix for binomial.
  if (!is.list(coef_list)) coef_list <- list(coef_list)
  
  purrr::map(names(coef_list), \(cls) {
    mat <- coef_list[[cls]]
    tibble::tibble(
      class  = cls,
      term   = rownames(mat),
      coef   = as.numeric(mat)
    )
  }) |>
    purrr::list_rbind() |>
    dplyr::filter(coef != 0, term != "(Intercept)") |>
    dplyr::arrange(class, dplyr::desc(abs(coef)))
}

coefs_1se <- coef_tidy(mod, "lambda.1se")

# How many non-zero terms per class at each lambda?
dplyr::bind_rows(
  dplyr::count(coefs_1se, class) |> dplyr::mutate(lambda = "1se")
) |> tidyr::pivot_wider(names_from = lambda, values_from = n)

# Non-zero coefficients at lambda.min (most predictive)
View(coefs_1se)
