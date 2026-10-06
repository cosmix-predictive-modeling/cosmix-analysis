fml_hu <- effect_class ~ 
  effect_type * endpoint * pesticide_type * hu_log + 
  effect_type * endpoint * pesticide_tmoa_group * hu_log +
  effect_type * endpoint * pesticide_tmoa * hu_log + 
  effect_type * endpoint * pesticide * hu_log +
  . +
  . ^ 2

fml_paf <- effect_class ~ 
  effect_type * endpoint * pesticide_type * paf_acute + 
  effect_type * endpoint * pesticide_tmoa_group * paf_acute +
  effect_type * endpoint * pesticide_tmoa * paf_acute + 
  effect_type * endpoint * pesticide * paf_acute +
  . +
  . ^ 2

X_train_hu <- cosmix $ models $ glmnet $ create_model_matrix(fml_hu, cosmix$data_train) |>  
  cosmix $ models $ glmnet $ impute_na_columns ()
X_train_paf <- cosmix $ models $ glmnet $ create_model_matrix(fml_paf, cosmix$data_train) |>  
  cosmix $ models $ glmnet $ impute_na_columns ()
y_train <- cosmix $ data_train $ effect_class

# ── Pesticide-aware CV folds ──────────────────────────────────────────────────
# Each fold's validation set contains ~50% pesticides exclusive to that fold
# (unseen during training) and ~50% pesticides shared with other folds (seen).
foldid <- cosmix $ make_pesticide_folds(cosmix $ data_train)

mod_hu <- cosmix $ models $ glmnet $ train(X = X_train_hu, y = y_train, foldid = foldid)
mod_paf <- cosmix $ models $ glmnet $ train(X = X_train_paf, y = y_train, foldid = foldid)


plot(mod_hu)
plot(mod_paf)

mod <- mod_paf
X_train <- X_train_paf
fml <- fml_paf

cosmix $ models $ glmnet $ accuracy (model = mod, newx = X_train, newy = y_train)
cosmix $ models $ glmnet $ confusion_matrix(model = mod, newx = X_train, newy = y_train)


X_test <- cosmix $ models $ glmnet $ create_model_matrix(fml, cosmix$data_test, template = X_train) |>
  cosmix $ models $ glmnet $ impute_na_columns(X_train = X_train)
y_test <- cosmix $ data_test $ effect_class


cosmix $ models $ glmnet $ accuracy (model = mod, newx = X_test, newy = y_test)
cosmix $ models $ glmnet $ confusion_matrix(model = mod, newx = X_test, newy = y_test)

# Binary reduction
cosmix $ models $ glmnet $ accuracy (model = mod, newx = X_test, newy = y_test, binarize = TRUE)
cosmix $ models $ glmnet $ cross_entropy (model = mod, newx = X_test, newy = y_test)
cosmix $ models $ glmnet $ confusion_matrix(model = mod, newx = X_test, newy = y_test, binarize = TRUE)

# Pesticides seen during training
cosmix$models$glmnet$accuracy(model = mod, newx = X_test, newy = y_test, subset = cosmix$test_seen_idx, binarize = TRUE)
cosmix$models$glmnet$confusion_matrix(model = mod, newx = X_test, newy = y_test, subset = cosmix$test_seen_idx, binarize = TRUE)

# Pesticides not seen during training
cosmix$models$glmnet$accuracy(model = mod, newx = X_test, newy = y_test, subset = cosmix$test_unseen_idx, binarize = TRUE)
cosmix$models$glmnet$confusion_matrix(model = mod, newx = X_test, newy = y_test, subset = cosmix$test_unseen_idx, binarize = TRUE)

# Direct effects
cosmix$models$glmnet$accuracy(model = mod, newx = X_test, newy = y_test, subset = cosmix$data_test$effect_type == "direct", binarize = TRUE)
cosmix$models$glmnet$confusion_matrix(model = mod, newx = X_test, newy = y_test, subset = cosmix$data_test$effect_type == "direct", binarize = TRUE)

# Indirect effects
cosmix$models$glmnet$accuracy(model = mod, newx = X_test, newy = y_test, subset = cosmix$data_test$effect_type == "indirect", binarize = TRUE)
cosmix$models$glmnet$confusion_matrix(model = mod, newx = X_test, newy = y_test, subset = cosmix$data_test$effect_type == "indirect", binarize = TRUE)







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

# # ── Drop one importance ──────────────────────────────────────────────────────

# term_importance <- cosmix $ models $ glmnet $ drop_one_importance(
#   formula = fml, 
#   data_train = cosmix $ data_train,
#   data_test = cosmix $ data_test,
#   y_train = y_train,
#   y_test = y_test,
#   baseline_train = cosmix $ models $ glmnet $ accuracy (model = mod, newx = X_train, newy = y_train),
#   baseline_test = cosmix $ models $ glmnet $ accuracy (model = mod, newx = X_test, newy = y_test),
#   alpha = 1,
#   foldid = foldid
# )

# # ── Drop predictor importance ─────────────────────────────────────────────────

View(predictor_importance)

predictor_importance <- cosmix $ models $ glmnet $ drop_predictor_importance(
  formula = fml,
  data_train = cosmix $ data_train,
  data_test = cosmix $ data_test,
  y_train = y_train,
  y_test = y_test,
  baseline_train = cosmix $ models $ glmnet $ accuracy (model = mod, newx = X_train, newy = y_train),
  baseline_test = cosmix $ models $ glmnet $ accuracy (model = mod, newx = X_test, newy = y_test),
  alpha = 1,
  foldid = foldid
)
# saveRDS(predictor_importance, "exports/glmnet_predictor_importance.rds")
