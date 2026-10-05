fml <- effect_class ~ 
  endpoint * pesticide_type * hu_log + 
  endpoint * pesticide_tmoa_group * hu_log +
  endpoint * pesticide_tmoa * hu_log + 
  endpoint * pesticide * hu_log +
  . +
  . ^ 2



X_train <- cosmix $ models $ glmnet $ create_model_matrix(fml, cosmix$data_train_indirect) |>  
  cosmix $ models $ glmnet $ impute_na_columns ()
y_train <- cosmix $ data_train_indirect $ effect_class

# ── Pesticide-aware CV folds ──────────────────────────────────────────────────
# Each fold's validation set contains ~50% pesticides exclusive to that fold
# (unseen during training) and ~50% pesticides shared with other folds (seen).
foldid <- cosmix $ make_pesticide_folds_indirect(cosmix $ data_train_indirect)

mod <- cosmix $ models $ glmnet $ train(X = X_train, y = y_train, foldid = foldid)
plot(mod)

cosmix $ models $ glmnet $ accuracy (model = mod, newx = X_train, newy = y_train, s = "lambda.1se")
cosmix $ models $ glmnet $ accuracy (model = mod, newx = X_train, newy = y_train, s = "lambda.min")
cosmix $ models $ glmnet $ confusion_matrix(model = mod, newx = X_train, newy = y_train, s = "lambda.min")


X_test <- cosmix $ models $ glmnet $ create_model_matrix(fml, cosmix$data_test_indirect, template = X_train) |>
  cosmix $ models $ glmnet $ impute_na_columns(X_train = X_train)
y_test <- cosmix $ data_test_indirect $ effect_class


cosmix $ models $ glmnet $ accuracy (model = mod, newx = X_test, newy = y_test, s = "lambda.min")
cosmix $ models $ glmnet $ confusion_matrix(model = mod, newx = X_test, newy = y_test, s = "lambda.min")

# Binary reduction
cosmix $ models $ glmnet $ accuracy (model = mod, newx = X_test, newy = y_test, binarize = TRUE, s = "lambda.min")
cosmix $ models $ glmnet $ cross_entropy (model = mod, newx = X_test, newy = y_test, s = "lambda.min")
cosmix $ models $ glmnet $ confusion_matrix(model = mod, newx = X_test, newy = y_test, binarize = TRUE, s = "lambda.min")

# Pesticides seen during training
cosmix$models$glmnet$accuracy(model = mod, newx = X_test, newy = y_test, subset = cosmix$test_seen_idx_indirect, binarize = TRUE)
cosmix$models$glmnet$confusion_matrix(model = mod, newx = X_test, newy = y_test, subset = cosmix$test_seen_idx_indirect)

# Pesticides not seen during training
cosmix$models$glmnet$accuracy(model = mod, newx = X_test, newy = y_test, subset = cosmix$test_unseen_idx_indirect, binarize = TRUE)
cosmix$models$glmnet$confusion_matrix(model = mod, newx = X_test, newy = y_test, subset = cosmix$test_unseen_idx_indirect)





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

coefs_1se <- coef_tidy(mod, "lambda.min")

# How many non-zero terms per class at each lambda?
dplyr::bind_rows(
  dplyr::count(coefs_1se, class) |> dplyr::mutate(lambda = "1se")
) |> tidyr::pivot_wider(names_from = lambda, values_from = n)

# Non-zero coefficients at lambda.min (most predictive)
View(coefs_1se)

# # ── Drop one importance ──────────────────────────────────────────────────────

# term_importance <- cosmix $ models $ glmnet $ drop_one_importance(
#   formula = fml, 
#   data_train = cosmix $ data_train_indirect,
#   data_test = cosmix $ data_test_indirect,
#   y_train = y_train,
#   y_test = y_test,
#   baseline_train = cosmix $ models $ glmnet $ accuracy (model = mod, newx = X_train, newy = y_train),
#   baseline_test = cosmix $ models $ glmnet $ accuracy (model = mod, newx = X_test, newy = y_test),
#   alpha = 1,
#   foldid = foldid
# )

# # ── Drop predictor importance ─────────────────────────────────────────────────
predictor_importance <- readRDS("exports/glmnet_predictor_importance_indirect.rds")

View(predictor_importance)

# predictor_importance <- cosmix $ models $ glmnet $ drop_predictor_importance(
#   formula = fml,
#   data_train = cosmix $ data_train_indirect,
#   data_test = cosmix $ data_test_indirect,
#   y_train = y_train,
#   y_test = y_test,
#   baseline_train = cosmix $ models $ glmnet $ accuracy (model = mod, newx = X_train, newy = y_train),
#   baseline_test = cosmix $ models $ glmnet $ accuracy (model = mod, newx = X_test, newy = y_test),
#   alpha = 1,
#   foldid = foldid
# )
# saveRDS(predictor_importance, "exports/glmnet_predictor_importance_indirect.rds")
