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

X_train <- cosmix $ models $ glmnet $ create_model_matrix(fml, cosmix$data_train) |>  
  cosmix $ models $ glmnet $ impute_na_columns ()
y_train <- cosmix $ data_train $ effect_class

# ── Pesticide-aware CV folds ──────────────────────────────────────────────────
# Each fold's validation set contains ~50% pesticides exclusive to that fold
# (unseen during training) and ~50% pesticides shared with other folds (seen).
foldid <- cosmix $ make_pesticide_folds(cosmix $ data_train)

mod <- cosmix $ models $ glmnet $ train(X = X_train, y = y_train, foldid = foldid, standardize = FALSE)

plot(mod)

cosmix $ models $ glmnet $ accuracy (model = mod, newx = X_train, newy = y_train)
cosmix $ models $ glmnet $ confusion_matrix(model = mod, newx = X_train, newy = y_train)


X_test <- cosmix $ models $ glmnet $ create_model_matrix(fml, cosmix$data_test, template = X_train) |>
  cosmix $ models $ glmnet $ impute_na_columns(X_train = X_train)
y_test <- cosmix $ data_test $ effect_class


cosmix $ models $ glmnet $ accuracy (model = mod, newx = X_test, newy = y_test)
cosmix $ models $ glmnet $ confusion_matrix(model = mod, newx = X_test, newy = y_test)

# Binary reduction
cosmix $ models $ glmnet $ accuracy (model = mod, newx = X_test, newy = y_test, binarize = TRUE)
cosmix $ models $ glmnet $ cross_entropy (model = mod, newx = X_test, newy = y_test) / log(2)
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


# ── Where do "slight effect" cases go? ───────────────────────────────────────
# For the training cases labelled 1 (slight effect), predict with the final
# model and tabulate how often the predicted class is 0 (no effect) or
# 2 (direct effect).

slight_idx <- which(y_train == "1")
X_slight <- X_train[slight_idx, , drop = FALSE]

pred_label <- predict(mod, newx = X_slight, s = "lambda.1se", type = "class")
pred_label <- as.vector(pred_label)

table(true = y_train[slight_idx], predicted = pred_label)

# Exclude self-predictions (class 1) to see the split between 0 and 2
mis <- pred_label != "1"
table(pred_label[mis])
prop.table(table(pred_label[mis]))
