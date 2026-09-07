fml <- effect_class ~ endpoint * pesticide_type * pesticide_tmoa * hu_log + 
  # dt50 + 
  # henry +
  # koc +
  # log_kow +
  # exposure_type +
  # indoor_outdoor + 
  # climate + 
  # sediment_type +
  # nutrient_add +
  # has_macrophytes +
  # volume_L +
  # cosm_type +
  # duration_day +
  # applications +
  1

X_train <- cosmix $ models $ glmnet $ create_model_matrix(fml, cosmix$data_train) |>  
  cosmix $ models $ glmnet $ impute_na_columns ()
y_train <- cosmix $ data_train $ effect_class

# ── Pesticide-aware CV folds ──────────────────────────────────────────────────
# Each fold's validation set contains ~50% pesticides exclusive to that fold
# (unseen during training) and ~50% pesticides shared with other folds (seen).
foldid <- cosmix $ make_pesticide_folds(cosmix $ data_train)

mod <- cosmix $ models $ glmnet $ train(X = X_train, y = y_train, foldid = foldid)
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
cosmix $ models $ glmnet $ cross_entropy (model = mod, newx = X_test, newy = y_test)
cosmix $ models $ glmnet $ confusion_matrix(model = mod, newx = X_test, newy = y_test, binarize = TRUE)

# # Pesticides seen during training
# cosmix$models$glmnet$accuracy(model = mod, newx = X_test, newy = y_test, subset = cosmix$test_seen_idx)
# cosmix$models$glmnet$confusion_matrix(model = mod, newx = X_test, newy = y_test, subset = cosmix$test_seen_idx)
# 
# # Pesticides not seen during training
# cosmix$models$glmnet$accuracy(model = mod, newx = X_test, newy = y_test, subset = cosmix$test_unseen_idx)
# cosmix$models$glmnet$confusion_matrix(model = mod, newx = X_test, newy = y_test, subset = cosmix$test_unseen_idx)



# X_test_all <- cosmix $ models $ glmnet $ create_model_matrix(fml, cosmix$data_test_all, template = X_train) |>
#   cosmix $ models $ glmnet $ impute_na_columns(X_train = X_train)
# y_test_all <- cosmix $ data_test_all$ effect_class


# cosmix $ models $ glmnet $ accuracy (model = mod, newx = X_test_all, newy = y_test_all)
# cosmix $ models $ glmnet $ confusion_matrix(model = mod, newx = X_test_all, newy = y_test_all)

# # Binary reduction
# cosmix $ models $ glmnet $ accuracy (model = mod, newx = X_test_all, newy = y_test_all, binarize = TRUE)
# cosmix $ models $ glmnet $ confusion_matrix(model = mod, newx = X_test_all, newy = y_test_all, binarize = TRUE)


# ── Drop one importance ──────────────────────────────────────────────────────

term_importance <- cosmix $ models $ glmnet $ drop_one_importance(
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

# ── Drop predictor importance ─────────────────────────────────────────────────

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
