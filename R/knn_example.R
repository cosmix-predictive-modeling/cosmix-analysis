box::use(./cosmix)

# Columns mirror the sandbox (knn-mlpack-test.R), no interactions needed
# since the metric learning captures non-linear structure.
fml <- effect_class ~
  1 +
  endpoint +
  effect_type +
  pesticide +
  pesticide_type +
  tmoa +
  hu_log +
  hydrology +
  exposition_type +
  temperature


X_train <- cosmix $ models $ knn $ create_model_matrix(fml, cosmix$data_train) |>
  cosmix $ models $ knn $ impute_na_columns()
X_test  <- cosmix $ models $ knn $ create_model_matrix(fml, cosmix$data_test, template = X_train) |>
  cosmix $ models $ knn $ impute_na_columns(X_train = X_train)
y_train <- cosmix $ data_train $ effect_class
y_test  <- cosmix $ data_test  $ effect_class


# Train: LMNN metric learning, then kknn LOO-CV to select k_nn.
# k_lmnn controls the metric learning; kmax is the search range for k_nn.
# Note: expect several minutes for the full dataset.
mod <- cosmix $ models $ knn $ train(
  X              = X_train,
  y              = y_train,
  k_lmnn         = 5,
  kmax           = 30,
  regularization = 0.5,
  kernel         = "triangular",
  seed           = 7341
)

# Inspect the CV curve and the selected k_nn
mod$kknn_cv
mod$k_nn


cosmix $ models $ knn $ accuracy(model = mod, newx = X_train, newy = y_train)
cosmix $ models $ knn $ accuracy(model = mod, newx = X_test,  newy = y_test)
cosmix $ models $ knn $ confusion_matrix(model = mod, newx = X_test, newy = y_test)


# Drop-one importance (expensive: one LMNN refit per term)
importance <- cosmix $ models $ knn $ drop_one_importance(
  formula        = fml,
  data_train     = cosmix $ data_train,
  data_test      = cosmix $ data_test,
  y_train        = y_train,
  y_test         = y_test,
  k_lmnn         = 5,
  kmax           = 30,
  regularization = 0.5,
  seed           = 7341
)
