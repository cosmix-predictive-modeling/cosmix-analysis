box::use(./R/cosmix)

fml <- effect_class ~
  1 +
  effect_type +
  pesticide +
  pesticide_type +
  molecule_group +
  tmoa +
  concentration_ug_L +
  hu +
  hu_log +
  exposition_type +
  dt50 +
  hc50 +
  henry +
  koc +
  temperature +
  endpoint +
  effect_type +
  endpoint * effect_type * tmoa * hu_log +
  exposition_type * hu_log


X_train <- cosmix $ models $ glmnet $ create_model_matrix(fml, cosmix$data_train) |>
  cosmix $ models $ glmnet $ impute_na_columns ()
X_test <- cosmix $ models $ glmnet $ create_model_matrix(fml, cosmix$data_test, template = X_train) |>
  cosmix $ models $ glmnet $ impute_na_columns(X_train = X_train)
y_train <- cosmix $ data_train $ effect_class
y_test <- cosmix $ data_test $ effect_class

mod <- cosmix $ models $ glmnet $ train(X = X_train, y = y_train)
plot(mod)

cosmix $ models $ glmnet $ accuracy (model = mod, newx = X_train, newy = y_train)
cosmix $ models $ glmnet $ accuracy (model = mod, newx = X_test, newy = y_test)
cosmix $ models $ glmnet $confusion_matrix(model = mod, newx = X_test, newy = y_test)

importance <- cosmix $ models $ glmnet $ drop_one_importance(
  formula = fml, 
  data_train = cosmix $ data_train,
  data_test = cosmix $ data_test,
  y_train = y_train,
  y_test = y_test
  )
