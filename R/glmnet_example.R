box::use(./cosmix)

fml <- effect_class ~
  1 +
  # pesticide_type +
  #   dt50 +
  #   henry +
  #   koc +
  #   log_kow +
  #   hydrology +
  # # exposure_type +
  # indoor_outdoor +
  # climate +
  # temperature +
  # sediment_type +
  # nutrient_add +
  # has_macrophytes +
  # volume_L +
  # cosm_type +
  # duration_day +
  # applications +
  # concentration_ug_L +
  # hc50 +
  # hu +
  # hu_log +
  # endpoint +
  #   effect_type +
  endpoint * exposure_type * pesticide_type * hu_log

X_train <- cosmix $ models $ glmnet $ create_model_matrix(fml, cosmix$data_train) |>
  cosmix $ models $ glmnet $ impute_na_columns ()
y_train <- cosmix $ data_train $ effect_class

mod <- cosmix $ models $ glmnet $ train(X = X_train, y = y_train)
plot(mod)

cosmix $ models $ glmnet $ accuracy (model = mod, newx = X_train, newy = y_train)
cosmix $ models $ glmnet $ confusion_matrix(model = mod, newx = X_train, newy = y_train)



X_test <- cosmix $ models $ glmnet $ create_model_matrix(fml, cosmix$data_test, template = X_train) |>
  cosmix $ models $ glmnet $ impute_na_columns(X_train = X_train)
y_test <- cosmix $ data_test $ effect_class

cosmix $ models $ glmnet $ accuracy (model = mod, newx = X_test, newy = y_test)
cosmix $ models $ glmnet $ confusion_matrix(model = mod, newx = X_test, newy = y_test)

importance <- cosmix $ models $ glmnet $ drop_one_importance(
  formula = fml, 
  data_train = cosmix $ data_train,
  data_test = cosmix $ data_test,
  y_train = y_train,
  y_test = y_test
  )
