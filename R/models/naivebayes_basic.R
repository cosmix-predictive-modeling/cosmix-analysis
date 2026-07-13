box::use(R/cosmix)

fml <- effect_class ~ effect_type * endpoint * pesticide_type * hu_log


X_train <- cosmix $ models $ naivebayes $ create_model_matrix(fml, cosmix$data_train) |>
  cosmix $ models $ naivebayes $ impute_na_columns()
X_test  <- cosmix $ models $ naivebayes $ create_model_matrix(fml, cosmix$data_test, template = X_train) |>
  cosmix $ models $ naivebayes $ impute_na_columns(X_train = X_train)
y_train <- cosmix $ data_train $ effect_class
y_test  <- cosmix $ data_test  $ effect_class

# ── Pesticide-aware CV folds ──────────────────────────────────────────────────
# Converted to caret's index / indexOut format for rfeControl().
foldid <- cosmix $ make_pesticide_folds(cosmix $ data_train)

# Train: Naive Bayes with RFE to select the optimal feature subset.
mod <- cosmix $ models $ naivebayes $ train(
  X      = X_train,
  y      = y_train,
  sizes  = c(2, 4, 6, 8),
  foldid = foldid,
  metric = "Accuracy",
  seed   = 4819
)

print(mod$rfe_profile)


cosmix $ models $ naivebayes $ accuracy(model = mod, newx = X_train, newy = y_train)
cosmix $ models $ naivebayes $ accuracy(model = mod, newx = X_test,  newy = y_test)
cosmix $ models $ naivebayes $ confusion_matrix(model = mod, newx = X_test, newy = y_test)

cosmix $ models $ naivebayes $ variable_importance(mod)
