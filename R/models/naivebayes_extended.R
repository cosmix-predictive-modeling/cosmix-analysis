fml <- effect_class ~ 
  endpoint + 
  pesticide_type + 
  hu_log + 
  pesticide_tmoa + 
  pesticide_molecule_group +
  pesticide + 
  dt50 + 
  henry +
  koc +
  log_kow +
  applications + 
  duration_perpest +
  sediment_type +
  exposure_type

# ── Pesticide-aware CV folds ──────────────────────────────────────────────────
foldid <- cosmix $ make_pesticide_folds(cosmix $ data_train)

# Train: Naive Bayes with filter-ranked feature selection and CV size tuning.
mod <- cosmix $ models $ naivebayes $ train(
  formula = fml,
  data    = cosmix $ data_train,
  sizes   = c(1, 2, 3, 4, 5, 6, 7, 8),
  foldid  = foldid,
  metric  = "Accuracy",
  seed    = 4819
)

print(mod)
print(mod$cv_accuracy)


cosmix $ models $ naivebayes $ accuracy(model = mod, newdata = cosmix $ data_train, newy = cosmix $ data_train $ effect_class)
cosmix $ models $ naivebayes $ accuracy(model = mod, newdata = cosmix $ data_test,  newy = cosmix $ data_test  $ effect_class)

cosmix $ models $ naivebayes $ confusion_matrix(model = mod, newdata = cosmix $ data_test, newy = cosmix $ data_test $ effect_class, binarize = TRUE)
cosmix $ models $ naivebayes $ cross_entropy(model = mod, newdata = cosmix $ data_test, newy = cosmix $ data_test $ effect_class)

cosmix $ models $ naivebayes $ variable_importance(mod)
