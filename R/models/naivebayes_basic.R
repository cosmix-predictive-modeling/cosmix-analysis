fml <- effect_class ~ 
  endpoint + 
  pesticide_type + 
  hu_log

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
cosmix $ models $ naivebayes $ confusion_matrix(model = mod, newdata = cosmix $ data_test, newy = cosmix $ data_test $ effect_class)


# Binarized
cosmix $ models $ naivebayes $ accuracy(model = mod, newdata = cosmix $ data_train, newy = cosmix $ data_train $ effect_class, binarize = TRUE)
cosmix $ models $ naivebayes $ accuracy(model = mod, newdata = cosmix $ data_test,  newy = cosmix $ data_test  $ effect_class, binarize = TRUE)
cosmix $ models $ naivebayes $ confusion_matrix(model = mod, newdata = cosmix $ data_test, newy = cosmix $ data_test $ effect_class, binarize = TRUE)


# Seen subset
cosmix $ models $ naivebayes $ accuracy(model = mod, newdata = cosmix $ data_test, newy = cosmix $ data_test $ effect_class, binarize = TRUE, subset = cosmix$test_seen_idx)
cosmix $ models $ naivebayes $ confusion_matrix(model = mod, newdata = cosmix $ data_test, newy = cosmix $ data_test $ effect_class, binarize = TRUE, subset = cosmix$test_seen_idx)

# Unseen subset - N too low to be useful...
cosmix $ models $ naivebayes $ accuracy(model = mod, newdata = cosmix $ data_test, newy = cosmix $ data_test $ effect_class, binarize = TRUE, subset = cosmix$test_unseen_idx)
cosmix $ models $ naivebayes $ confusion_matrix(model = mod, newdata = cosmix $ data_test, newy = cosmix $ data_test $ effect_class, binarize = TRUE, subset = cosmix$test_unseen_idx)


cosmix $ models $ naivebayes $ variable_importance(mod)
