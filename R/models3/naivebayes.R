fml <- effect_class ~ .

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

cosmix $ models $ naivebayes $ confusion_matrix(model = mod, newdata = cosmix $ data_test, newy = cosmix $ data_test $ effect_class, binarize = TRUE)
cosmix $ models $ naivebayes $ cross_entropy(model = mod, newdata = cosmix $ data_test, newy = cosmix $ data_test $ effect_class) / log(2)


# Pesticides seen during training
cosmix$models$naivebayes$accuracy(model = mod, newdata = cosmix $ data_test, newy = cosmix $ data_test $ effect_class, subset = cosmix$test_seen_idx, binarize = TRUE)

# Pesticides not seen during training
cosmix$models$naivebayes$accuracy(model = mod, newdata = cosmix $ data_test, newy = cosmix $ data_test $ effect_class, subset = cosmix$test_unseen_idx, binarize = TRUE)

# Direct effects
cosmix$models$naivebayes$accuracy(model = mod, newdata = cosmix $ data_test, newy = cosmix $ data_test $ effect_class, subset = cosmix$data_test$effect_type == "direct", binarize = TRUE)

# Indirect effects
cosmix$models$naivebayes$accuracy(model = mod, newdata = cosmix $ data_test, newy = cosmix $ data_test $ effect_class, subset = cosmix$data_test$effect_type == "indirect", binarize = TRUE)



cosmix $ models $ naivebayes $ variable_importance(mod)


# ── Where do "slight effect" cases go? ───────────────────────────────────────
# For the training cases labelled 1 (slight effect), predict with the final
# model and tabulate how often the predicted class is 0 (no effect) or
# 2 (direct effect).

slight_idx <- which(cosmix $ data_train $ effect_class == "1")
pred_label <- cosmix $ models $ naivebayes $ predict_nb(mod, cosmix $ data_train[slight_idx, ])

table(true = cosmix $ data_train $ effect_class[slight_idx], predicted = pred_label)

# Exclude self-predictions (class 1) to see the split between 0 and 2
mis <- pred_label != "1"
table(pred_label[mis])
prop.table(table(pred_label[mis]))
