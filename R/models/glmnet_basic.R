box::use(../cosmix)

fml <- effect_class ~ effect_type * endpoint * pesticide_type * hu_log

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

# ── Binary evaluation (effect_class 1 and 2 collapsed to 1) ──────────────────

binarize <- function(x) ifelse(x == "0", "0", "1")

preds_test_bin <- predict(mod, newx = X_test, s = "lambda.min", type = "class") |>
  as.vector() |>
  binarize()
y_test_bin <- binarize(y_test)

mean(preds_test_bin == y_test_bin)
caret::confusionMatrix(factor(preds_test_bin), factor(y_test_bin), positive = "1")

# ── Evaluation by pesticide novelty ──────────────────────────────────────────

seen_idx   <- which(cosmix $ data_test $ pesticide %in% train_pesticides)
unseen_idx <- which(!cosmix $ data_test $ pesticide %in% train_pesticides)

# Pesticides seen during training
cosmix $ models $ glmnet $ accuracy(model = mod, newx = X_test[seen_idx, ],   newy = y_test[seen_idx])
cosmix $ models $ glmnet $ confusion_matrix(model = mod, newx = X_test[seen_idx, ],   newy = y_test[seen_idx])

# Pesticides not seen during training
cosmix $ models $ glmnet $ accuracy(model = mod, newx = X_test[unseen_idx, ], newy = y_test[unseen_idx])
cosmix $ models $ glmnet $ confusion_matrix(model = mod, newx = X_test[unseen_idx, ], newy = y_test[unseen_idx])
