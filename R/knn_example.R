box::use(R/cosmix)

fml <- effect_class ~
  1 +
  
  endpoint +
  effect_type +
  hu_log +
  pesticide_type +

  pesticide_tmoa +
  pesticide_molecule_group +
  pesticide +
  exposure_type +

  temperature +
  duration_day +
  climate +
  cosm_type +
  sediment_type +
  nutrient_add +
  has_macrophytes

X_train <- cosmix$models$knn$create_model_matrix(fml, cosmix$data_train) |>
  cosmix$models$knn$impute_na_columns()

X_test <- cosmix$models$knn$create_model_matrix(
  fml,
  cosmix$data_test,
  template = X_train
) |>
  cosmix$models$knn$impute_na_columns(X_train = X_train)

y_train <- cosmix$data_train$effect_class
y_test  <- cosmix$data_test$effect_class


# -------------------------------------------------------------------------
# Fit alternative kNN models
# -------------------------------------------------------------------------

mods <- list()

# 1. LMNN + weighted kNN (Approx 1h45m!)
mods$lmnn_weighted <- cosmix$models$knn$train(
  X              = X_train,
  y              = y_train,
  metric         = "lmnn",
  weighted       = TRUE,
  k_lmnn         = 5,
  kmax           = 30,
  regularization = 0.5,
  kernel         = "triangular",
  seed           = 7341
)

 # 2. LMNN + unweighted kNN
mods$lmnn_unweighted <- cosmix$models$knn$train(
  X              = X_train,
  y              = y_train,
  metric         = "lmnn",
  weighted       = FALSE,
  k_lmnn         = 5,
  kmax           = 30,
  regularization = 0.5,
  seed           = 7341
)

# 3. NCA + weighted kNN
mods$nca_weighted <- cosmix$models$knn$train(
  X              = X_train,
  y              = y_train,
  metric         = "nca",
  weighted       = TRUE,
  kmax           = 30,
  kernel         = "triangular",
  seed           = 7341
)

# 4. NCA + unweighted kNN
mods$nca_unweighted <- cosmix$models$knn$train(
  X              = X_train,
  y              = y_train,
  metric         = "nca",
  weighted       = FALSE,
  kmax           = 30,
  seed           = 7341
)

# 5. Standardized kNN + weighted
mods$standardized_weighted <- cosmix$models$knn$train(
  X        = X_train,
  y        = y_train,
  metric   = "standardize",
  weighted = TRUE,
  kmax     = 30,
  kernel   = "triangular",
  seed     = 7341
)

# 6. Standardized kNN + unweighted
mods$standardized_unweighted <- cosmix$models$knn$train(
  X        = X_train,
  y        = y_train,
  metric   = "standardize",
  weighted = FALSE,
  kmax     = 30,
  seed     = 7341
)

# -------------------------------------------------------------------------
# Compare performance
# -------------------------------------------------------------------------

results <- data.frame(
  model = names(mods),
  metric = vapply(mods, `[[`, character(1), "metric"),
  weighted = vapply(mods, `[[`, logical(1), "weighted"),
  k_nn = vapply(mods, `[[`, integer(1), "k_nn"),
  train_accuracy = vapply(
    mods,
    \(m) cosmix$models$knn$accuracy(m, X_train, y_train),
    numeric(1)
  ),
  test_accuracy = vapply(
    mods,
    \(m) cosmix$models$knn$accuracy(m, X_test, y_test),
    numeric(1)
  )
)

results


# -------------------------------------------------------------------------
# Inspect individual models
# -------------------------------------------------------------------------

mods$lmnn_weighted$kknn_cv
mods$lmnn_weighted$k_nn

cosmix$models$knn$confusion_matrix(
  model = mods$lmnn_weighted,
  newx  = X_test,
  newy  = y_test
)

# Example: confusion matrix for the best test-accuracy model
best_name <- results$model[which.max(results$test_accuracy)]

cosmix$models$knn$confusion_matrix(
  model = mods[[best_name]],
  newx  = X_test,
  newy  = y_test
)



# # Drop-one importance (expensive: one LMNN refit per term)
# importance <- cosmix $ models $ knn $ drop_one_importance(
#   formula        = fml,
#   data_train     = cosmix $ data_train,
#   data_test      = cosmix $ data_test,
#   y_train        = y_train,
#   y_test         = y_test,
#   k_lmnn         = 5,
#   kmax           = 30,
#   regularization = 0.5,
#   seed           = 7341
# )
