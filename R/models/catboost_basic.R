y_col <- "effect_class"

x_cols <- c(
  "endpoint", 
  "pesticide_type", 
  "hu_log" 
  # ,"pesticide_tmoa", 
  # "pesticide_molecule_group",
  # "pesticide",  
  # "dt50", 
  # "henry",
  # "koc",
  # "log_kow",
  # "applications", 
  # "duration_perpest",
  # "sediment_type",
  # "exposure_type"
)

scale_cols <- c("hu_log")

# --------------------------- 1) Data preparation ----------------------

scale_params <- cosmix $ models $ catboost $ compute_scale_params(cosmix$data_train, scale_cols)

train_df <- cosmix $ models $ catboost $ prepare_data(
  df           = cosmix$data_train,
  y_col        = y_col,
  x_cols       = x_cols,
  scale_params = scale_params,
  scale_cols   = scale_cols
)

factor_levels <- cosmix $ models $ catboost $ get_factor_levels(train_df, x_cols)

test_df <- cosmix $ models $ catboost $ prepare_data(
  df            = cosmix$data_test,
  y_col         = y_col,
  x_cols        = x_cols,
  scale_params  = scale_params,
  scale_cols    = scale_cols,
  factor_levels = factor_levels
)

X_train_df <- train_df[, x_cols]
y_train    <- train_df$y

X_test_df  <- test_df[, x_cols]
y_test     <- test_df$y

# --------------------------- 2) Pools ----------------------

# CatBoost categorical feature indices (0-based); commented out as in the sandbox
# cat_features <- which(sapply(X_train_df, is.factor)) - 1L

train_pool <- cosmix $ models $ catboost $ make_pool(X_train_df, y_train)
test_pool  <- cosmix $ models $ catboost $ make_pool(X_test_df,  y_test)

# --------------------------- 3) Class weights (computed, not applied) ----------------------

cw <- cosmix $ models $ catboost $ compute_class_weights(y_train)

# --------------------------- 4) Train ----------------------

# mod <- cosmix $ models $ catboost $ train(
#   train_pool = train_pool,
#   test_pool  = NULL
# )
mod <- catboost::catboost.load_model("exports/catboost_basic")

# --------------------------- 5) Predict + confusion matrices ----------------------

cosmix $ models $ catboost $ confusion_matrix(mod, test_pool, y_test)
cosmix $ models $ catboost $ accuracy(mod, test_pool, y_test)


cosmix $ models $ catboost $ confusion_matrix(mod, test_pool, y_test, binarize = TRUE)
cosmix $ models $ catboost $ accuracy(mod, test_pool, y_test, binarize = TRUE)

cosmix $ models $ catboost $ precision_recall(
  cosmix $ models $ catboost $ confusion_matrix(mod, test_pool, y_test, binarize = TRUE)$table
)

# Export model output to RDS
# catboost::catboost.save_model(mod, "exports/catboost_basic")
