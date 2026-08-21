box::use(
  dplyr[mutate, select, filter, bind_rows, across, all_of, where, slice_sample],
  mlpack[preprocess_one_hot_encoding]
)

x_cols <- c("endpoint", "hu_log", "pesticide_type")

y_col  <- "effect_class"

make_factors <- function(df, cols) {
  df |> mutate(across(all_of(cols), \(x) if (is.character(x)) factor(x) else x))
}

train_df <- cosmix$data_train |>
  filter(
      concentration_ug_L == min(concentration_ug_L) |
      concentration_ug_L == max(concentration_ug_L),
      .by = c(pesticide, endpoint)
    ) |>
  select(all_of(c(y_col, x_cols))) |>
  make_factors(x_cols)
  # subsample as in the test case


test_df <- cosmix$data_test |>
  select(all_of(c(y_col, x_cols))) |>
  make_factors(x_cols)

# Ensure consistent factor levels across splits before OHE
all_df <- bind_rows(
  train_df |> mutate(.split = "train"),
  test_df  |> mutate(.split = "test")
) |>
  mutate(across(where(is.factor), \(x) factor(x, levels = levels(x))))

train_df <- all_df |> filter(.split == "train") |> select(-.split)
test_df  <- all_df |> filter(.split == "test")  |> select(-.split)

y_train <- factor(train_df[[y_col]])
y_test  <- factor(test_df[[y_col]])

X_train_df <- train_df |> select(all_of(x_cols))
X_test_df  <- test_df  |> select(all_of(x_cols))

# Impute NAs then z-score numeric columns (only hu_log) using training
# statistics. OHE-encoded categoricals are left on their natural 0 / 1 scale.
num_cols    <- names(X_train_df)[vapply(X_train_df, is.numeric, logical(1))]
train_means <- vapply(X_train_df[num_cols], mean, numeric(1), na.rm = TRUE)
train_sds   <- vapply(X_train_df[num_cols], sd,   numeric(1), na.rm = TRUE)
train_sds[is.na(train_sds) | train_sds == 0] <- 1

for (col in num_cols) {
  X_train_df[[col]][is.na(X_train_df[[col]])] <- train_means[[col]]
  X_test_df[[col]][is.na(X_test_df[[col]])]   <- train_means[[col]]

  X_train_df[[col]] <- (X_train_df[[col]] - train_means[[col]]) / train_sds[[col]]
  X_test_df[[col]]  <- (X_test_df[[col]]  - train_means[[col]]) / train_sds[[col]]
}

# Bind all splits so OHE produces an identical column layout for both
X_all_df <- bind_rows(
  X_train_df |> mutate(.split = "train"),
  X_test_df  |> mutate(.split = "test")
)

X_all_ohe <- preprocess_one_hot_encoding(
  input   = X_all_df |> select(-.split),
  verbose = FALSE
)$output

X_train <- X_all_ohe[X_all_df$.split == "train", , drop = FALSE]
X_test  <- X_all_ohe[X_all_df$.split == "test",  , drop = FALSE]


# -------------------------------------------------------------------------
# Fit alternative kNN models
# -------------------------------------------------------------------------

mods <- list()

# 1. LMNN + weighted kNN (Approx 5m!)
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

# # 3. NCA + weighted kNN
# mods$nca_weighted <- cosmix$models$knn$train(
#   X              = X_train,
#   y              = y_train,
#   metric         = "nca",
#   weighted       = TRUE,
#   kmax           = 30,
#   kernel         = "triangular",
#   seed           = 7341
# )

# # 4. NCA + unweighted kNN
# mods$nca_unweighted <- cosmix$models$knn$train(
#   X              = X_train,
#   y              = y_train,
#   metric         = "nca",
#   weighted       = FALSE,
#   kmax           = 30,
#   seed           = 7341
# )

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
  )
  ,test_accuracy = vapply(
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

cosmix$models$knn$confusion_matrix(
  model = mods$lmnn_weighted,
  newx  = X_test,
  newy  = y_test,
  binarize = TRUE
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
