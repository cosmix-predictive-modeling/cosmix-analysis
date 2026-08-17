# -------------------------------------------------------------------------
# Learned metric for kNN (multiclass) using mlpack:
#   - One-hot encode categoricals
#   - Scale numeric columns
#   - Learn metric: NCA (or LMNN)
#   - kNN in learned space
#   - Cross-validate hyperparameters
# -------------------------------------------------------------------------

source(here::here("sandbox/knn-mlpack-utils.R"))

library(dplyr)
library(rsample)
library(mlpack)

# --------------------------- 1) Pick outcome + predictors ----------------------

y_col <- "effect_class"

x_cols <- c(
  "endpoint",
  "effect_type",
  "pesticide",
  "pesticide_type",
  "pesticide_tmoa",

  "hu_log"

)

make_factors <- function(df, cols) {
  df |> mutate(across(all_of(cols), \(x) if (is.character(x)) factor(x) else x))
}

drop_cols <- function(df) {
  df |> select(all_of(c(y_col, x_cols))
               )
}

data_train <- cosmix$data_train
data_test <- cosmix$data_test

max_hu_log <- max(data_train$hu_log, na.rm = T)
min_hu_log <- min(data_train$hu_log, na.rm = T)

train_df <- data_train |> 
  drop_cols() |>
  make_factors(x_cols) |> 
  mutate(y = factor(.data[[y_col]])) |>
  mutate(hu_log = (hu_log - min_hu_log) / (max_hu_log - min_hu_log))

test_df  <- data_test |> 
  drop_cols() |>
  make_factors(x_cols) |> 
  mutate(y = factor(.data[[y_col]])) |>
  mutate(hu_log = (hu_log - min_hu_log) / (max_hu_log - min_hu_log))


# Ensure consistent factor levels across splits (important for one-hot)
# (Bind, re-factor, split back)
all_df <- bind_rows(
  train_df |> mutate(.split = "train"),
  test_df  |> mutate(.split = "test")
)

# Make sure factor levels are consistent globally
all_df <- all_df |>
  mutate(across(where(is.factor), \(x) factor(x, levels = levels(x))))

train_df <- all_df |> filter(.split == "train") |> select(-.split)
test_df  <- all_df |> filter(.split == "test")  |> select(-.split)


# Separate X and y
X_train_df <- train_df[, x_cols]
y_train <- train_df$y

X_test_df <- test_df[, x_cols]
y_test <- test_df$y


# Unite train/test/rare to ensure consistent factor levels for one-hot encoding, then split back.
X_all_df <- bind_rows(
  X_train_df |> mutate(.split = "train"),
  X_test_df  |> mutate(.split = "test")
)

X_all_ohe <- mlpack::preprocess_one_hot_encoding(
  input = X_all_df |> select(-.split),
  # If your mlpack version exposes "dimensions"/"encoding" outputs they come back here.
  verbose = FALSE
)$output

X_train_ohe <- X_all_ohe[X_all_df$.split == "train", , drop = FALSE]
X_test_ohe <- X_all_ohe[X_all_df$.split == "test", , drop = FALSE]


# Convert y to integer class labels for mlpack (1..C)
classes <- levels(y_train)
y_to_int <- function(y) as.integer(factor(y, levels = classes))
int_to_y <- function(i) factor(classes[i], levels = classes)

y_train_i <- y_to_int(y_train)
y_test_i  <- y_to_int(y_test)

# mlpack matrices: features x points
X_train <- X_train_ohe #as.matrix(X_train_sc)
X_test  <- X_test_ohe #as.matrix(X_test_sc)


# -------------------------- 4) Metric learning + CV ----------------------------
# Two options:
#  - NCA (learns scaling/transform; doesn't require k)  :contentReference[oaicite:2]{index=2}
#  - LMNN (requires k + regularization)                :contentReference[oaicite:3]{index=3}

# Important: ensure folds can retrieve indices reliably
train_df_id <- make_row_id(train_df)

set.seed(1)
folds <- vfold_cv(train_df_id, v = 5, strata = y)

# LMNN tuning

# Aprox 10 min for full dataset
lmnn_model_1 <- mlpack::lmnn(
  input = X_train,
  labels = y_train_i |> as.matrix(ncol = 1),
  k = 1,
  regularization = 0.5,
  batch_size = 50,
  center = FALSE,
  distance = NA,
  linear_scan = FALSE,
  max_iterations = 100000,
  normalize = FALSE,
  optimizer = "amsgrad",
  passes = NA,
  print_accuracy = FALSE,
  rank = NA,
  seed = NA,
  step_size = 0.01, # Default 0.01
  tolerance = 1e-7, # Default 1e-7,
  update_interval = NA
  )
  
# Handmade KNN, for some reason not working (probably broken helpers...)
nn <- mlpack::knn(reference = lmnn_model_1$transformed_data, k = 5)
pred_i <- knn_predict_from_neighbors(nn$neighbors, y_train)
acc(pred_i, y_train)

kknn_df_train <- as_tibble(lmnn_model_1$transformed_data) |> 
  mutate(y = y_train)
kknn_df_test <- as_tibble(X_test %*% lmnn_model_1$output) |> 
  mutate(y = y_test)

kknn::train.kknn(
  formula = y ~ .,
  data = kknn_df_train,
  kmax = 30,
  kernel = "triangular",
  scale = T
) -> kknn_cv

kknn_cv

kknn::kknn(
  formula = y ~ .,
  train = kknn_df_train,
  test = kknn_df_train,
  k = 2,
  kernel = "triangular",
  scale = T
) -> kknn_train
acc(fitted(kknn_train), y_train)

kknn::kknn(
  formula = y ~ .,
  train = kknn_df_train,
  test = kknn_df_test,
  kernel = "triangular",
  k = 2,
  scale = T
) -> kknn_test
acc(fitted(kknn_test), y_test)


kknn_bare_df_train <- as_tibble(X_train) |> 
  mutate(y = y_train)
kknn_bare_df_test <- as_tibble(X_test) |> 
  mutate(y = y_test)

kknn::train.kknn(
  formula = y ~ .,
  data = kknn_bare_df_train,
  kmax = 30, 
  kernel = "triangular"
) -> kknn_bare_cv
kknn_bare_cv

kknn::kknn(
  formula = y ~ .,
  train = kknn_bare_df_train,
  test = kknn_bare_df_train,
  k = 2,
  kernel = "triangular"
) -> kknn_bare_train
acc(fitted(kknn_bare_train), y_train)

kknn::kknn(
  formula = y ~ .,
  train = kknn_bare_df_train,
  test = kknn_bare_df_test,
  kernel = "triangular",
  k = 2
) -> kknn_bare_test
acc(fitted(kknn_bare_test), y_test)

