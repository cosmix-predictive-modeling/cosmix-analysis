box::use(
  ./import[import],
  ./split[split],
  ./feature_engineering[preprocess, compute_scale_params],
  ./folds[make_pesticide_folds],
  ./permutation[permute_feature]
)

data_raw   <- import()
data_split <- split(data_raw)

#' @export
data_train_raw <- data_split$train

# Scaling parameters come from the training split only
scale_params <- compute_scale_params(data_split$train)

#' @export
data_train <- preprocess(data_split$train, scale_params)

#' @export
data_test_sub <- preprocess(data_split$test_sub, scale_params)

#' @export
data_test <- preprocess(data_split$test, scale_params)

#' @export
test_seen_idx   <- which( data_test$pesticide %in% data_train$pesticide)

#' @export
test_unseen_idx <- which(!data_test$pesticide %in% data_train$pesticide)

#' @export
make_pesticide_folds <- make_pesticide_folds

#' @export
permute_feature <- permute_feature
