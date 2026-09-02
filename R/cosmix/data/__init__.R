box::use(
  ./import[import],
  ./split[split],
  ./feature_engineering[make_preprocess_fn],
  ./folds[make_pesticide_folds]
)

data_raw   <- import()
# data_raw   <- blind(data_raw)
data_split <- split(data_raw)

preprocess <- make_preprocess_fn(data_split$train, screen = TRUE)

#' @export
data_train <- preprocess(data_split$train)

#' @export
data_test_sub <- preprocess(data_split$test_sub)

#' @export
data_test <- preprocess(data_split$test)

#' @export
test_seen_idx   <- which( data_test$pesticide %in% data_train$pesticide)

#' @export
test_unseen_idx <- which(!data_test$pesticide %in% data_train$pesticide)

#' @export
make_pesticide_folds <- make_pesticide_folds
