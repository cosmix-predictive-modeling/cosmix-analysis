box::use(
  ../data/import_indirect[import_indirect],
  ../data/split[split],
  ../data/feature_engineering[preprocess],
  ../data/folds[make_pesticide_folds]
)

data_raw   <- import_indirect()
data_split <- split(data_raw)

#' @export
data_train_indirect <- preprocess(data_split$train)

#' @export
data_test_sub_indirect <- preprocess(data_split$test_sub)

#' @export
data_test_indirect <- preprocess(data_split$test)

#' @export
test_seen_idx_indirect   <- which( data_test_indirect$pesticide %in% data_train_indirect$pesticide)

#' @export
test_unseen_idx_indirect <- which(!data_test_indirect$pesticide %in% data_train_indirect$pesticide)

#' @export
make_pesticide_folds_indirect <- make_pesticide_folds
