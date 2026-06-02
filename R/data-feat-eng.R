make_preprocess_fn <- function(data_raw_train) {
  
  function(data_raw) {
    data_raw |>
      dplyr::mutate(toxic_units = concentration_ug_L / hc50)
  }
}

preprocess_fn <- make_preprocess_fn(data_raw_train)

data_train <- preprocess_fn(data_raw = data_raw_train)
data_test <- preprocess_fn(data_raw = data_raw_test)

