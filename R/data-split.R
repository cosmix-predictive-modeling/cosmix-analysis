test_refs <- data_raw |>
  dplyr::summarise(n_combinations = dplyr::n_distinct(pesticide, endpoint, effect_type),
                   .by = reference_id
                   ) |>
  dplyr::arrange(desc(n_combinations)) |>
  dplyr::filter(cumsum(n_combinations) <= 830) |>
  with(reference_id)

data_raw_train <- data_raw |>
  dplyr::filter(! (reference_id %in% test_refs) )

data_raw_test <- data_raw |>
  dplyr::filter(reference_id %in% test_refs)

# TODO: subsample test dataset, so that we have just one case per 
# (reference_id, pesticide, endpoint, effect_type)
