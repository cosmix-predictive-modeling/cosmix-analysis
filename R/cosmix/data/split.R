box::use(
  dplyr[summarise, n_distinct, arrange, filter, desc, slice_sample],
  withr[with_seed]
  )

#' @export
split <- function(data, max_test_combinations = 250, seed = 840) {
  
  test_refs <- data |>
    summarise(
      n_combinations = n_distinct(pesticide, endpoint),
      .by = reference_id
    ) |>
    arrange(desc(n_combinations)) |>
    filter(cumsum(n_combinations) <= max_test_combinations) |>
    with(reference_id)
  
  train <- data |> filter(!(reference_id %in% test_refs))
  test_all <- data |> filter(  reference_id %in% test_refs)
  
  # Subsample test dataset so that we have just one case per
  # (reference_id, pesticide, endpoint)
  with_seed(seed, {
    test <- test_all |>
      slice_sample(by = c(reference_id, pesticide, endpoint), n = 1)
  })
  
  list(
    train = train,
    test  = test,
    test_all = test_all 
  )
}
