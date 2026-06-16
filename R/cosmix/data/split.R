box::use(
  dplyr[summarise, n_distinct, arrange, filter, desc, slice_sample],
  withr[with_seed]
  )

#' @export
split <- function(data, max_test_combinations = 830, seed = 840) {
  with_seed(seed, {
  
    test_refs <- data |>
      summarise(
        n_combinations = n_distinct(pesticide, endpoint, effect_type),
        .by = reference_id
      ) |>
      arrange(desc(n_combinations)) |>
      filter(cumsum(n_combinations) <= max_test_combinations) |>
      with(reference_id)
    
    # TODO: subsample test dataset so that we have just one case per
    # (reference_id, pesticide, endpoint, effect_type)
    train <- data |> filter(!(reference_id %in% test_refs))
    test <- data |> filter(  reference_id %in% test_refs) |>
      slice_sample(by = c(reference_id, pesticide, endpoint, effect_type), n = 1)
    
    list(
      train = train,
      test  = test
    )
    
  })
}
