box::use(
  dplyr[summarise, n_distinct, n, arrange, filter, desc, slice_sample],
  withr[with_seed],
  stats[rnorm]
  )

#' Keep only the rows with the minimum and maximum tested concentration
#' for each (reference_id, pesticide, endpoint) combination.
keep_min_max_concentration <- function(data) {
  data |>
    filter(
      concentration_ug_L == min(concentration_ug_L) |
        concentration_ug_L == max(concentration_ug_L),
      .by = c(reference_id, pesticide, endpoint)
    )
}

#' @export
split <- function(data, max_test_combinations = 250, seed = 840) {
  with_seed(seed, {
  
    test_refs <- data |>
      summarise(
        n_combinations = n_distinct(pesticide, endpoint),
        .by = reference_id
      ) |>
      #arrange(desc(n_combinations)) |>
      arrange(rnorm(n())) |>
      filter(cumsum(n_combinations) <= max_test_combinations) |>
      with(reference_id)
    
    train <- data |> 
      filter(!(reference_id %in% test_refs)) |> 
      # keep_min_max_concentration() |>
      identity()
    
    test_all <- data |> filter(  reference_id %in% test_refs)
    
    # Subsample test dataset so that we have just one case per
    # (reference_id, pesticide, endpoint)
  
    test_sub <- test_all |>
      slice_sample(by = c(reference_id, pesticide, endpoint), n = 1)
  
    
    list(
      train = train,
      test  = test_all,
      test_sub = test_sub 
    )
  
  })
}
