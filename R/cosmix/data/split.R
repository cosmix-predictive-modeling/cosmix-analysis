box::use(dplyr[summarise, n_distinct, arrange, filter, desc])

#' @export
split <- function(data, max_test_combinations = 830) {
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

  list(
    train = data |> filter(!(reference_id %in% test_refs)),
    test  = data |> filter(  reference_id %in% test_refs)
  )
}
