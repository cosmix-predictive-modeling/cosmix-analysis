source(here::here("R/import.R"))

### Number of train and test cases
(\(){
  dplyr::union(
    dplyr::mutate(data_raw_test, dataset = "test"),
    dplyr::mutate(data_raw_train, dataset = "train")
  ) |> 
    dplyr::summarize(
      n_cases = dplyr::n(),
      n_ref = dplyr::n_distinct(reference_id),
      n_ref_pest = dplyr::n_distinct(reference_id, pesticide),
      n_ref_pest_endp = dplyr::n_distinct(reference_id, pesticide, endpoint),
      n_ref_pest_endp_efftyp = dplyr::n_distinct(reference_id, pesticide, endpoint, effect_type),
      .by = dataset
    )
})()

### Number of distinct pesticides in train and test datasets
(\(){
  n_tot <- data_raw$pesticide |> unique() |> length()
  n_test <- data_raw_test$pesticide |> unique() |> length()
  n_train <- data_raw_train$pesticide |> unique() |> length()
  n_both <- n_test + n_train - n_tot
  
  dplyr::tibble(
    set = c("Total", "Train", "Test", "Test AND Train", "Test NOT Train"),
    n = c(n_tot, n_train, n_test, n_both, n_test - n_both)
  )
})()


