box::use(dplyr[mutate])

#' @export
make_preprocess_fn <- function(data_train) {
  function(data) {
    data |>
      mutate(toxic_units = concentration_ug_L / hc50)
  }
}
