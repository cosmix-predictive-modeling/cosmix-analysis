box::use(dplyr[mutate])

#' @export
make_preprocess_fn <- function(data_train) {
  function(data) {
    data |>
      mutate(
        hu = concentration_ug_L / hc50,
        hu_log = log(hu)
        )
  }
}
