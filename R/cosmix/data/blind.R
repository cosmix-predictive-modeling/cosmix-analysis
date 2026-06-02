box::use(dplyr[mutate])

#' @export
blind <- function(data) {
  data |>
    mutate(
      effect_class     = sample(effect_class, replace = TRUE),
      effect_class_raw = effect_class
    )
}
