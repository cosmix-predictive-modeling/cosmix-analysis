box::use(cosmix.data[cosmix_cases], dplyr[filter])

#' @export
import <- function() {
  cosmix_cases |>
    filter(effect_type == "direct")
}
