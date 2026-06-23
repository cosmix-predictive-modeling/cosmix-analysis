#' @export
import <- function() {
  box::use(
    cosmix.data[cosmix_cases], 
    dplyr[filter]
    )
  
  cosmix_cases |>
    filter(effect_type == "direct")
}
