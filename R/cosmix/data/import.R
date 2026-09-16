box::use(cosmix.data[cosmix_cases], dplyr[filter])

#' @export
import <- function() {
  cosmix_cases |>
    filter(effect_type == "direct") |>
    filter(endpoint %notin% c("community_metabolism", 
                              "macroinvertebrates_comm",
                              "zooplankton_comm", 
                              "phytoplankton_comm")
          )
}
