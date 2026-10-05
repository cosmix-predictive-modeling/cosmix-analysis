box::use(cosmix.data[cosmix_cases], dplyr[filter])

#' @export
import_indirect <- function() {
  cosmix_cases |>
    filter(effect_type == "indirect")  |>
    filter(endpoint %notin% c("community_metabolism", 
                              "macroinvertebrates_comm",
                              "zooplankton_comm", 
                              "phytoplankton_comm")
          )
}
