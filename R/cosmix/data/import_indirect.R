box::use(cosmix.data[cosmix_cases], dplyr[filter])

# Indirect effects: only the effect_type filter is applied; the endpoint
# exclusion used for direct effects does NOT apply here.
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
