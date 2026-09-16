#' @export
preprocess <- function(data) {
  box::use(dplyr[mutate, select, case_when, coalesce])

  data |>
    mutate(
      hc50_ssdbuilder = case_when(
        pesticide_type == "herbicide" ~ pmin(hc50_chronic_ec50, hc50_chronic_ec10_noec, na.rm = TRUE),
        TRUE ~ coalesce(hc50_acute, hc50_chronic)
        ),
      hc50_ssdbuilder = ifelse(is.infinite(hc50_ssdbuilder), NA, hc50_ssdbuilder),
      
      hc50   = coalesce(hc50_ssdbuilder, hc50_perpest),
      
      hu     = concentration_ug_L / hc50,
      hu_log = log(hu)
    ) |>
    select(
      pesticide, 
      pesticide_tmoa, 
      pesticide_tmoa_group, 
      pesticide_type,
      pesticide_henry,
      pesticide_koc,
      pesticide_log_kow,

      endpoint,
      endpoint_group,

      hu_log,

      dt50,
      n_applications,
      hydrology,
      exposure_type,
      climate,
      sediment,

      effect_class
    ) |>
    mutate(
      across(where(is.numeric), \(x) (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE)))
    )
}