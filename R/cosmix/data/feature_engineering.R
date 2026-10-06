#' @export
preprocess <- function(data) {
  box::use(
    dplyr[mutate, select, case_when, coalesce],
    stats[pnorm]
  )

  data |>
    mutate(
      hc50            = coalesce(hc50_acute, hc50_chronic, hc50_perpest),
      hu              = concentration_ug_L / hc50,
      hu_log          = log(hu),
      paf_acute       = pnorm(log10(concentration_ug_L / 1e3), 
                              mean = mu_log10_mg_L_acute, 
                              sd = sd_log10_acute)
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

      effect_type,

      hu_log,
      paf_acute,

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