#' @export
preprocess <- function(data) {
  box::use(
    dplyr[mutate, transmute, select, case_when, coalesce],
    stats[pnorm]
  )

  data |>
    mutate(
      hc50            = coalesce(hc50_acute, hc50_chronic, hc50_perpest),
      hu              = concentration_ug_L / hc50,
      hu_log          = log(hu),
      paf_acute       = pnorm(log10(concentration_ug_L / 1e3), 
                              mean = mu_log10_mg_L_acute, 
                              sd = sd_log10_acute
                            ),
      pesticide_koc = ifelse(pesticide == "malathion", 217, pesticide_koc),  # Temp fix!
      pesticide_koc = ifelse(pesticide_koc == 0, NA, pesticide_koc)
    ) |>
    transmute(
      pesticide, 
      pesticide_tmoa, 
      pesticide_tmoa_group, 
      pesticide_type,
      pesticide_log_henry = log(pesticide_henry),
      pesticide_log_koc = log(pesticide_koc),
      pesticide_log_kow,

      endpoint,
      endpoint_group,

      effect_type,

      paf_acute,

      log_dt50 = log(dt50),
      n_applications = as.factor(n_applications),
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