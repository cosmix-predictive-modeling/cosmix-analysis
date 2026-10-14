transform_features <- function(data) {
  box::use(
    dplyr[mutate, transmute, coalesce],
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
    )
}


#' Compute min-max scaling parameters from (raw) reference data.
#'
#' Should be called on the training split only, so that test data never
#' influences the transformation.
#'
#' @param data Raw data (same format as passed to [preprocess()]).
#'
#' @return A named list; one `c(min = , max = )` vector per numeric feature.
#'
#' @export
compute_scale_params <- function(data) {
  features <- transform_features(data)
  num_cols <- names(features)[vapply(features, is.numeric, logical(1))]
  lapply(
    stats::setNames(num_cols, num_cols),
    \(col) c(
      min = min(features[[col]], na.rm = TRUE),
      max = max(features[[col]], na.rm = TRUE)
    )
  )
}


#' Feature engineering followed by min-max scaling.
#'
#' @param data Raw data.
#' @param scale_params Output of [compute_scale_params()] computed on the
#'   training split. Test data scaled this way may fall outside [0, 1].
#'
#' @export
preprocess <- function(data, scale_params) {
  features <- transform_features(data)
  for (col in names(scale_params)) {
    p <- scale_params[[col]]
    features[[col]] <- (features[[col]] - p[["min"]]) / (p[["max"]] - p[["min"]])
  }
  features
}
