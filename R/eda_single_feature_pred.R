library(dplyr)

base_df <- cosmix$data_train |>
  mutate(effect_class = effect_class != 0) |>
  rename(y = effect_class)


retained <- character()

# AIC test for numeric features
compute_univariate_associations <- function(df) {
  df |>
    tidyr::pivot_longer(-y, names_to = "feature", values_to = "x") |>
    group_by(feature) |>
    summarize(glm = list(glm(y ~ x, family = "binomial"))) |>
    mutate(delta_aic = sapply(glm, function(x){
      aic <- x$deviance + 4
      aic_null <- x$null.deviance + 2
      aic - aic_null
    })) 
}

univariate_associations_df <- 
  union(
    base_df |> 
      select(y, where(is.numeric)) |>
      compute_univariate_associations(),
    base_df |> 
      select(y, !where(is.numeric)) |> 
      mutate(across(-y, as.character)) |>
      compute_univariate_associations()
  )
  
retained_univariate <- univariate_associations_df |>
  filter(delta_aic < -1) |>
  with(feature)
filtered_univariate <- univariate_associations_df |>
  filter(delta_aic > -1) |>
  with(feature)

retained <- c(retained, retained_univariate)

