# Use a simple generative model to generate synthetic data.

data_raw <- data_raw |>
  dplyr::mutate(effect_class = sample(effect_class, replace = TRUE),
                effect_class_raw = effect_class
                )
