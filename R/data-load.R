data_raw <- cosmix.data::cosmix_cases |>
  dplyr::select(-c(pesticide, pesticide_type)) |>  # Take this from next JOIN
  dplyr::inner_join(cosmix.data::cosmix_pesticides, by = "casrn")
