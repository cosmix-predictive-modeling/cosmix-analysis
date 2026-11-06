# Número de observaciones por endpoint x tipo de pesticida
# Dataset conjunto: training + testing (ind)

source(here::here("R", "setup.R"))

endpoint_by_type <- ind |>
  count(endpoint, pesticide_type, name = "n_obs") |>
  complete(endpoint, pesticide_type, fill = list(n_obs = 0)) |>
  mutate(pesticide_type = factor(pesticide_type,
    levels = c("herbicide", "fungicide", "insecticide"))) |>
  pivot_wider(names_from = pesticide_type, values_from = n_obs) |>
  arrange(endpoint) |>
  mutate(Total = rowSums(across(where(is.numeric))))

endpoint_by_type

# Total por columna
col_totals <- endpoint_by_type |>
  summarise(across(-endpoint, sum)) |>
  mutate(endpoint = "Total")

endpoint_by_type_out <- bind_rows(endpoint_by_type, col_totals)

ft <- flextable::flextable(endpoint_by_type_out) |>
  flextable::set_header_labels(endpoint = "Endpoint") |>
  flextable::align(align = "center", part = "all", j = 2:5) |>
  flextable::bold(part = "header") |>
  flextable::bold(j = 1) |>
  flextable::autofit()

doc <- officer::read_docx() |>
  officer::body_add_par("Número de observaciones por endpoint y tipo de pesticida",
    style = "heading 1") |>
  officer::body_add_par("Dataset conjunto (training + testing).", style = "Normal") |>
  flextable::body_add_flextable(ft)

out_docx <- here::here("exports", "endpoint_by_pesticide_type.docx")
print(doc, target = out_docx)

out_csv <- here::here("exports", "endpoint_by_pesticide_type.csv")
readr::write_csv(endpoint_by_type_out, out_csv)

message("Escrito: ", out_docx, " y ", out_csv)
