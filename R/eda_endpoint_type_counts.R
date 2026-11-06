# Counts of observations per (endpoint, pesticide type) in the combined
# training + testing dataset.
#
# Output:
#   exports/tables/endpoint_by_pesticide_type_counts.csv
#   exports/tables/endpoint_by_pesticide_type_counts.docx  (Word table)

STAMP    <- format(Sys.Date(), "%Y%m%d")
OUT_DIR  <- "exports/tables"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

box::use(
  dplyr[bind_rows, count, filter, .data],
  tidyr[pivot_wider]
)

# --- Combined dataset: raw train + raw test (same split as the models) -----
box::use(cosmix.data[cosmix_cases])
split_env <- new.env()
eval(parse(text = paste(readLines("R/cosmix/data/split.R"), collapse = "\n")),
     envir = split_env)

combo <- bind_rows(
  cosmix$data_train_raw |> mutate(split = "train"),
  split_env$split(cosmix_cases)$test |> mutate(split = "test")
)
# n_applications has different types across splits and is not needed here
combo$n_applications <- NULL

# --- Counts table ----------------------------------------------------------
P_TYPE_LEVELS <- c("herbicide", "fungicide", "insecticide")

counts <- count(combo, endpoint, pesticide_type)

tab <- counts |>
  pivot_wider(
    names_from  = pesticide_type,
    values_from = n,
    values_fill = 0
  ) |>
  mutate(Total = herbicide + fungicide + insecticide) |>
  relocate(endpoint, herbicide, fungicide, insecticide, Total) |>
  arrange(endpoint)

print(tab)

csv_path <- file.path(OUT_DIR, sprintf("endpoint_by_pesticide_type_counts_%s.csv", STAMP))
write.csv(tab, csv_path, row.names = FALSE)
cat("  written:", csv_path, "\n")

# --- Word document ---------------------------------------------------------
box::use(
  officer[read_docx, body_add_par],
  flextable[flextable, set_table_properties, autofit, bold, font, fontsize,
            align, color, bg, padding, line_spacing, body_add_flextable]
)

ft <- flextable(tab) |>
  set_table_properties(layout = "autofit", width = 0.9) |>
  font(fontname = "Calibri", part = "all") |>
  fontsize(size = 10, part = "all") |>
  bold(part = "header") |>
  align(align = "center", j = c("herbicide", "fungicide", "insecticide", "Total"),
        part = "all") |>
  padding(padding = 4, part = "all")

doc <- read_docx() |>
  body_add_par("Number of observations by endpoint and pesticide type", style = "heading 1") |>
  body_add_par(
    sprintf("Combined training and testing dataset (n = %d observations).",
            sum(tab$Total)), style = "Normal") |>
  body_add_flextable(ft)

docx_path <- file.path(OUT_DIR, sprintf("endpoint_by_pesticide_type_counts_%s.docx", STAMP))
print(doc, docx_path)
cat("  written:", docx_path, "\n")
