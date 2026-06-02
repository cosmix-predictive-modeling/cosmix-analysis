box::use(
  dplyr[select, inner_join, summarise, n_distinct, arrange, filter, mutate, desc],
  cosmix.data[cosmix_cases, cosmix_pesticides]
)

# --- Load ---

data_raw <- cosmix_cases |>
  select(-c(pesticide, pesticide_type)) |>
  inner_join(cosmix_pesticides, by = "casrn")

# --- Blind (remove this block to unblind!) ---

data_raw <- data_raw |>
  mutate(
    effect_class     = sample(effect_class, replace = TRUE),
    effect_class_raw = effect_class
  )

# --- Split (by reference, to avoid leakage) ---

.test_refs <- data_raw |>
  summarise(
    n_combinations = n_distinct(pesticide, endpoint, effect_type),
    .by = reference_id
  ) |>
  arrange(desc(n_combinations)) |>
  filter(cumsum(n_combinations) <= 830) |>
  with(reference_id)

.data_raw_train <- data_raw |> filter(!(reference_id %in% .test_refs))
.data_raw_test  <- data_raw |> filter(  reference_id %in% .test_refs)

# TODO: subsample test dataset so that we have just one case per
# (reference_id, pesticide, endpoint, effect_type)

# --- Feature engineering ---

.make_preprocess_fn <- function(data_raw_train) {
  function(data_raw) {
    data_raw |>
      mutate(toxic_units = concentration_ug_L / hc50)
  }
}

.preprocess_fn <- .make_preprocess_fn(.data_raw_train)

#' @export
data_train <- .preprocess_fn(.data_raw_train)

#' @export
data_test <- .preprocess_fn(.data_raw_test)
