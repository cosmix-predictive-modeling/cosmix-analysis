library(dplyr)
library(ggplot2)

cosmix$data_train_indirect |>
  summary()

cosmix$data_test_indirect |>
  summary()

cosmix$data_train_indirect |> count(.by = endpoint, sort = TRUE)
cosmix$data_train_indirect |> count(.by = endpoint_group, sort = TRUE)

cosmix$data_train_indirect |> count(.by = pesticide_type, sort = TRUE)

train_combos <- cosmix$data_train_indirect |>
  mutate(combo = paste0(endpoint, pesticide_type)) |> 
  with(combo) |>
  unique()
test_combos <- cosmix$data_test_indirect |>
  mutate(combo = paste0(endpoint, pesticide_type)) |> 
  with(combo) |>
  unique()

all(test_combos %in% train_combos)


cosmix$data_train_indirect |> group_by(endpoint, pesticide_type) |> count(sort = TRUE) |> arrange(n)
cosmix$data_test_indirect |> group_by(endpoint, pesticide_type) |> count(sort = TRUE) |> arrange(n)

cosmix$data_train_indirect$hu_log |> summary()

cosmix$data_train_indirect |> 
  ggplot(aes(x = hu_log)) +
  geom_histogram() +
  #scale_y_log10() +
  NULL

cosmix$data_train_indirect |> 
  ggplot(aes(x = hu_log)) +
  geom_histogram() +
  facet_grid(effect_class ~ .) +
  #scale_y_log10() +
  NULL

cosmix$data_train_indirect |> 
  ggplot(aes(x = hu_log)) +
  geom_histogram() +
  facet_grid(pesticide_type ~ .) +
  #scale_y_log10() +
  NULL

cosmix$data_train_indirect |> 
  ggplot(aes(x = hu_log)) +
  geom_histogram() +
  facet_grid(endpoint ~ .) +
  #scale_y_log10() +
  NULL

train_pesticides <- cosmix$data_train_indirect$pesticide |> unique()
test_pesticides <- cosmix$data_test_indirect$pesticide |> unique()

train_pesticide_tmoas <- cosmix$data_train_indirect$pesticide_tmoa |> unique()
test_pesticide_tmoas <- cosmix$data_test_indirect$pesticide_tmoa |> unique()

train_endpoints <- cosmix$data_train_indirect$endpoint |> unique()
test_endpoints <- cosmix$data_test_indirect_indirect$endpoint |> unique()

mean(test_pesticides %in% train_pesticides)
mean(test_pesticide_tmoas %in% train_pesticide_tmoas)
mean(test_endpoints %in% train_endpoints)
