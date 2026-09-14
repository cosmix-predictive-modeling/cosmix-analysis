library(dplyr)
library(ggplot2)

cosmix$data_train |>
  summary()

cosmix$data_test |>
  summary()

cosmix$data_train |> count(.by = endpoint, sort = TRUE)
cosmix$data_train |> count(.by = endpoint_group, sort = TRUE)

cosmix$data_train |> count(.by = pesticide_type, sort = TRUE)

train_combos <- cosmix$data_train |>
  mutate(combo = paste0(endpoint, pesticide_type)) |> 
  with(combo) |>
  unique()
test_combos <- cosmix$data_test |>
  mutate(combo = paste0(endpoint, pesticide_type)) |> 
  with(combo) |>
  unique()

all(test_combos %in% train_combos)


cosmix$data_train |> group_by(endpoint, pesticide_type) |> count(sort = TRUE) |> arrange(n)
cosmix$data_test |> group_by(endpoint, pesticide_type) |> count(sort = TRUE) |> arrange(n)

cosmix$data_train$hu_log |> summary()

cosmix$data_train |> 
  ggplot(aes(x = hu_log)) +
  geom_histogram() +
  #scale_y_log10() +
  NULL

cosmix$data_train |> 
  ggplot(aes(x = hu_log)) +
  geom_histogram() +
  facet_grid(effect_class ~ .) +
  #scale_y_log10() +
  NULL

cosmix$data_train |> 
  ggplot(aes(x = hu_log)) +
  geom_histogram() +
  facet_grid(pesticide_type ~ .) +
  #scale_y_log10() +
  NULL

cosmix$data_train |> 
  ggplot(aes(x = hu_log)) +
  geom_histogram() +
  facet_grid(endpoint ~ .) +
  #scale_y_log10() +
  NULL

train_pesticides <- cosmix$data_train$pesticide |> unique()
test_pesticides <- cosmix$data_test$pesticide |> unique()

train_pesticide_tmoas <- cosmix$data_train$pesticide_tmoa |> unique()
test_pesticide_tmoas <- cosmix$data_test$pesticide_tmoa |> unique()

train_endpoints <- cosmix$data_train$endpoint |> unique()
test_endpoints <- cosmix$data_test$endpoint |> unique()

mean(test_pesticides %in% train_pesticides)
mean(test_pesticide_tmoas %in% train_pesticide_tmoas)
mean(test_endpoints %in% train_endpoints)
