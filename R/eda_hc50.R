box::use(./cosmix)

library(dplyr)
library(ggplot2)

cosmix$data_train |> 
  transmute(
    pesticide,
    pesticide_type,
    hc50_perpest, 
    hc50_chronic_ec50, 
    hc50_chronic_ec10_noec,
    hc50_chronic,
    hc50_acute,
    hc50_ssdbuilder
    ) |>
  unique() |>
  tidyr::pivot_longer(
    cols = c(hc50_chronic_ec50, hc50_chronic_ec10_noec, hc50_chronic, hc50_acute, hc50_ssdbuilder),
    values_to = "hc50_computed",
    names_to = "hc50_type"
  ) |>
  filter(hc50_type %in% c("hc50_ssdbuilder", "hc50_ssdbuilder")) |>
  ggplot(aes(x = hc50_perpest, y = hc50_computed / hc50_perpest, color = hc50_type)) +
    geom_point() +
    geom_hline(yintercept = 1) +
    theme(legend.position = "bottom") +
    scale_x_log10("Perpest's HC50 [ug / L]") +
    scale_y_log10() +
    facet_grid( pesticide_type ~ .) +
    NULL

cosmix$data_train |> 
  transmute(
    pesticide,
    pesticide_type,
    hc50_perpest, 
    hc50_ssdbuilder
  ) |>
  unique() |>
  ggplot(aes(x = hc50_perpest, y = hc50_ssdbuilder, color = pesticide_type)) +
  geom_point() +
  geom_abline() +
  theme(legend.position = "bottom") +
  scale_x_log10("Perpest's HC50 [ug / L]") +
  scale_y_log10("SSDBUILDER HC50 [ug / L]") +
  NULL


cosmix$data_train |> 
  transmute(
    pesticide,
    pesticide_type,
    hc50_perpest, 
    hc50_ssdbuilder
  ) |>
  unique() |>
  ggplot(aes(x = hc50_perpest, y = hc50_ssdbuilder, color = pesticide_type)) +
  geom_point() +
  geom_abline() +
  geom_smooth(method = "lm") +
  theme(legend.position = "bottom") +
  scale_x_log10("Perpest's HC50 [ug / L]") +
  scale_y_log10("SSDBUILDER's HC50 [ug / L]") +
  NULL


bind_rows(
  cosmix$data_train,
  cosmix$data_test
  ) |>
  mutate(
    pesticide_cas,
    na_hc50_ssdbuilder = is.na(hc50_ssdbuilder),
    na_hc50_perpest = is.na(hc50_perpest)
  ) |>
  summarize(
    n_pesticides = n_distinct(pesticide_cas),
    n_rows = n(),
    .by = c(na_hc50_ssdbuilder, na_hc50_perpest)
  )

bind_rows(
  cosmix$data_train,
  cosmix$data_test
) |>
  transmute(
    pesticide,
    pesticide_cas,
    na_hc50_ssdbuilder = is.na(hc50_ssdbuilder),
    na_hc50_perpest = is.na(hc50_perpest)
  ) |>
  filter(na_hc50_ssdbuilder) |>
  unique()

