box::use(./cosmix)

library(dplyr)
library(ggplot2)

cosmix$data_train |> 
  filter(pesticide_type == "herbicide") |>
  transmute(
    pesticide,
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
    scale_x_log10() +
    scale_y_log10() +
    NULL

# TODO: something wrong here with the plot, with the ssdbuilder value


