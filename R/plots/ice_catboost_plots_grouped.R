# ICE curves for the trained CatBoost model: aggregated variants.
#
# Reads the predictions produced by R/plots/ice_catboost_predictions.R (no
# model calls here) and produces two figure families:
#   1. by endpoint_group (rows = endpoint_group, columns = pesticide_type,
#      colour = effect_type), paginated for readability;
#   2. generic curves pooled over all endpoints and endpoint groups
#      (columns = pesticide_type, colour = effect_type).
#
# Output: exports/ice_figures_grouped/ (PDF + PNG + group counts CSV).
# Run R/plots/ice_catboost_predictions.R first.

# ----------------------------- Configurable parameters ---------------------

STAMP            <- format(Sys.Date(), "%Y%m%d")
IN_FILE          <- sprintf("exports/ice_catboost_predictions_%s.rds", STAMP)
if (!file.exists(IN_FILE)) {
  candidates <- sort(Sys.glob("exports/ice_catboost_predictions_*.rds"), decreasing = TRUE)
  stopifnot(length(candidates) > 0)
  IN_FILE <- candidates[1]
}

TARGET_CLASS     <- "2"          # "effect" class (0 = no effect, 1 = slight, 2 = effect)
QUANTILES        <- c(lower = 0.10, upper = 0.90)
SHOW_RIBBON      <- TRUE
MIN_N_RIBBON     <- 20           # hide ribbon for groups with fewer observations
GROUPS_PER_PAGE  <- 4            # endpoint-group rows per figure page
PLOT_DIR         <- "exports/ice_figures_grouped"
DPI              <- 300

CLASS_LABELS  <- c("0" = "No effect", "1" = "Slight effect", "2" = "Effect")
EFFECT_COLORS <- c(direct = "#D55E00", indirect = "#0072B2")
P_TYPE_LEVELS <- c("herbicide", "fungicide", "insecticide")
EFFECT_LEVELS <- c("direct", "indirect")

# Publication labels for facet strips (display-only; fixes casing and the
# "Artrophod" spelling in the source data without touching the dataset)
GROUP_LABELS <- c(
  "Artrophod invertebrate" = "Arthropod invertebrates",
  "Decomposition" = "Decomposition",
  "Invertebrate community" = "Invertebrate community",
  "Metabolism" = "Metabolism",
  "Non-artrophod invertebrate" = "Non-arthropod invertebrates",
  "Primary producer community" = "Primary producer community",
  "Primary producers" = "Primary producers",
  "Vertebrates" = "Vertebrates"
)

# ----------------------------- Load predictions -----------------------------

ice <- readRDS(IN_FILE)
ice$endpoint_group <- unname(GROUP_LABELS[ice$endpoint_group])
cat(sprintf("Loaded %s: %d rows, %d observations, %d grid points\n",
            IN_FILE, nrow(ice), nrow(unique(ice["row_id"])), nrow(unique(ice["paf_grid"]))))

if (any(!ice$valid)) warning(sprintf(
  "%d scenarios with invalid probabilities are present and will be excluded from aggregation (flagged, not silent)",
  sum(!ice$valid)
))

box::use(
  dplyr[group_by, summarise, ungroup, n_distinct, arrange, filter, mutate, .data],
  ggplot2[ggplot, aes, geom_line, geom_ribbon, geom_rug, facet_grid, facet_wrap,
          scale_y_continuous, scale_color_manual, scale_fill_manual,
          labs, theme_minimal, theme, element_text, ggsave, unit, .data]
)

# ----------------------------- Aggregation ---------------------------------

# `row_var` is the row facet variable: "endpoint_group" for the grouped
# figures, or a constant "All endpoints" for the generic figures.
aggregate_ice <- function(row_var) {
  ice <- ice
  if (row_var == "All endpoints") ice$row_facet <- "All endpoints"
  else ice$row_facet <- ice[[row_var]]

  agg <- ice |>
    filter(valid) |>
    group_by(row_facet, pesticide_type, effect_type, paf_grid) |>
    summarise(
      prob        = mean(.data[[paste0("p_", TARGET_CLASS)]]),
      q_lower     = quantile(.data[[paste0("p_", TARGET_CLASS)]], QUANTILES[["lower"]]),
      q_upper     = quantile(.data[[paste0("p_", TARGET_CLASS)]], QUANTILES[["upper"]]),
      n_obs       = n_distinct(row_id),
      n_pesticides = n_distinct(pesticide),
      n_references = n_distinct(reference_id),
      .groups = "drop"
    ) |>
    arrange(paf_grid, .by_group = TRUE)

  meta <- ice |>
    filter(valid) |>
    group_by(row_facet, pesticide_type, effect_type) |>
    summarise(
      n_obs        = n_distinct(row_id),
      n_pesticides = n_distinct(pesticide),
      n_references = n_distinct(reference_id),
      .groups = "drop"
    )

  rug <- ice |>
    filter(valid) |>
    group_by(row_id) |>
    summarise(
      paf_observed   = p_observed[1],
      row_facet      = row_facet[1],
      pesticide_type = pesticide_type[1],
      effect_type    = effect_type[1],
      .groups = "drop"
    )

  list(agg = agg, meta = meta, rug = rug)
}

build_ice_plot <- function(data_ind, data_agg, data_rug,
                           show_ribbon = SHOW_RIBBON, min_n_ribbon = MIN_N_RIBBON,
                           n_rows = NULL) {
  prob_col <- paste0("p_", TARGET_CLASS)
  agg_t <- data_agg |>
    mutate(show_ribbon = show_ribbon & n_obs >= min_n_ribbon)

  p <- ggplot() +
    geom_line(
      data = data_ind, aes(x = paf_grid, y = .data[[prob_col]], group = row_id, color = effect_type),
      linewidth = 0.15, alpha = 0.05, show.legend = FALSE
    ) +
    geom_ribbon(
      data = filter(agg_t, show_ribbon),
      aes(x = paf_grid, ymin = q_lower, ymax = q_upper, fill = effect_type),
      alpha = 0.12, show.legend = FALSE
    ) +
    geom_line(
      data = agg_t, aes(x = paf_grid, y = prob, color = effect_type),
      linewidth = 1.1
    ) +
    geom_rug(
      data = data_rug, aes(x = paf_observed, color = effect_type),
      sides = "b", alpha = 0.15, length = unit(0.01, "npc"), show.legend = FALSE
    ) +
    scale_y_continuous(limits = c(0, 1)) +
    scale_color_manual(values = EFFECT_COLORS) +
    scale_fill_manual(values = EFFECT_COLORS) +
    labs(
      x = "Acute PAF (scaled)", y = "Predicted probability",
      color = "Effect type", fill = "Effect type"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      legend.position = "top",
      strip.text = element_text(face = "bold", size = 10),
      axis.text = element_text(size = 9),
      axis.title = element_text(size = 11),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = 12),
      plot.subtitle = element_text(colour = "grey30", size = 10),
      plot.caption = element_text(size = 7, hjust = 0, colour = "grey30")
    )

  if (is.null(n_rows)) {
    p <- p + facet_grid(row_facet ~ pesticide_type)
  } else {
    # single-row layout (generic figure)
    p <- p + facet_wrap(~ pesticide_type, nrow = 1)
  }
  p
}

caption_text <- paste0(
  strwrap(paste(
    "Mean and quantile band computed with equal weight per observation (mean over observed scenarios).",
    "The band shows the spread of predictions across scenarios, not a confidence interval or model uncertainty.",
    "Rug ticks show observed acute PAF values; curves beyond them may involve extrapolation:",
    "the marginal PAF range does not guarantee support for all predictor combinations.",
    sprintf("Groups with fewer than %d observations have no quantile band.", MIN_N_RIBBON)
  ), width = 130),
  collapse = "\n"
)

# Fix category order across all figures
for (v in c("pesticide_type", "effect_type")) {
  ice[[v]] <- factor(ice[[v]], levels = get(if (v == "pesticide_type") "P_TYPE_LEVELS" else "EFFECT_LEVELS"))
}

if (!dir.exists(PLOT_DIR)) dir.create(PLOT_DIR, recursive = TRUE)

save_figure <- function(p, base_name, height_mm) {
  ggsave(paste0(base_name, ".pdf"), p, width = 180, height = height_mm, units = "mm")
  ggsave(paste0(base_name, ".png"), p, width = 180, height = height_mm,
         units = "mm", dpi = DPI, bg = "white")
  cat("  written:", paste0(base_name, ".pdf/.png\n"))
}

# ----------------------------- 1) By endpoint group ------------------------

res_group <- aggregate_ice("endpoint_group")
groups <- sort(unique(res_group$agg$row_facet))
n_pages <- ceiling(length(groups) / GROUPS_PER_PAGE)

for (pg in seq_len(n_pages)) {
  grps <- groups[((pg - 1L) * GROUPS_PER_PAGE + 1L):min(pg * GROUPS_PER_PAGE, length(groups))]

  p <- build_ice_plot(
    ice     |> filter(valid, endpoint_group %in% grps) |> mutate(row_facet = endpoint_group),
    res_group$agg |> filter(row_facet %in% grps),
    res_group$rug |> filter(row_facet %in% grps)
  ) +
    labs(
      title    = sprintf("ICE curves by endpoint group: predicted probability of '%s' vs acute PAF",
                         CLASS_LABELS[TARGET_CLASS]),
      subtitle = "Thin lines: individual scenarios. Thick lines: unweighted mean over observed scenarios.",
      caption  = caption_text
    )

  save_figure(p, file.path(PLOT_DIR, sprintf("ice_catboost_class%s_endpointgroup_page%02d", TARGET_CLASS, pg)),
              height_mm = 60 * length(grps) + 45)
}

write.csv(res_group$meta,
          file.path(PLOT_DIR, sprintf("ice_catboost_class%s_endpointgroup_counts.csv", TARGET_CLASS)),
          row.names = FALSE)

# ----------------------------- 2) Generic (all endpoints pooled) -----------

res_all <- aggregate_ice("All endpoints")

p_all <- build_ice_plot(
  ice     |> filter(valid) |> mutate(row_facet = "All endpoints"),
  res_all$agg,
  res_all$rug,
  n_rows = 1
) +
  labs(
    title    = sprintf("ICE curves (all endpoints pooled): predicted probability of '%s' vs acute PAF",
                       CLASS_LABELS[TARGET_CLASS]),
    subtitle = "Thin lines: individual scenarios. Thick lines: unweighted mean over observed scenarios.",
    caption  = caption_text
  )

save_figure(p_all, file.path(PLOT_DIR, sprintf("ice_catboost_class%s_generic", TARGET_CLASS)),
            height_mm = 110)

write.csv(res_all$meta,
          file.path(PLOT_DIR, sprintf("ice_catboost_class%s_generic_counts.csv", TARGET_CLASS)),
          row.names = FALSE)

cat(sprintf("Done: %d endpoint-group page(s) + 1 generic figure in %s (class %s = %s)\n",
            n_pages, PLOT_DIR, TARGET_CLASS, CLASS_LABELS[TARGET_CLASS]))
