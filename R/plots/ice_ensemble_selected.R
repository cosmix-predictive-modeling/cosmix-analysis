# Ensemble ICE curves for a selection of endpoints (single-page figure).
#
# Adapted from R/plots/ice_catboost_plots.R: same aggregation and plotting
# style, applied to the ensemble predictions restricted to the endpoints
# requested for the manuscript figure (insecta, phytoplankton, rotifers),
# with a 50% probability reference line.
#
# Output: exports/ice_figures_ensemble/ice_ensemble_class2_selected3.(pdf|png)

STAMP      <- format(Sys.Date(), "%Y%m%d")
IN_FILE    <- sprintf("exports/ice_ensemble_predictions_%s.rds", STAMP)
if (!file.exists(IN_FILE)) {
  candidates <- sort(Sys.glob("exports/ice_ensemble_predictions_*.rds"), decreasing = TRUE)
  stopifnot(length(candidates) > 0)
  IN_FILE <- candidates[1]
}

TARGET_CLASS   <- "2"          # "effect" class (0 = no effect, 1 = slight, 2 = effect)
QUANTILES      <- c(lower = 0.10, upper = 0.90)
SHOW_RIBBON    <- TRUE
MIN_N_RIBBON   <- 20
SELECTED       <- c("insecta", "phytoplankton", "rotifers")
PLOT_DIR       <- "exports/ice_figures_ensemble"
DPI            <- 300

CLASS_LABELS  <- c("0" = "No effect", "1" = "Slight effect", "2" = "Effect")
EFFECT_COLORS <- c(direct = "#D55E00", indirect = "#0072B2")
P_TYPE_LEVELS <- c("herbicide", "fungicide", "insecticide")
EFFECT_LEVELS <- c("direct", "indirect")

END_LABELS <- c(
  insecta = "Insecta", phytoplankton = "Phytoplankton", rotifers = "Rotifers"
)

ice <- readRDS(IN_FILE)
ice$endpoint <- unname(END_LABELS[ice$endpoint])
cat(sprintf("Loaded %s: %d rows, %d observations, %d grid points\n",
            IN_FILE, nrow(ice), nrow(unique(ice["row_id"])), nrow(unique(ice["paf_grid"]))))

if (any(!ice$valid)) warning(sprintf(
  "%d scenarios with invalid probabilities are present and will be excluded from aggregation (flagged, not silent)",
  sum(!ice$valid)
))

box::use(
  dplyr[group_by, summarise, ungroup, n_distinct, arrange, filter, mutate, .data],
  ggplot2[ggplot, aes, geom_line, geom_ribbon, geom_rug, geom_hline, facet_grid,
          scale_y_continuous, scale_color_manual, scale_fill_manual,
          labs, theme_minimal, theme, element_text, element_blank, ggsave, unit, .data]
)

sel <- ice |> filter(endpoint %in% unname(END_LABELS[SELECTED]))

agg <- sel |>
  filter(valid) |>
  group_by(pesticide_type, endpoint, effect_type, paf_grid) |>
  summarise(
    prob        = mean(.data[[paste0("p_", TARGET_CLASS)]]),
    q_lower     = quantile(.data[[paste0("p_", TARGET_CLASS)]], QUANTILES[["lower"]]),
    q_upper     = quantile(.data[[paste0("p_", TARGET_CLASS)]], QUANTILES[["upper"]]),
    n_obs       = n_distinct(row_id),
    n_pesticides = n_distinct(pesticide),
    .groups = "drop"
  ) |>
  arrange(paf_grid, .by_group = TRUE)

group_meta <- sel |>
  filter(valid) |>
  group_by(pesticide_type, endpoint, effect_type) |>
  summarise(
    n_obs        = n_distinct(row_id),
    n_pesticides = n_distinct(pesticide),
    paf_min      = min(p_observed, na.rm = TRUE),
    paf_max      = max(p_observed, na.rm = TRUE),
    .groups = "drop"
  )

rug_df <- sel |>
  filter(valid) |>
  group_by(row_id) |>
  summarise(
    paf_observed   = p_observed[1],
    pesticide_type = pesticide_type[1],
    endpoint       = endpoint[1],
    effect_type    = effect_type[1],
    .groups = "drop"
  )

ind <- sel |> filter(valid)

ind$pesticide_type <- factor(ind$pesticide_type, levels = P_TYPE_LEVELS)
ind$effect_type    <- factor(ind$effect_type, levels = EFFECT_LEVELS)
agg$pesticide_type <- factor(agg$pesticide_type, levels = P_TYPE_LEVELS)
agg$effect_type    <- factor(agg$effect_type, levels = EFFECT_LEVELS)
rug_df$pesticide_type <- factor(rug_df$pesticide_type, levels = P_TYPE_LEVELS)
rug_df$effect_type    <- factor(rug_df$effect_type, levels = EFFECT_LEVELS)
ind$endpoint       <- factor(ind$endpoint, levels = unname(END_LABELS[SELECTED]))
agg$endpoint       <- factor(agg$endpoint, levels = unname(END_LABELS[SELECTED]))
rug_df$endpoint    <- factor(rug_df$endpoint, levels = unname(END_LABELS[SELECTED]))

prob_col <- paste0("p_", TARGET_CLASS)
agg_t <- agg |> mutate(show_ribbon = SHOW_RIBBON & n_obs >= MIN_N_RIBBON)

p <- ggplot() +
  geom_line(
    data = ind, aes(x = paf_grid, y = .data[[prob_col]], group = row_id, color = effect_type),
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
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey30", linewidth = 0.5) +
  geom_rug(
    data = rug_df, aes(x = paf_observed, color = effect_type),
    sides = "b", alpha = 0.15, length = unit(0.01, "npc"), show.legend = FALSE
  ) +
  facet_grid(endpoint ~ pesticide_type) +
  scale_y_continuous(limits = c(0, 1)) +
  scale_color_manual(values = EFFECT_COLORS) +
  scale_fill_manual(values = EFFECT_COLORS) +
  labs(
    title    = sprintf("Ensemble ICE curves: predicted probability of '%s' vs acute PAF",
                       CLASS_LABELS[TARGET_CLASS]),
    subtitle = "Thin lines: individual scenarios. Thick lines: unweighted mean over observed scenarios.",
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
    plot.subtitle = element_text(colour = "grey30", size = 10)
  )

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

if (!dir.exists(PLOT_DIR)) dir.create(PLOT_DIR, recursive = TRUE)

base <- file.path(PLOT_DIR, sprintf("ice_ensemble_class%s_selected3", TARGET_CLASS))
h_mm <- 60 * length(SELECTED) + 45
ggsave(paste0(base, ".pdf"), p, width = 180, height = h_mm, units = "mm")
ggsave(paste0(base, ".png"), p, width = 180, height = h_mm,
       units = "mm", dpi = DPI, bg = "white")
cat("  written:", paste0(base, ".pdf/.png\n"))

write.csv(
  group_meta,
  file.path(PLOT_DIR, sprintf("ice_ensemble_class%s_selected3_counts.csv", TARGET_CLASS)),
  row.names = FALSE
)

cat(sprintf("Done: selected-endpoint figure written to %s (class %s = %s)\n",
            PLOT_DIR, TARGET_CLASS, CLASS_LABELS[TARGET_CLASS]))
