# ICE curves for the trained CatBoost model: aggregation and plots.
#
# Reads the predictions produced by R/ice_catboost_predictions.R (no model
# calls here), aggregates within pesticide_type x endpoint x effect_type, and
# exports faceted figures (PDF + PNG).
#
# Notes baked into the captions:
#  - the quantile band describes the spread of predictions across observed
#    scenarios; it is NOT a confidence interval for the mean nor model
#    uncertainty;
#  - each observation is weighted equally, so the mean is a mean over observed
#    scenarios (not a pesticide-balanced average);
#  - curves may involve extrapolation: the marginal range of observed acute
#    PAF does not guarantee support for all predictor combinations.

# ----------------------------- Configurable parameters ---------------------

STAMP            <- format(Sys.Date(), "%Y%m%d")
IN_FILE          <- sprintf("exports/ice_catboost_predictions_%s.rds", STAMP)
# Fall back to the most recent predictions file if today's is absent
if (!file.exists(IN_FILE)) {
  candidates <- sort(Sys.glob("exports/ice_catboost_predictions_*.rds"), decreasing = TRUE)
  stopifnot(length(candidates) > 0)
  IN_FILE <- candidates[1]
}

TARGET_CLASS     <- "2"          # "effect" class (0 = no effect, 1 = slight, 2 = effect)
QUANTILES        <- c(lower = 0.10, upper = 0.90)
SHOW_RIBBON      <- TRUE         # quantile band on/off
MIN_N_RIBBON     <- 20           # hide ribbon for groups with fewer observations
ENDPOINTS_PER_PAGE <- 3          # endpoint rows per figure page
PLOT_DIR         <- "exports/ice_figures"
DPI              <- 300

CLASS_LABELS <- c("0" = "No effect", "1" = "Slight effect", "2" = "Effect")
EFFECT_COLORS <- c(direct = "#D55E00", indirect = "#0072B2")
P_TYPE_LEVELS <- c("herbicide", "fungicide", "insecticide")
EFFECT_LEVELS <- c("direct", "indirect")

# Publication labels for facet strips (display-only; fixes casing and the
# "clorophyll" spelling in the source data without touching the dataset)
END_LABELS <- c(
  clorophyll_a = "Chlorophyll a", decomposition = "Decomposition",
  fish_and_tadpoles = "Fish and tadpoles", insecta = "Insecta",
  macrocrustacea = "Macrocrustacea",
  macroinvertebrates_comm = "Macroinvertebrate community",
  macrophytes = "Macrophytes", microcrustacea = "Microcrustacea",
  molluscs = "Molluscs", nutrients = "Nutrients",
  other_macroinvertebrate_taxa = "Other macroinvertebrate taxa",
  other_zooplankton_taxa = "Other zooplankton taxa", oxygen = "Oxygen",
  periphyton = "Periphyton", ph = "pH", phytoplankton = "Phytoplankton",
  phytoplankton_comm = "Phytoplankton community", rotifers = "Rotifers",
  zooplankton_comm = "Zooplankton community"
)

# ----------------------------- Load predictions -----------------------------

ice <- readRDS(IN_FILE)
ice$endpoint <- unname(END_LABELS[ice$endpoint])
cat(sprintf("Loaded %s: %d rows, %d observations, %d grid points\n",
            IN_FILE, nrow(ice), nrow(unique(ice["row_id"])), nrow(unique(ice["paf_grid"]))))

invalid <- sum(!ice$valid)
if (invalid > 0) warning(sprintf(
  "%d scenarios with invalid probabilities are present and will be excluded from aggregation (flagged, not silent)", invalid
))

# ----------------------------- Aggregation ---------------------------------

box::use(
  dplyr[group_by, summarise, ungroup, n_distinct, arrange, filter, mutate, .data],
  ggplot2[ggplot, aes, geom_line, geom_ribbon, geom_rug, facet_grid,
          scale_y_continuous, scale_color_manual, scale_fill_manual,
          labs, theme_minimal, theme, element_text, ggsave, unit, .data]
)

agg <- ice |>
  filter(valid) |>
  group_by(pesticide_type, endpoint, effect_type, paf_grid) |>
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

# Group metadata (constant along the curve)
group_meta <- ice |>
  filter(valid) |>
  group_by(pesticide_type, endpoint, effect_type) |>
  summarise(
    n_obs        = n_distinct(row_id),
    n_pesticides = n_distinct(pesticide),
    n_references = n_distinct(reference_id),
    paf_min      = min(p_observed, na.rm = TRUE),
    paf_max      = max(p_observed, na.rm = TRUE),
    .groups = "drop"
  )

# ----------------------------- Plotting ------------------------------------

build_ice_plot <- function(data_ind, data_agg, data_rug, target_class = TARGET_CLASS,
                           show_ribbon = SHOW_RIBBON, min_n_ribbon = MIN_N_RIBBON) {
  prob_col <- paste0("p_", target_class)
  agg_t <- data_agg |>
    mutate(show_ribbon = show_ribbon & n_obs >= min_n_ribbon)

  p <- ggplot() +
    # individual curves, very thin and transparent, grouped by unique id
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
    facet_grid(endpoint ~ pesticide_type) +
    scale_y_continuous(limits = c(0, 1)) +
    scale_color_manual(values = EFFECT_COLORS) +
    scale_fill_manual(values = EFFECT_COLORS) +
    labs(
      title    = sprintf("ICE curves: predicted probability of '%s' vs acute PAF",
                         CLASS_LABELS[target_class]),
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
      plot.subtitle = element_text(colour = "grey30", size = 10),
      plot.caption = element_text(size = 7, hjust = 0, colour = "grey30")
    )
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

if (!dir.exists(PLOT_DIR)) dir.create(PLOT_DIR, recursive = TRUE)

# Observed PAF per observation (for the rug), unique per row_id
rug_df <- ice |>
  filter(valid) |>
  group_by(row_id) |>
  summarise(
    paf_observed = p_observed[1],
    pesticide_type = pesticide_type[1],
    endpoint = endpoint[1],
    effect_type = effect_type[1],
    .groups = "drop"
  )

# Individual curves (already long format)
ind <- ice |> filter(valid)

# Fix category order across all pages
ind$pesticide_type <- factor(ind$pesticide_type, levels = P_TYPE_LEVELS)
ind$effect_type    <- factor(ind$effect_type, levels = EFFECT_LEVELS)
agg$pesticide_type <- factor(agg$pesticide_type, levels = P_TYPE_LEVELS)
agg$effect_type    <- factor(agg$effect_type, levels = EFFECT_LEVELS)
rug_df$pesticide_type <- factor(rug_df$pesticide_type, levels = P_TYPE_LEVELS)
rug_df$effect_type    <- factor(rug_df$effect_type, levels = EFFECT_LEVELS)

# Paginate endpoints: one figure per page of ENDPOINTS_PER_PAGE endpoint rows
endpoints <- sort(unique(agg$endpoint))
n_pages   <- ceiling(length(endpoints) / ENDPOINTS_PER_PAGE)

for (pg in seq_len(n_pages)) {
  eps <- endpoints[((pg - 1L) * ENDPOINTS_PER_PAGE + 1L):min(pg * ENDPOINTS_PER_PAGE, length(endpoints))]

  ind_pg  <- ind     |> filter(endpoint %in% eps)
  agg_pg  <- agg     |> filter(endpoint %in% eps)
  rug_pg  <- rug_df  |> filter(endpoint %in% eps)

  p <- build_ice_plot(ind_pg, agg_pg, rug_pg) +
    labs(caption = caption_text)

  base <- file.path(PLOT_DIR, sprintf("ice_catboost_class%s_page%02d", TARGET_CLASS, pg))
  h_mm <- 60 * length(eps) + 45
  ggsave(paste0(base, ".pdf"), p, width = 180, height = h_mm, units = "mm")
  ggsave(paste0(base, ".png"), p, width = 180, height = h_mm,
         units = "mm", dpi = DPI, bg = "white")
  cat(sprintf("Page %d/%d: endpoints %s\n", pg, n_pages, paste(eps, collapse = ", ")))
}

# Group-count summary table (saved alongside the figures)
write.csv(
  group_meta,
  file.path(PLOT_DIR, sprintf("ice_catboost_class%s_group_counts.csv", TARGET_CLASS)),
  row.names = FALSE
)

cat(sprintf("Done: %d page(s) written to %s (class %s = %s)\n",
            n_pages, PLOT_DIR, TARGET_CLASS, CLASS_LABELS[TARGET_CLASS]))
