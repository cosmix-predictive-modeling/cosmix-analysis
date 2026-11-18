9# ── ICE figures for the manuscript (main + supporting + case study) ──────────
# Generates the final ICE figures from the ensemble ICE predictions:
#   1 main figure: 6 selected endpoints x 3 pesticide types
#   6 supporting figures: endpoints grouped as in Section 2.1 of the manuscript
#   1 imidacloprid case-study figure: stacked class probabilities at acute
#     PAF = 0.25, endpoints ordered as agreed with the supervisor
# Terminology: effect_type direct/indirect is displayed as decrease/increase.
# Self-contained: uses the in-memory `ice` table if present, otherwise loads
# the latest exports/ice_ensemble_predictions_<STAMP>.rds.
#
# option "ice_figures.mode" selects which parts are produced:
#   "all"  (default) main + supporting + case-study figure
#   "ice"            main + supporting figures only
#   "case"           case-study figure only
# ensemble.R calls this script with mode "ice" in section 9c and with mode
# "case" in section 10b (after imi_results is computed).

library(ggplot2)
library(dplyr)
library(tidyr)

FIG_MODE <- getOption("ice_figures.mode", "all")

if (!exists("ice", envir = globalenv())) {
  ice_files <- sort(list.files("exports", pattern = "^ice_ensemble_predictions_.*\\.rds$",
                               full.names = TRUE))
  ice <- readRDS(tail(ice_files, 1))
  cat("Loaded", tail(ice_files, 1), "\n")
}

FIG_DIR <- "figures"
if (!dir.exists(FIG_DIR)) dir.create(FIG_DIR)
DPI <- 300

# --------------------- Labels, colours and groupings -------------------------

END_LABELS <- c(
  clorophyll_a                 = "Chlorophyll-a",
  decomposition                = "Organic matter decomposition",
  fish_and_tadpoles            = "Fish and tadpoles",
  insecta                      = "Insects",
  macrocrustacea               = "Macrocrustaceans",
  macroinvertebrates_comm      = "Macroinvertebrate community",
  macrophytes                  = "Macrophytes",
  microcrustacea               = "Microcrustacea",
  molluscs                     = "Molluscs",
  nutrients                    = "Nutrients",
  other_macroinvertebrate_taxa = "Other macroinvertebrate taxa",
  other_zooplankton_taxa       = "Other zooplankton taxa",
  oxygen                       = "Oxygen",
  periphyton                   = "Periphyton",
  ph                           = "pH",
  phytoplankton                = "Phytoplankton",
  phytoplankton_comm           = "Phytoplankton community",
  rotifers                     = "Rotifers",
  zooplankton_comm             = "Zooplankton community"
)

# Order of the endpoints in the case-study figure (agreed with the supervisor)
CASE_ORDER <- c("oxygen", "ph", "nutrients", "decomposition", "clorophyll_a",
                "phytoplankton", "periphyton", "macrophytes", "phytoplankton_comm",
                "microcrustacea", "rotifers", "other_zooplankton_taxa",
                "zooplankton_comm", "insecta", "macrocrustacea", "molluscs",
                "other_macroinvertebrate_taxa", "macroinvertebrates_comm",
                "fish_and_tadpoles")
stopifnot(length(CASE_ORDER) == 19L, setequal(CASE_ORDER, names(END_LABELS)))

# Supporting figures: endpoint groups as defined in Section 2.1
SUPP_GROUPS <- list(
  list(id = "S1", title = "Functional parameters",
       eps = c("oxygen", "ph", "nutrients", "decomposition", "clorophyll_a")),
  list(id = "S2", title = "Primary producer population-level effects",
       eps = c("phytoplankton", "periphyton", "macrophytes")),
  list(id = "S3", title = "Zooplankton population-level effects",
       eps = c("microcrustacea", "rotifers", "other_zooplankton_taxa")),
  list(id = "S4", title = "Macroinvertebrate population-level effects",
       eps = c("insecta", "macrocrustacea", "molluscs", "other_macroinvertebrate_taxa")),
  list(id = "S5", title = "Fish and tadpole population-level effects",
       eps = c("fish_and_tadpoles")),
  list(id = "S6", title = "Community-level effects",
       eps = c("phytoplankton_comm", "zooplankton_comm", "macroinvertebrates_comm"))
)

MAIN_EPS <- c("oxygen", "ph", "phytoplankton", "microcrustacea", "rotifers", "insecta")

P_TYPE_LEVELS  <- c("herbicide", "fungicide", "insecticide")
EFFECT_LEVELS  <- c("direct", "indirect")
EFFECT_LABELS  <- c(direct = "Decrease", indirect = "Increase")
EFFECT_COLORS  <- c(direct = "#D55E00", indirect = "#0072B2")
CLASS_COLORS   <- c("No effect" = "grey85", "Slight effect" = "#FDB863",
                    "Severe effect" = "#C13639")

TARGET_CLASS <- "2"
QUANTILES    <- c(lower = 0.10, upper = 0.90)
MIN_N_RIBBON <- 20

prob_col <- paste0("p_", TARGET_CLASS)

ice$effect_type <- factor(ice$effect_type, levels = EFFECT_LEVELS)
ice$pesticide_type <- factor(ice$pesticide_type, levels = P_TYPE_LEVELS)

agg <- ice |>
  filter(valid) |>
  group_by(pesticide_type, endpoint, effect_type, paf_grid) |>
  summarise(
    prob    = mean(.data[[prob_col]]),
    q_lower = quantile(.data[[prob_col]], QUANTILES[["lower"]]),
    q_upper = quantile(.data[[prob_col]], QUANTILES[["upper"]]),
    n_obs   = n_distinct(row_id),
    .groups = "drop"
  ) |>
  arrange(paf_grid, .by_group = TRUE)

ind <- ice |> filter(valid)
ind$endpoint <- unname(END_LABELS[ind$endpoint])
agg$endpoint <- unname(END_LABELS[agg$endpoint])

p_type_lab <- labeller(pesticide_type = c(herbicide = "Herbicide",
                                          fungicide = "Fungicide",
                                          insecticide = "Insecticide"))

theme_ice <- function(base = 9) {
  theme_minimal(base_size = base) +
    theme(
      legend.position = "top",
      strip.text = element_text(face = "bold", size = base),
      strip.text.y = element_text(angle = 0),
      axis.text = element_text(size = base - 1),
      axis.title = element_text(size = base),
      panel.grid.minor = element_blank(),
      panel.spacing.x = unit(2.5, "mm"),
      legend.title = element_blank()
    )
}

build_ice_plot <- function(data_ind, data_agg, show_rug = TRUE, base = 9) {
  agg_t <- data_agg |> mutate(show_ribbon = n_obs >= MIN_N_RIBBON)
  p <- ggplot() +
    geom_line(
      data = data_ind,
      aes(x = paf_grid, y = .data[[prob_col]], group = row_id, colour = effect_type),
      linewidth = 0.15, alpha = 0.05, show.legend = FALSE
    ) +
    geom_ribbon(
      data = filter(agg_t, show_ribbon),
      aes(x = paf_grid, ymin = q_lower, ymax = q_upper, fill = effect_type),
      alpha = 0.12, show.legend = FALSE
    ) +
    geom_line(
      data = agg_t, aes(x = paf_grid, y = prob, colour = effect_type),
      linewidth = 0.9
    ) +
    geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey40",
               linewidth = 0.35) +
    facet_grid(endpoint ~ pesticide_type, labeller = p_type_lab) +
    scale_y_continuous(limits = c(0, 1), expand = expansion(mult = 0.02)) +
    scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1),
                       expand = expansion(mult = c(0, 0.02))) +
    scale_colour_manual(values = EFFECT_COLORS, labels = EFFECT_LABELS) +
    scale_fill_manual(values = EFFECT_COLORS, labels = EFFECT_LABELS) +
    labs(x = "Acute PAF", y = "Predicted probability",
         colour = "Effect type", fill = "Effect type") +
    theme_ice(base)
  if (show_rug) {
    rug_df <- data_ind |>
      group_by(row_id, pesticide_type, endpoint, effect_type) |>
      summarise(paf_observed = p_observed[1], .groups = "drop")
    p <- p + geom_rug(
      data = rug_df, aes(x = paf_observed, colour = effect_type),
      sides = "b", alpha = 0.15, length = unit(0.01, "npc"), show.legend = FALSE
    )
  }
  p
}

save_fig <- function(p, name, width, height) {
  ggsave(file.path(FIG_DIR, paste0(name, ".png")), p,
         width = width, height = height, units = "mm", dpi = DPI, bg = "white")
  ggsave(file.path(FIG_DIR, paste0(name, ".pdf")), p,
         width = width, height = height, units = "mm")
  cat("Saved", name, "\n")
}

# ----------------------------- Main figure -----------------------------------
# 6 rows (oxygen, pH, phytoplankton, microcrustacea, rotifers, insects) x 3
# pesticide types. No titles; everything is explained in the figure caption.

make_ice_figures <- function() {

  main_ind <- ind    |> filter(endpoint %in% unname(END_LABELS[MAIN_EPS]))
  main_agg <- agg    |> filter(endpoint %in% unname(END_LABELS[MAIN_EPS]))
  main_agg$endpoint <- factor(main_agg$endpoint, levels = unname(END_LABELS[MAIN_EPS]))
  main_ind$endpoint <- factor(main_ind$endpoint, levels = unname(END_LABELS[MAIN_EPS]))

  p_main <- build_ice_plot(main_ind, main_agg, show_rug = FALSE, base = 9) +
    theme(legend.key.height = unit(4, "mm"), legend.key.width = unit(10, "mm"))

  save_fig(p_main, "ice_ensemble_main", width = 180, height = 195)

  # ------------------------- Supporting figures S1-S6 ------------------------

  for (g in SUPP_GROUPS) {
    eps <- unname(END_LABELS[g$eps])
    g_ind <- ind |> filter(endpoint %in% eps)
    g_agg <- agg |> filter(endpoint %in% eps)
    g_ind$endpoint <- factor(g_ind$endpoint, levels = eps)
    g_agg$endpoint <- factor(g_agg$endpoint, levels = eps)

    p <- build_ice_plot(g_ind, g_agg, show_rug = TRUE, base = 11) +
      theme(legend.key.height = unit(4, "mm"))
    save_fig(p, paste0("ice_ensemble_suppl_", g$id),
             width = 180, height = 40 * length(eps) + 38)
  }
}

# --------------------- Imidacloprid case-study figure ------------------------
# Requires `imi_results` (section 10 of ensemble.R); if it is not in memory it
# is recomputed from the training set with the ensemble member helpers.

make_case_figure <- function() {

  if (!exists("imi_results", envir = globalenv())) {
    stop("imi_results not found: run section 10 of R/models3/ensemble.R first ",
         "(or source it) before producing the case-study figure.")
  }

  imi_lab <- imi_results |>
    mutate(endpoint = factor(unname(END_LABELS[endpoint]),
                             levels = rev(unname(END_LABELS[CASE_ORDER]))),
           effect_type = factor(effect_type, levels = EFFECT_LEVELS)) |>
    filter(abs(paf_acute - 0.25) < 1e-9) |>
    select(endpoint, effect_type, p_class0, p_class1, p_effect) |>
    pivot_longer(c(p_class0, p_class1, p_effect),
                 names_to = "class", values_to = "prob") |>
    mutate(class = factor(
      case_when(class == "p_class0" ~ "No effect",
                class == "p_class1" ~ "Slight effect",
                .default = "Severe effect"),
      levels = c("No effect", "Slight effect", "Severe effect")))

  p_case <- ggplot(imi_lab, aes(prob, endpoint, fill = class)) +
    geom_col(width = 0.75, colour = "grey25", linewidth = 0.1) +
    facet_grid(. ~ effect_type, labeller = labeller(
      effect_type = EFFECT_LABELS)) +
    scale_x_continuous(limits = c(0, NA), breaks = c(0, 0.25, 0.5, 0.75),
                       expand = expansion(mult = c(0, 0.02))) +
    scale_fill_manual(values = CLASS_COLORS) +
    labs(x = "Predicted probability", y = NULL, fill = "Predicted class") +
    theme_minimal(base_size = 9) +
    theme(
      legend.position = "top",
      strip.text = element_text(face = "bold"),
      axis.text.y = element_text(size = 8),
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank(),
      legend.title = element_text(size = 9)
    )

  save_fig(p_case, "imidacloprid_case_study_paf25", width = 180, height = 200)

  # Case-study numbers at acute PAF = 0.25 for the results text
  cat("\n--- Case study at acute PAF = 0.25 ---\n")
  imi_tab <- imi_results |>
    filter(abs(paf_acute - 0.25) < 1e-9) |>
    mutate(endpoint = unname(END_LABELS[endpoint])) |>
    arrange(match(endpoint, unname(END_LABELS[CASE_ORDER]))) |>
    select(endpoint, effect_type, p_class0, p_class1, p_effect)
  print(as.data.frame(imi_tab), digits = 2, row.names = FALSE)
  write.csv(imi_tab, file.path("exports", "imidacloprid_case_study_paf25.csv"),
            row.names = FALSE)
}

if (FIG_MODE != "case") make_ice_figures()
if (FIG_MODE != "ice")  make_case_figure()
