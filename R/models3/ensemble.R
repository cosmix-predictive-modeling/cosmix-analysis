source("R/models3/ensemble_setup.R")

# ── Evaluation ────────────────────────────────────────────────────────────────
# The test set is used from here on, and only here.

probs <- ensemble$predict_proba(data_test)
y     <- data_test$effect_class

# Test report: all metrics + both confusion matrices (ternary and binary).
cosmix$evaluation$evaluate_predictions(probs, y)

idx_direct <- data_test$effect_type == "direct"
cosmix$evaluation$evaluate_predictions(probs[idx_direct, ],  y[idx_direct])
cosmix$evaluation$evaluate_predictions(probs[!idx_direct, ], y[!idx_direct])


# ── 8) Permutation importance ────────────────────────────────────────────────
# Same procedure as models3/catboost.R, section 13, applied to the ensemble:
# accuracy drop when a feature is randomly shuffled in the test set. Shuffling
# a feature also shuffles all features nested within it (less granular
# encodings, see cosmix$permute_feature) with the same permutation.
# B repetitions per feature; importance = baseline accuracy - permuted accuracy.

library(ggplot2)

B <- 25
baseline <- mean(ensemble$predict(data_test) == data_test$effect_class)

perm_imp <- do.call(
  rbind,
  lapply(x_cols, function(f) {
    drops <- replicate(B, {
      perm_df <- cosmix$permute_feature(data_test, f)
      baseline - mean(ensemble$predict(perm_df) == perm_df$effect_class)
    })
    data.frame(feature = f, drop = drops)
  })
)

perm_sum <- aggregate(drop ~ feature, perm_imp,
                      function(d) c(mean = mean(d), sd = sd(d)))
perm_sum <- data.frame(
  feature   = perm_sum$feature,
  mean_drop = perm_sum$drop[, "mean"],
  sd_drop   = perm_sum$drop[, "sd"],
  se_drop   = perm_sum$drop[, "sd"] / sqrt(B)
)
feature_labels <- c(
  pesticide = "Pesticide", pesticide_tmoa = "Pesticide TMOA",
  pesticide_tmoa_group = "Pesticide TMOA group",
  pesticide_type = "Pesticide type",
  pesticide_log_henry = "Pesticide log Henry",
  pesticide_log_koc = "Pesticide log Koc",
  pesticide_log_kow = "Pesticide log Kow",
  endpoint = "Endpoint", endpoint_group = "Endpoint group",
  effect_type = "Effect type", paf_acute = "PAF acute",
  log_dt50 = "log DT50", n_applications = "N applications",
  hydrology = "Hydrology", exposure_type = "Exposure type",
  climate = "Climate", sediment = "Sediment"
)
perm_sum$label <- feature_labels[perm_sum$feature]
perm_sum$label <- reorder(perm_sum$label, perm_sum$mean_drop)
print(perm_sum[order(-perm_sum$mean_drop), ], row.names = FALSE)

p_perm <- ggplot(perm_sum, aes(mean_drop, label)) +
  geom_col(fill = "grey25") +
  geom_errorbar(aes(xmin = mean_drop - se_drop, xmax = mean_drop + se_drop),
                orientation = "y", width = 0.25, linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "solid", colour = "grey40") +
  geom_vline(xintercept = 2 * sqrt(baseline * (1 - baseline) / nrow(data_test)),
             linetype = "dashed", colour = "grey40") +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.1)), labels = scales::percent) +
  labs(
    title = "Ensemble permutation importance",
    subtitle = paste0(
      "Mean \u00b1 sd drop over ", B, " permutations",
      "\nBaseline accuracy = ", sprintf("%.3f", baseline)
    ),
    x = "Drop in accuracy", y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(colour = "grey30"),
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(size = 11),
    axis.title.x = element_text(size = 11)
  )
p_perm

ggsave("figures/ensemble_permutation_importance.png", p_perm,
       width = 175, height = 110, units = "mm", dpi = 300, bg = "white")
ggsave("figures/ensemble_permutation_importance.pdf", p_perm,
       width = 175, height = 110, units = "mm")


# ── 9) ICE curves for the ensemble ───────────────────────────────────────────
# Same pipeline as R/plots/ice_catboost_predictions.R + ice_catboost_plots.R,
# with the ensemble as the predictor. For every observation in the pooled
# train+test reference set, class probabilities are predicted while varying
# the acute PAF (paf_acute, itself a fraction bounded in [0, 1]) over a
# common grid in [0, 1]; all other predictors are held at their observed
# values. Output: exports/ice_ensemble_predictions_<STAMP>.rds and faceted
# figures in exports/ice_figures_ensemble.

# --------------------- 9a) Reference set (train + test) ---------------------
# Pool train and test, group by every predictor except the concentration
# (paf_acute), and keep one representative observation per unique combination.
# The ICE grid then varies paf_acute from 0 to 1 for each representative while
# all other predictors stay at their observed values.

box::use(
  dplyr[group_by, across, all_of, slice_sample, ungroup, n_distinct, .data]
)

ref_df <- rbind(
  transform(data_train, split = "train"),
  transform(data_test,  split = "test")
)
cov_cols <- setdiff(names(ref_df), c("paf_acute", "split"))
set.seed(840)
ref_df <- ref_df |>
  group_by(dplyr::across(dplyr::all_of(cov_cols))) |>
  slice_sample(n = 1) |>
  ungroup()
ref_df$row_id <- paste(ref_df$split, seq_len(nrow(ref_df)), sep = "_")

cat(sprintf(
  "Reference set: %d observations (one per unique covariate combination; %d train, %d test)\n",
  nrow(ref_df),
  sum(ref_df$split == "train"), sum(ref_df$split == "test")
))

# --------------------- 9b) ICE grid and predictions --------------------------

GRID_N    <- 51         # grid size, includes endpoints 0 and 1
PROB_TOL  <- 1e-6
ICE_OUT   <- sprintf("exports/ice_ensemble_predictions_%s.rds", format(Sys.Date(), "%Y%m%d"))

paf_grid <- seq(0, 1, length.out = GRID_N)
n_obs    <- nrow(ref_df)

ice <- ref_df[rep(seq_len(n_obs), times = GRID_N), , drop = FALSE]
ice$paf_grid   <- rep(paf_grid, each = n_obs)
ice$p_observed <- rep(ref_df$paf_acute, times = GRID_N)
ice$p_0 <- NA_real_; ice$p_1 <- NA_real_; ice$p_2 <- NA_real_

# One ensemble prediction per grid point: copy of the reference frame with
# paf_acute fixed to the grid value, everything else at observed values.
for (j in seq_along(paf_grid)) {
  df_g       <- ref_df[, c(y_col, x_cols), drop = FALSE]
  df_g$paf_acute <- paf_grid[j]
  P          <- ensemble$predict_proba(df_g)
  idx_row    <- (j - 1L) * n_obs + seq_len(n_obs)
  ice$p_0[idx_row] <- P[, "0"]
  ice$p_1[idx_row] <- P[, "1"]
  ice$p_2[idx_row] <- P[, "2"]
  cat(sprintf("  grid point %d/%d done\n", j, GRID_N))
}

# Flag invalid scenarios explicitly (non-finite probabilities or probabilities
# not summing to 1). They are kept in the output so any exclusion is visible.
p_sum <- ice$p_0 + ice$p_1 + ice$p_2
ice$valid <- is.finite(p_sum) & abs(p_sum - 1) <= PROB_TOL &
  is.finite(ice$p_0) & is.finite(ice$p_1) & is.finite(ice$p_2)
if (sum(!ice$valid) > 0) {
  warning(sprintf("%d (observation x grid point) scenarios invalid; flagged via `valid = FALSE`",
                  sum(!ice$valid)))
} else {
  cat("All scenarios valid: probabilities finite and summing to 1.\n")
}

ice$effect_class <- factor(ice$effect_class, levels = y_levels)
saveRDS(ice, ICE_OUT)
cat(sprintf("Saved %s (%.1f MB)\n", ICE_OUT, file.size(ICE_OUT) / 1e6))

# --------------------- 9c) Aggregation and plots -----------------------------
# Same aggregation and figure layout as ice_catboost_plots.R: mean and 10-90%
# quantile band per pesticide_type x endpoint x effect_type, paginated over
# endpoints, PDF + PNG.

TARGET_CLASS       <- "2"
QUANTILES          <- c(lower = 0.10, upper = 0.90)
MIN_N_RIBBON       <- 20
ENDPOINTS_PER_PAGE <- 3
PLOT_DIR           <- "exports/ice_figures_ensemble"
DPI                <- 300

CLASS_LABELS <- c("0" = "No effect", "1" = "Slight effect", "2" = "Effect")
EFFECT_COLORS <- c(direct = "#D55E00", indirect = "#0072B2")
P_TYPE_LEVELS <- c("herbicide", "fungicide", "insecticide")
EFFECT_LEVELS <- c("direct", "indirect")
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

ice$endpoint <- unname(END_LABELS[ice$endpoint])

box::use(
  dplyr[group_by, summarise, ungroup, n_distinct, .data],
  ggplot2[geom_ribbon, geom_rug, facet_grid, scale_y_continuous,
          scale_color_manual, scale_fill_manual, unit]
)

agg <- ice |>
  dplyr::filter(valid) |>
  group_by(pesticide_type, endpoint, effect_type, paf_grid) |>
  summarise(
    prob         = mean(.data[[paste0("p_", TARGET_CLASS)]]),
    q_lower      = quantile(.data[[paste0("p_", TARGET_CLASS)]], QUANTILES[["lower"]]),
    q_upper      = quantile(.data[[paste0("p_", TARGET_CLASS)]], QUANTILES[["upper"]]),
    n_obs        = n_distinct(row_id),
    n_pesticides = n_distinct(pesticide),
    n_combinations = n_distinct(row_id),
    .groups = "drop"
  ) |>
  arrange(paf_grid, .by_group = TRUE)

group_meta <- ice |>
  dplyr::filter(valid) |>
  group_by(pesticide_type, endpoint, effect_type) |>
  summarise(
    n_obs        = n_distinct(row_id),
    n_pesticides = n_distinct(pesticide),
    n_combinations = n_distinct(row_id),
    paf_min      = min(p_observed, na.rm = TRUE),
    paf_max      = max(p_observed, na.rm = TRUE),
    .groups = "drop"
  )

build_ice_plot <- function(data_ind, data_agg, data_rug,
                           show_ribbon = TRUE, min_n_ribbon = MIN_N_RIBBON) {
  prob_col <- paste0("p_", TARGET_CLASS)
  agg_t <- data_agg |>
    dplyr::mutate(show_ribbon = show_ribbon & n_obs >= min_n_ribbon)

  ggplot() +
    geom_line(
      data = data_ind, aes(x = paf_grid, y = .data[[prob_col]], group = row_id, color = effect_type),
      linewidth = 0.15, alpha = 0.05, show.legend = FALSE
    ) +
    geom_ribbon(
      data = dplyr::filter(agg_t, show_ribbon),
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
    geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey40",
               linewidth = 0.4) +
    facet_grid(endpoint ~ pesticide_type) +
    scale_y_continuous(limits = c(0, 1)) +
    scale_color_manual(values = EFFECT_COLORS) +
    scale_fill_manual(values = EFFECT_COLORS) +
    labs(
      title    = sprintf("Ensemble ICE curves: predicted probability of '%s' vs acute PAF",
                         CLASS_LABELS[TARGET_CLASS]),
      subtitle = "Thin lines: individual scenarios. Thick lines: unweighted mean over observed scenarios.",
      x = "Acute PAF", y = "Predicted probability",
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
}

caption_text <- paste0(
  strwrap(paste(
    "Ensemble model (probability average of CatBoost, random forest, kNN, neural network and LASSO).",
    "Mean and quantile band computed with equal weight per observation (mean over observed scenarios).",
    "The band shows the spread of predictions across scenarios, not a confidence interval or model uncertainty.",
    "Rug ticks show observed acute PAF values; curves beyond them may involve extrapolation:",
    "the marginal PAF range does not guarantee support for all predictor combinations.",
    sprintf("Groups with fewer than %d observations have no quantile band.", MIN_N_RIBBON)
  ), width = 130),
  collapse = "\n"
)

if (!dir.exists(PLOT_DIR)) dir.create(PLOT_DIR, recursive = TRUE)

rug_df <- ice |>
  dplyr::filter(valid) |>
  group_by(row_id) |>
  summarise(
    paf_observed   = p_observed[1],
    pesticide_type = pesticide_type[1],
    endpoint       = endpoint[1],
    effect_type    = effect_type[1],
    .groups = "drop"
  )

ind <- ice |> dplyr::filter(valid)

ind$pesticide_type      <- factor(ind$pesticide_type,      levels = P_TYPE_LEVELS)
ind$effect_type         <- factor(ind$effect_type,         levels = EFFECT_LEVELS)
agg$pesticide_type      <- factor(agg$pesticide_type,      levels = P_TYPE_LEVELS)
agg$effect_type         <- factor(agg$effect_type,         levels = EFFECT_LEVELS)
rug_df$pesticide_type   <- factor(rug_df$pesticide_type,   levels = P_TYPE_LEVELS)
rug_df$effect_type      <- factor(rug_df$effect_type,      levels = EFFECT_LEVELS)

endpoints <- sort(unique(agg$endpoint))
n_pages   <- ceiling(length(endpoints) / ENDPOINTS_PER_PAGE)

for (pg in seq_len(n_pages)) {
  eps <- endpoints[((pg - 1L) * ENDPOINTS_PER_PAGE + 1L):min(pg * ENDPOINTS_PER_PAGE, length(endpoints))]

  ind_pg <- ind    |> dplyr::filter(endpoint %in% eps)
  agg_pg <- agg    |> dplyr::filter(endpoint %in% eps)
  rug_pg <- rug_df |> dplyr::filter(endpoint %in% eps)

  p <- build_ice_plot(ind_pg, agg_pg, rug_pg) +
    labs(caption = caption_text)

  base <- file.path(PLOT_DIR, sprintf("ice_ensemble_class%s_page%02d", TARGET_CLASS, pg))
  h_mm <- 60 * length(eps) + 45
  ggsave(paste0(base, ".pdf"), p, width = 180, height = h_mm, units = "mm")
  ggsave(paste0(base, ".png"), p, width = 180, height = h_mm,
         units = "mm", dpi = DPI, bg = "white")
  cat(sprintf("Page %d/%d: endpoints %s\n", pg, n_pages, paste(eps, collapse = ", ")))
}

write.csv(
  group_meta,
  file.path(PLOT_DIR, sprintf("ice_ensemble_class%s_group_counts.csv", TARGET_CLASS)),
  row.names = FALSE
)

cat(sprintf("Done: %d page(s) written to %s (class %s = %s)\n",
            n_pages, PLOT_DIR, TARGET_CLASS, CLASS_LABELS[TARGET_CLASS]))


# ── 10) Imidacloprid study case 

library(dplyr)
library(ggplot2)

imidacloprid_data <- data_train |>
  filter(pesticide == "imidacloprid") |>
  slice(1) |>  # Verified that this is representative
  select(-c(paf_acute, endpoint, endpoint_group, effect_class, effect_type)) |> 
  cross_join( unique(select(data_train, endpoint, endpoint_group)) ) |> 
  cross_join(tibble(paf_acute = seq(from = 0, to = 1, by = 0.01))) |>
  # The models need effect_type; imidacloprid is predicted under both
  # direct and indirect exposure. effect_class is a 3-level dummy (only
  # consumed by prepare_data, never by the predictors).
  mutate(effect_class = factor("0", levels = y_levels)) |>
  cross_join(tibble(effect_type = c("direct", "indirect")))

# catboost's proba helper labels columns with levels(prepared$y), which breaks
# with the constant dummy (a single level); replicate it with fixed names.
proba_catboost_sc <- function(df) {
  prepared <- cosmix$models$catboost$prepare_data(
    df, y_col, x_cols, factor_levels = catboost_factor_levels
  )
  pool <- cosmix$models$catboost$make_pool(prepared[, x_cols], prepared$y)
  probs <- as.matrix(catboost::catboost.predict(catboost_mod, pool, prediction_type = "Probability"))
  colnames(probs) <- y_levels
  probs
}

member_P_imi <- list(
  catboost = proba_catboost_sc(imidacloprid_data),
  rf       = proba_rf(imidacloprid_data),
  knn      = proba_knn(imidacloprid_data),
  nnet     = proba_nnet(imidacloprid_data),
  glmnet   = proba_glmnet(imidacloprid_data)
)

P_imi <- Reduce(`+`, Map(`*`, member_P_imi, w[names(member_P_imi)]))
P_imi <- P_imi / rowSums(P_imi)

imi_results <- imidacloprid_data |>
  select(-effect_class) |>
  mutate(
    p_class0        = P_imi[, "0"],
    p_class1        = P_imi[, "1"],
    p_effect        = P_imi[, "2"],
    predicted_class = y_levels[max.col(P_imi, ties.method = "first")]
  )

library(writexl)
write_xlsx(imi_results, "exports/imidacloprid_case_study_predictions.xlsx")

# ── 10b) Publication-ready plots of the imidacloprid case study ──────────────

# A) Dose-response curves: p_effect vs acute PAF per endpoint, by effect type
p_curves <- imi_results |>
  ggplot(aes(paf_acute, p_effect, colour = endpoint)) +
  geom_line(linewidth = 0.5) +
  facet_wrap(~ effect_type, nrow = 1) +
  scale_x_continuous(labels = scales::percent,
                     expand = expansion(mult = c(0, 0.05))) +
  scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0.02))) +
  scale_colour_viridis_d(option = "turbo") +
  labs(
    title = "Imidacloprid: predicted probability of effect across acute PAF",
    subtitle = paste0(
      "Ensemble prediction over the synthetic scenario grid (",
      nrow(imidacloprid_data) / 2, " scenarios \u00d7 2 effect types)"
    ),
    x = "Acute PAF",
    y = "P(effect | exposure)",
    colour = "Endpoint",
    tag = "A"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(colour = "grey30", margin = margin(b = 10)),
    strip.text = element_text(face = "bold"),
    legend.position = "bottom",
    legend.title.position = "top",
    legend.key.height = unit(3, "mm"),
    panel.grid.minor = element_blank()
  )

# B) Horizontal bars at PAF = 0.50, endpoints ordered by max p_effect
p_bars <- imi_results |>
  filter(paf_acute == 0.50) |>
  mutate(endpoint = reorder(endpoint, p_effect, FUN = max)) |>
  ggplot(aes(p_effect, endpoint, fill = effect_type)) +
  geom_col(position = "dodge", width = 0.7) +
  scale_x_continuous(limits = c(0, 1), labels = scales::percent,
                     expand = expansion(mult = c(0, 0.05))) +
  scale_fill_manual(values = c(direct = "#E15759", indirect = "#4E79A7")) +
  labs(
    title = "Imidacloprid: predicted probability of effect by endpoint",
    subtitle = "Ensemble prediction at acute PAF = 0.50, direct vs indirect exposure",
    x = "P(effect | exposure)",
    y = NULL,
    fill = "Effect type",
    tag = "B"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(colour = "grey30", margin = margin(b = 10)),
    legend.position = "top",
    legend.justification = "left",
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank()
  )

p_curves
p_bars

ggsave("figures/imidacloprid_case_study_curves.png", p_curves,
       width = 180, height = 90, units = "mm", dpi = 300, bg = "white")
ggsave("figures/imidacloprid_case_study_curves.pdf", p_curves,
       width = 180, height = 90, units = "mm")
ggsave("figures/imidacloprid_case_study_bars.png", p_bars,
       width = 180, height = 130, units = "mm", dpi = 300, bg = "white")
ggsave("figures/imidacloprid_case_study_bars.pdf", p_bars,
       width = 180, height = 130, units = "mm")


# ── 11) Test AUC breakdown by endpoint group and pesticide type ─────────────
# ROC AUC of P(class 2) against the binarized truth (class "2" vs the rest),
# computed within each endpoint_group and each pesticide_type of the test set,
# with the number of observations used to estimate each.

auc_of <- function(p2, yb) {
  n1 <- sum(yb == 1); n0 <- sum(yb == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(p2)
  (sum(r[yb == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
p2_te <- probs[, "2"]
yb01  <- as.numeric(as.character(data_test$effect_class) == "2")

group_breakdown <- function(group) {
  grp_chr <- as.character(group)
  data.frame(
    group = sort(unique(grp_chr)),
    n_obs = as.integer(table(grp_chr)[sort(unique(grp_chr))]),
    n_pos = as.integer(tapply(yb01, grp_chr, sum)[sort(unique(grp_chr))]),
    auc   = tapply(seq_along(yb01), grp_chr, function(i) auc_of(p2_te[i], yb01[i])),
    row.names = NULL
  )
}

endpoint_breakdown <- group_breakdown(data_test$endpoint_group) |>
  (\(d) d[order(-d$auc), ])()
print(endpoint_breakdown, row.names = FALSE, digits = 3)

pesticide_breakdown <- group_breakdown(data_test$pesticide_type) |>
  (\(d) d[order(-d$auc), ])()
print(pesticide_breakdown, row.names = FALSE, digits = 3)

# ── 11b) Word tables of the breakdowns ───────────────────────────────────────
# Two flextables (endpoint group / pesticide type) in a standalone .docx, in
# the same style as the tables of cosmix_main.docx: Times New Roman 12, bold
# header, centered non-first columns, caption above each table.
box::use(
  officer[read_docx, body_add_fpar, fp_text, fp_par, fpar, ftext],
  flextable[flextable, set_table_properties, colformat_double,
            body_add_flextable, font, fontsize, bold, align, padding, line_spacing]
)

fmt_breakdown <- function(d, first_label) {
  names(d)[1] <- first_label
  flextable(d) |>
    set_table_properties(layout = "autofit") |>
    colformat_double(j = "auc", digits = 3) |>
    font(fontname = "Times New Roman", part = "all") |>
    fontsize(size = 12, part = "all") |>
    bold(part = "header") |>
    align(align = "center", j = 2:4, part = "all") |>
    padding(padding = 4, part = "all") |>
    line_spacing(space = 1, part = "all")
}

TNR <- fp_text(font.family = "Times New Roman", font.size = 12)
par <- function(..., center = FALSE) {
  doc <<- body_add_fpar(doc,
    fpar(ftext(paste(..., collapse = ""), TNR),
         fp_p = if (center) fp_par(text.align = "center") else fp_par()))
}

doc <- read_docx()
par("Table 1. ROC AUC of the predicted probability of a clear effect (class 2) ",
    "on the test set, computed within each endpoint group, with the number of ",
    "observations and the number of positive (class 2) cases per group.",
    center = TRUE)
doc <- body_add_flextable(
  doc, fmt_breakdown(endpoint_breakdown, "Endpoint group"))
par("")
par("Table 2. ROC AUC of the predicted probability of a clear effect (class 2) ",
    "on the test set, computed within each pesticide type, with the number of ",
    "observations and the number of positive (class 2) cases per group.",
    center = TRUE)
doc <- body_add_flextable(
  doc, fmt_breakdown(pesticide_breakdown, "Pesticide type"))

TAB_DIR <- "exports/tables"
BRK_OUT <- file.path(TAB_DIR, sprintf("ensemble_breakdown_%s.docx",
                                      format(Sys.Date(), "%Y%m%d")))
print(doc, target = BRK_OUT)
cat("Saved", BRK_OUT, "\n")


# ── 12) Deep dive: indirect effect (binary framework) ───────────────────────
# Full evaluation of the indirect-exposure test observations. Baselines:
# majority class (accuracy) and the prevalence model (constant p_effect =
# observed prevalence, the usual reference for cross-entropy).

idx_indirect <- which(!idx_direct)
ev_ind <- cosmix$evaluation$evaluate_predictions(probs[idx_indirect, ], y[idx_indirect])
ev_ind

prevalence       <- mean(as.character(y[idx_indirect]) == "2")
bce_baseline_bits <- -(prevalence * log2(prevalence) +
                       (1 - prevalence) * log2(1 - prevalence))
cat(sprintf(
  "Baseline: majority-class accuracy = %.3f, prevalence-model CE = %.3f bits\n",
  max(prevalence, 1 - prevalence), bce_baseline_bits))


# ── 13) Effect thresholds from the mean ICE curves ──────────────────────────
# Threshold for each endpoint x effect type: the acute PAF at which
# the mean ICE curve (equal weight per observation) first reaches a predicted
# probability of effect of 0.5, linearly interpolated within the crossing grid
# interval. "n.r." (NA) if the mean curve never reaches 0.5 over the PAF range.

if (!exists("ice")) ice <- readRDS(ICE_OUT)

ice_thr <- ice |>
  dplyr::filter(valid) |>
  group_by(endpoint, effect_type, paf_grid) |>
  summarise(prob = mean(p_2), .groups = "drop") |>
  arrange(endpoint, effect_type, paf_grid) |>
  group_by(endpoint, effect_type) |>
  summarise(
    threshold = {
      p <- prob; g <- paf_grid
      hit <- which(p >= 0.5 & dplyr::lag(p) < 0.5)
      if (length(hit) == 0) NA_real_ else {
        k <- hit[1]
        g[k - 1] + (0.5 - p[k - 1]) / (p[k] - p[k - 1]) * (g[k] - g[k - 1])
      }
    },
    max_prob = max(prob),
    .groups = "drop"
  )

ice_thresholds <- ice_thr |>
  select(endpoint, effect_type, threshold, max_prob) |>
  tidyr::pivot_wider(
    names_from = effect_type,
    values_from = c(threshold, max_prob)
  ) |>
  arrange(endpoint)
print(ice_thresholds, n = Inf)
write.csv(ice_thresholds,
          file.path(PLOT_DIR, "ice_ensemble_effect_thresholds.csv"),
          row.names = FALSE)


# ── 14) Cluster bootstrap over reference_id: all metrics ─────────────────────
#
# The test cases are not independent: several observations share the same
# source study (reference_id). Simple comparisons assume independence and are
# therefore anticonservative. Here every metric is compared with a *cluster*
# bootstrap: in each replicate, references are resampled with replacement and
# each metric is recomputed from all test cases of the sampled references (for
# the training accuracy, train references are resampled and predictions are
# recomputed on their cases). B = 10,000 replicates; percentile 95% CIs for the
# pairwise differences; two-sided bootstrap p-value = 2 * min(mean(diff <= 0),
# mean(diff >= 0)).
#
# This section is self-contained: it recomputes the test predictions of every
# member plus the ensemble and derives the results table from the same
# predictions (the standalone version previously reused a precomputed results
# table from an upstream script, no longer part of the pipeline).

box::use(cosmix.data[cosmix_cases])
# Recover the reference_id of each test row: preprocess() drops it, but the
# split (seed 840) is deterministic and preserves row order (verified against
# the transformed columns of cosmix$data_test).
split_env <- new.env(parent = globalenv())
eval(parse(text = paste(readLines("R/cosmix/data/split.R"), collapse = "\n")),
     envir = split_env)
test_raw <- split_env$split(cosmix_cases)$test
stopifnot(nrow(test_raw) == nrow(data_test))
ref_test <- test_raw$reference_id

mods <- c("glmnet", "knn", "nnet", "catboost", "rf", "ensemble")
probs_all <- list(
  glmnet   = proba_glmnet(data_test),
  knn      = proba_knn(data_test),
  nnet     = proba_nnet(data_test),
  catboost = proba_catboost(data_test),
  rf       = proba_rf(data_test),
  ensemble = probs   # already computed at the top of the evaluation section
)
stopifnot(all(vapply(probs_all, function(P) identical(colnames(P), y_levels),
                     logical(1))))

bycol <- function(X, f) sapply(seq_len(ncol(X)), function(j) f(X[, j]))
y_idx   <- match(as.character(data_test$effect_class), y_levels)
yb01    <- as.numeric(as.character(data_test$effect_class) == "2")
is_dir  <- data_test$effect_type == "direct"

# ── Per-case, per-model quantities ───────────────────────────────────────────
correct3 <- sapply(probs_all, function(P) as.numeric(max.col(P) == y_idx))
correct2 <- sapply(probs_all, function(P) as.numeric((P[, "2"] > 0.5) == yb01))
p2_all    <- sapply(probs_all, function(P) P[, "2"])
preds_bin <- bycol(p2_all, \(p) as.numeric(p > 0.5))
blosses   <- bycol(p2_all, \(p) {
  p <- pmin(pmax(p, 1e-15), 1 - 1e-15)
  -(yb01 * log2(p) + (1 - yb01) * log2(1 - p))
})
tp_c <- bycol(preds_bin, \(pb) as.numeric(pb == 1 & yb01 == 1))
fp_c <- bycol(preds_bin, \(pb) as.numeric(pb == 1 & yb01 == 0))
fn_c <- bycol(preds_bin, \(pb) as.numeric(pb == 0 & yb01 == 1))

# Point-estimate AUC of P(class 2) against the binarized truth (Mann-Whitney U)
auc_of <- function(p2, yb) {
  n1 <- sum(yb == 1); n0 <- sum(yb == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(p2)
  (sum(r[yb == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# Training predictions (all six members) for acc_3_train
probs_train <- list(
  glmnet   = proba_glmnet(data_train),
  knn      = proba_knn(data_train),
  nnet     = proba_nnet(data_train),
  catboost = proba_catboost(data_train),
  rf       = proba_rf(data_train),
  ensemble = ensemble$predict_proba(data_train)
)
correct3_tr <- sapply(probs_train, function(P) as.numeric(max.col(P) == match(
  as.character(data_train$effect_class), y_levels)))

# ── Point estimates and results table ────────────────────────────────────────
point <- list(
  acc_3 = colMeans(correct3), acc_3_train = colMeans(correct3_tr),
  acc_2 = colMeans(correct2),
  acc_2_dir = colMeans(correct2[ is_dir, ]), acc_2_ind = colMeans(correct2[!is_dir, ]),
  precision = colSums(tp_c) / (colSums(tp_c) + colSums(fp_c)),
  recall    = colSums(tp_c) / (colSums(tp_c) + colSums(fn_c)),
  f1 = colSums(tp_c) / (colSums(tp_c) + 0.5 * (colSums(fp_c) + colSums(fn_c))),
  ce_bits = colMeans(blosses),
  auc = sapply(seq_along(mods), function(j) auc_of(p2_all[, j], yb01))
)
for (nm in names(point)) names(point[[nm]]) <- mods
results <- data.frame(model = mods, point)
print(results, row.names = FALSE, digits = 3)

# ── Per-reference aggregates ─────────────────────────────────────────────────
r_idx  <- match(ref_test, ref_ids <- unique(ref_test))
n_r    <- rowsum(rep(1, length(r_idx)), r_idx)[, 1]
agg_by_ref <- function(v) rowsum(v, r_idx)                  # [R x k] ref sums
ref_tr   <- cosmix$data_train_raw$reference_id
r_idx_tr <- match(ref_tr, unique(ref_tr))
n_r_tr   <- rowsum(rep(1, length(r_idx_tr)), r_idx_tr)[, 1]

# ── Replicate metrics ────────────────────────────────────────────────────────
set.seed(7412)
B    <- 1e4
C    <- stats::rmultinom(B, length(ref_ids),  rep(1 / length(ref_ids),  length(ref_ids)))
C_tr <- stats::rmultinom(B, length(unique(ref_tr)), rep(1 / length(unique(ref_tr)), length(unique(ref_tr))))
wsum <- function(S, Ct) as.matrix(t(Ct) %*% S)               # [B x k]
safe_div <- function(a, b) { b <- as.vector(b); b[b == 0] <- NA; a / b }

acc3_r   <- safe_div(wsum(agg_by_ref(correct3), C), wsum(n_r, C))
acc2_r   <- safe_div(wsum(agg_by_ref(correct2), C), wsum(n_r, C))
acc2d_r  <- safe_div(wsum(agg_by_ref(correct2 *  is_dir), C), wsum(agg_by_ref(as.numeric( is_dir)), C))
acc2i_r  <- safe_div(wsum(agg_by_ref(correct2 * !is_dir), C), wsum(agg_by_ref(as.numeric(!is_dir)), C))
ce_r     <- safe_div(wsum(agg_by_ref(blosses), C), wsum(n_r, C))
acc3tr_r <- safe_div(wsum(rowsum(correct3_tr, r_idx_tr), C_tr), wsum(n_r_tr, C_tr))
prec_r   <- safe_div(wsum(agg_by_ref(tp_c), C), wsum(agg_by_ref(tp_c), C) + wsum(agg_by_ref(fp_c), C))
rec_r    <- safe_div(wsum(agg_by_ref(tp_c), C), wsum(agg_by_ref(tp_c), C) + wsum(agg_by_ref(fn_c), C))
f1_r     <- safe_div(2 * wsum(agg_by_ref(tp_c), C),
                     2 * wsum(agg_by_ref(tp_c), C) + wsum(agg_by_ref(fp_c), C) + wsum(agg_by_ref(fn_c), C))

# AUC cannot be written as a per-observation sum, so it is recomputed from
# scratch within each replicate on the pooled cases of the sampled references.
ref_rows <- split(seq_along(r_idx), r_idx)
auc_r    <- matrix(NA_real_, B, length(mods), dimnames = list(NULL, mods))
for (b in seq_len(B)) {
  rows <- unlist(ref_rows[rep(seq_along(ref_rows), C[, b])], use.names = FALSE)
  yb_b <- yb01[rows]
  for (j in seq_along(mods)) auc_r[b, j] <- auc_of(p2_all[rows, j], yb_b)
}

boot_tables <- list(acc_3 = acc3_r, acc_3_train = acc3tr_r, acc_2 = acc2_r,
                    acc_2_dir = acc2d_r, acc_2_ind = acc2i_r, precision = prec_r,
                    recall = rec_r, f1 = f1_r, auc = auc_r, ce_bits = ce_r)
for (nm in names(boot_tables)) colnames(boot_tables[[nm]]) <- mods

lower_better <- c("ce_bits")

# ── Pairwise comparisons ─────────────────────────────────────────────────────
all_pairs <- combn(mods, 2, simplify = FALSE)
rows_grid <- tidyr::expand_grid(metric = names(boot_tables), i = seq_along(all_pairs)) |>
  dplyr::mutate(m1 = sapply(all_pairs[i], `[`, 1), m2 = sapply(all_pairs[i], `[`, 2))
res_boot <- do.call(rbind, lapply(seq_len(nrow(rows_grid)), function(k) {
  M <- boot_tables[[rows_grid$metric[k]]]
  x <- M[, rows_grid$m1[k]] - M[, rows_grid$m2[k]]
  x <- x[!is.na(x)]
  tibble::tibble(
    metric = rows_grid$metric[k], m1 = rows_grid$m1[k], m2 = rows_grid$m2[k],
    v1 = results[[rows_grid$metric[k]]][match(rows_grid$m1[k], results$model)],
    v2 = results[[rows_grid$metric[k]]][match(rows_grid$m2[k], results$model)],
    conf_low  = quantile(x, 0.025),
    conf_high = quantile(x, 0.975),
    p_value   = min(1, 2 * min(mean(x <= 0), mean(x >= 0)))
  )
})) |>
  dplyr::mutate(diff = v1 - v2, .after = v2) |>
  dplyr::mutate(significant = p_value < 0.05)

# ── Best-model summary: best model of each metric vs every other ────────────
best_mod <- sapply(names(boot_tables), function(m) {
  v <- point[[m]]
  names(v)[if (m %in% lower_better) which.min(v) else which.max(v)]
})
best_model_table <- res_boot |>
  dplyr::filter(m1 == best_mod[metric] | m2 == best_mod[metric]) |>
  dplyr::mutate(best = best_mod[metric], opponent = ifelse(m1 == best, m2, m1)) |>
  dplyr::select(metric, best, opponent, p_value, significant)
best_model_wide <- tidyr::pivot_wider(
  best_model_table, names_from = opponent, values_from = c(p_value, significant))
