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


# ── 11) Test accuracy breakdown by endpoint ─────────────────────────────────
# Ensemble accuracy (3-class) on the test set, per endpoint that composes the
# test set, with the number of observations used to estimate each accuracy.

pred_te <- ensemble$predict(data_test)
acc3 <- tapply(pred_te == data_test$effect_class, data_test$endpoint, mean)
# Binary accuracy: "effect" (class 2) vs everything else, threshold 0.5 on p_2.
pb    <- ifelse(probs[, "2"] > 0.5, "1", "0")
yb    <- ifelse(as.character(data_test$effect_class) == "2", "1", "0")
acc2  <- tapply(pb == yb, data_test$endpoint, mean)
endpoint_breakdown <- data.frame(
  endpoint        = names(acc3),
  n_obs           = as.integer(table(as.character(data_test$endpoint))[names(acc3)]),
  accuracy_3class = as.numeric(acc3),
  accuracy_2class = as.numeric(acc2)
)
endpoint_breakdown <- endpoint_breakdown[order(-endpoint_breakdown$accuracy_2class), ]
print(endpoint_breakdown, row.names = FALSE, digits = 3)
cat(sprintf("Overall test accuracy: 3-class %.3f, 2-class %.3f (n = %d)\n",
            mean(pred_te == data_test$effect_class), mean(pb == yb), nrow(data_test)))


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
