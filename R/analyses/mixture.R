# ── Baseline model for pesticide mixtures ─────────────────────────────────────
# Implements the mixture baseline described in
# manuscript/COSMIX_mixture_baseline_methods.docx:
#
#   - Concentration addition (CA) within groups of pesticides sharing a toxic
#     mode of action (TMoA), defined on the CONCENTRATION scale: given the
#     single-pesticide curve s_ik(c) of reaching threshold k, C_ik(q) is the
#     concentration at which pesticide i alone reaches probability q, and the
#     group probability q_g solves sum_i c_i / C_ik(q_g) = 1 with all
#     quantities in µg/L. The paf axis of the ensemble (its exposure feature,
#     min-max scaled to 0-1) is converted to/from µg/L with each pesticide's
#     acute SSD parameters (mu_log10_mg_L_acute, sd_log10_acute, from
#     cosmix.data::cosmix_cases), since paf_acute is a monotone re-expression
#     of the concentration and CA is only valid on the concentration scale.
#   - Independent action (IA) across TMoA groups: S_k = 1 - prod_g(1 - q_gk).
#   - Three ordered effect classes (0 = no effect, 1 = slight, 2 = clear):
#     s1 = P(Y>=1), s2 = P(Y>=2), combined per threshold, then
#     P(Y=0) = 1 - S1, P(Y=1) = S1 - S2, P(Y=2) = S2.
#
# Single-pesticide curves s_ik come from the COSMIX ensemble, evaluated over
# a concentration grid (µg/L) that is mapped to the ensemble's exposure
# feature paf_acute with the acute SSD of each pesticide. All curves needed
# for a set of scenarios are predicted once, in batches; the CA/IA step is
# then pure arithmetic on those curves. No parameters are estimated from
# mixture outcomes.
#
# Runtime is dominated by the Gower kNN member (~1.5 ms per row): about
# n_scenarios x n_pesticides x n_grid rows in total (~1 min for the dummy
# case study below).
#
# The mixture logic itself is plain R (no box modules); box is used only to
# load the existing cosmix ensemble via ensemble_setup.R.

# ── 1) Ensemble and data ──────────────────────────────────────────────────────
source("R/analyses/ensemble_setup.R")
library(dplyr)
library(tidyr)

# Columns that vary within a scenario (varied by the mixture model / case study)
SCENARIO_COLS <- c("paf_acute", "endpoint", "endpoint_group", "effect_type",
                   "effect_class")

# Pesticide identity columns (the only ones that differ between the
# single-pesticide predictions under a fixed scenario)
PESTICIDE_COLS <- c("pesticide", "pesticide_tmoa", "pesticide_tmoa_group",
                    "pesticide_type", "pesticide_log_henry",
                    "pesticide_log_koc", "pesticide_log_kow")

# ── paf <-> concentration conversions (acute SSD per pesticide) ───────────────
# The ensemble's exposure feature is paf_acute = pnorm(log10(c_ug_L / 1e3),
# mu, sd) with the acute SSD parameters of each pesticide, afterwards min-max
# scaled with the training range. Conversions go through the raw SSD
# probability and that range, so both maps are exact inverses.

SSD_PARAMS <- cosmix.data::cosmix_cases |>
  dplyr::distinct(pesticide, mu_log10_mg_L_acute, sd_log10_acute)

# Training min/max of the RAW paf_acute (the min-max scaling parameters)
PAF_RANGE <- vapply(
  list(min = min, max = max),
  \(f) f(stats::pnorm(log10(cosmix$data_train_raw$concentration_ug_L / 1e3),
                      SSD_PARAMS$mu_log10_mg_L_acute[
                        match(cosmix$data_train_raw$pesticide, SSD_PARAMS$pesticide)],
                      SSD_PARAMS$sd_log10_acute[
                        match(cosmix$data_train_raw$pesticide, SSD_PARAMS$pesticide)]),
         na.rm = TRUE),
  numeric(1)
)

#' concentration in µg/L -> raw SSD probability -> paf (scaled 0-1 feature)
conc_to_paf <- function(pesticide, conc) {
  p <- SSD_PARAMS[match(pesticide, SSD_PARAMS$pesticide), ]
  raw <- stats::pnorm(log10(conc / 1e3), p$mu_log10_mg_L_acute, p$sd_log10_acute)
  (raw - PAF_RANGE[1]) / (PAF_RANGE[2] - PAF_RANGE[1])
}

#' paf (scaled 0-1 feature) -> raw SSD probability -> concentration in µg/L
paf_to_conc <- function(pesticide, paf) {
  p <- SSD_PARAMS[match(pesticide, SSD_PARAMS$pesticide), ]
  raw <- stats::qnorm(paf * (PAF_RANGE[2] - PAF_RANGE[1]) + PAF_RANGE[1],
                      p$mu_log10_mg_L_acute, p$sd_log10_acute)
  1e3 * 10^raw
}

# Sanity check: the conversions reproduce the pipeline's paf_acute exactly
stopifnot(all(abs(
  conc_to_paf(cosmix$data_train_raw$pesticide,
              cosmix$data_train_raw$concentration_ug_L) -
  cosmix$data_train$paf_acute
) < 1e-10, na.rm = TRUE))

# Sanity check: the inverse conversion recovers the raw concentrations
# (relative tolerance: concentrations span several orders of magnitude)
conc_back <- paf_to_conc(cosmix$data_train_raw$pesticide, cosmix$data_train$paf_acute)
stopifnot(all(
  abs(conc_back - cosmix$data_train_raw$concentration_ug_L) /
    pmax(abs(cosmix$data_train_raw$concentration_ug_L), 1e-12) < 1e-6,
  na.rm = TRUE
))
rm(conc_back)


# ── 2) Single-pesticide curves from the ensemble ──────────────────────────────

#' Representative covariate profile of each pesticide.
#'
#' First training row of each pesticide (same convention as the
#' single-pesticide case studies in ensemble.R), pesticide identity block only.
pesticide_profiles <- function(pesticides) {
  data_train |>
    filter(pesticide %in% pesticides) |>
    group_by(pesticide) |>
    slice(1) |>
    ungroup() |>
    select(all_of(PESTICIDE_COLS))
}

#' Ensemble probabilities in chunks, with progress messages.
predict_in_chunks <- function(df, chunk_size = 5000) {
  chunks <- split(seq_len(nrow(df)), ceiling(seq_len(nrow(df)) / chunk_size))
  P <- lapply(seq_along(chunks), \(j) {
    message(sprintf("  ensemble chunk %d/%d (%d rows)",
                    j, length(chunks), length(chunks[[j]])))
    ensemble$predict_proba(df[chunks[[j]], , drop = FALSE])
  })
  do.call(rbind, P)
}

#' Single-pesticide threshold curves s1(c) = P(Y>=1) and s2(c) = P(Y=2) for
#' every pesticide x scenario combination, predicted in one batched pass.
#'
#' `scenarios` is a data frame of fixed experimental conditions (endpoint,
#' endpoint_group, effect_type, hydrology, ...), one row per scenario.
#' Returns a long data frame with columns scenario_id (row of `scenarios`),
#' pesticide, c (µg/L), s1_raw, s2_raw and the monotone versions s1, s2
#' (running maximum along c, a smoothing of the ensemble's wiggles that
#' guarantees invertible curves, as CA requires).
#'
#' The grid of each pesticide is equally spaced on its raw acute-SSD
#' probability scale and mapped to µg/L, so it covers the pesticide's whole
#' meaningful concentration range.
threshold_curves <- function(pesticides, scenarios, n_grid = 200) {
  pesticides <- unique(pesticides)
  missing <- setdiff(pesticides, intersect(SSD_PARAMS$pesticide, data_train$pesticide))
  if (length(missing) > 0) {
    stop("No SSD parameters or training profile for: ",
         paste(missing, collapse = ", "))
  }

  grid <- bind_rows(lapply(pesticides, \(p) {
    s <- SSD_PARAMS[SSD_PARAMS$pesticide == p, ]
    raw <- seq(1e-4, 1 - 1e-4, length.out = n_grid)
    conc <- 1e3 * 10^stats::qnorm(raw, s$mu_log10_mg_L_acute, s$sd_log10_acute)
    tibble(pesticide = p, c = conc, paf_acute = conc_to_paf(p, conc))
  }))

  df <- scenarios |>
    select(-any_of(c(PESTICIDE_COLS, "paf_acute", "effect_class"))) |>
    mutate(scenario_id = row_number()) |>
    cross_join(grid) |>
    left_join(pesticide_profiles(pesticides), by = "pesticide") |>
    mutate(effect_class = factor("0", levels = y_levels))

  message(sprintf("Predicting %d curves (%d rows)",
                  nrow(scenarios) * length(pesticides), nrow(df)))
  P <- predict_in_chunks(df[, names(data_train)])

  df |>
    transmute(scenario_id, pesticide, c,
              s1_raw = P[, "1"] + P[, "2"],
              s2_raw = P[, "2"]) |>
    arrange(scenario_id, pesticide, c) |>
    group_by(scenario_id, pesticide) |>
    mutate(s1 = cummax(s1_raw), s2 = cummax(s2_raw)) |>
    ungroup()
}


# ── 3) Concentration addition within a TMoA group ─────────────────────────────

#' CA probability for one TMoA group and one threshold.
#'
#' `curves` is a named list (by pesticide) of threshold curves (columns c and
#' `k`), `conc` a named vector of component concentrations in µg/L. Solves
#' sum_i c_i / C_ik(q) = 1 by bisection on the common supported probability
#' interval [L, U], with L = max_i s_ik(c_min) and U = min_i s_ik(c_max).
#' C_ik(q) is read off the curve by linear interpolation.
#'
#' Out-of-range mixtures are clamped to L or U (flat extrapolation, the same
#' rule used for single-member groups). Returns list(q, clamped); q is NA
#' only when the members' curves share no supported probability range.
ca_group_q <- function(curves, conc, k) {
  stopifnot(setequal(names(curves), names(conc)))
  conc <- conc[names(curves)]
  C_of_q <- function(q) {
    vapply(curves, \(cv) stats::approx(cv[[k]], cv$c, xout = q,
                                       ties = "ordered", rule = 1)$y,
           numeric(1))
  }
  f <- function(q) sum(conc / C_of_q(q)) - 1

  L <- max(vapply(curves, \(cv) cv[[k]][1], numeric(1)))
  U <- min(vapply(curves, \(cv) cv[[k]][nrow(cv)], numeric(1)))
  if (L >= U) return(list(q = NA_real_, clamped = FALSE))
  if (f(L) <= 0) return(list(q = L, clamped = TRUE))
  if (f(U) >= 0) return(list(q = U, clamped = TRUE))

  lo <- L; hi <- U
  for (i in 1:50) {
    mid <- (lo + hi) / 2
    if (f(mid) > 0) lo <- mid else hi <- mid
  }
  list(q = (lo + hi) / 2, clamped = FALSE)
}


# ── 4) Mixture prediction ─────────────────────────────────────────────────────

profile_tmoa <- function(pesticides) {
  prof <- pesticide_profiles(pesticides)
  prof$pesticide_tmoa[match(pesticides, prof$pesticide)]
}

#' Mixture prediction for ONE scenario from precomputed curves.
#'
#' `mixture`: data frame with columns pesticide, concentration_ug_L.
#' `curves`: named list (by pesticide) of that scenario's threshold curves.
#' Returns a 1-row data frame with S1 = P(Y >= 1), S2 = P(Y = 2), the three
#' class probabilities and diagnostics.
mixture_predict_one <- function(mixture, curves) {
  tmoa <- profile_tmoa(mixture$pesticide)
  conc <- setNames(mixture$concentration_ug_L, mixture$pesticide)
  groups <- split(mixture$pesticide, tmoa)

  res <- lapply(c("s1", "s2"), \(k) {
    lapply(groups, \(members) {
      if (length(members) == 1) {
        cv <- curves[[members]]
        list(q = stats::approx(cv$c, cv[[k]], xout = conc[[members]],
                               ties = "ordered", rule = 2)$y,
             clamped = conc[[members]] < min(cv$c) || conc[[members]] > max(cv$c))
      } else {
        ca_group_q(curves[members], conc[members], k)
      }
    })
  })
  names(res) <- c("s1", "s2")
  q <- lapply(res, \(r) vapply(r, `[[`, numeric(1), "q"))

  # IA across TMoA groups, per threshold
  S <- vapply(q, \(qk) 1 - prod(1 - qk[!is.na(qk)]), numeric(1))
  S1 <- S[["s1"]]
  S2 <- min(S[["s2"]], S1)  # coherence: S1 >= S2

  data.frame(
    S1 = S1, S2 = S2,
    p_no_effect   = 1 - S1,
    p_slight      = S1 - S2,
    p_clear       = S2,
    n_groups      = length(groups),
    n_unsupported = sum(is.na(unlist(q))),
    n_clamped     = sum(vapply(unlist(res, recursive = FALSE), `[[`,
                               logical(1), "clamped"))
  )
}

#' Mixture prediction for a set of scenarios.
#'
#' Computes all single-pesticide curves once (batched ensemble call) and then
#' applies CA/IA per scenario. Returns `scenarios`' identifying columns
#' bound to the mixture predictions.
mixture_predict <- function(mixture, scenarios, n_grid = 200,
                            id_cols = c("endpoint", "endpoint_group", "effect_type")) {
  curves <- threshold_curves(mixture$pesticide, scenarios, n_grid = n_grid)
  curves_by_scen <- split(curves, curves$scenario_id)

  out <- bind_rows(lapply(seq_len(nrow(scenarios)), \(i) {
    cv <- curves_by_scen[[as.character(i)]]
    mixture_predict_one(mixture, split(cv, cv$pesticide))
  }))

  if (any(out$n_unsupported > 0)) {
    warning(sum(out$n_unsupported > 0), " scenario(s) with TMoA groups whose ",
            "curves share no supported probability range; S computed over ",
            "supported groups only (see n_unsupported).")
  }
  bind_cols(scenarios[, id_cols], out)
}


# ── 5) Case study: provisional mixture ────────────────────────────────────────
# Three frequent pesticides in the training data, at their median observed
# concentration (training data):
#   lambda-cyhalothrin (sodium channel modulator)     0.05 ug/L  (n = 390)
#   cypermethrin       (sodium channel modulator)     0.14 ug/L  (n = 220)
#   atrazine           (photosynthesis inhibitor)        69 ug/L  (n = 463)
# The two pyrethroids share a TMoA (concentration addition within the group)
# and the group is combined with atrazine by independent action.

case_mixture <- data.frame(
  pesticide = c("lambda-cyhalothrin", "cypermethrin", "atrazine"),
  concentration_ug_L = c(0.05, 0.14, 69)
)

reference_row <- data_train |>
  filter(pesticide == "chlorpyrifos") |>
  slice(1)

scenarios <- data_train |>
  distinct(endpoint, endpoint_group) |>
  cross_join(tibble(effect_type = c("direct", "indirect"))) |>
  cross_join(
    reference_row |>
      select(-all_of(c(SCENARIO_COLS, PESTICIDE_COLS)))
  )

mix_results <- mixture_predict(case_mixture, scenarios)

print(as.data.frame(mix_results), row.names = FALSE, digits = 3)


# ── 6) Case-study figure ──────────────────────────────────────────────────────
# Same conventions as the single-pesticide case-study figures in ensemble.R
# (section 15): stacked class probabilities per endpoint, faceted by effect
# type, community endpoints replaced by a grey "not biologically relevant"
# band under Increase.

FIG_DIR <- "manuscript/figures"
DPI <- 300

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
CASE_ORDER <- c("oxygen", "ph", "nutrients", "decomposition", "clorophyll_a",
                "phytoplankton", "periphyton", "macrophytes", "phytoplankton_comm",
                "microcrustacea", "rotifers", "other_zooplankton_taxa",
                "zooplankton_comm", "insecta", "macrocrustacea", "molluscs",
                "other_macroinvertebrate_taxa", "macroinvertebrates_comm",
                "fish_and_tadpoles")
COMMUNITY_EPS <- c("phytoplankton_comm", "zooplankton_comm",
                   "macroinvertebrates_comm")
EFFECT_LEVELS <- c("direct", "indirect")
EFFECT_LABELS <- c(direct = "Decrease", indirect = "Increase")
CLASS_COLORS  <- c("No effect" = "grey85", "Slight effect" = "#FDB863",
                   "Severe effect" = "#C13639")

make_mixture_figure <- function(mix_results) {
  case_lab <- mix_results |>
    mutate(endpoint = factor(unname(END_LABELS[endpoint]),
                             levels = rev(unname(END_LABELS[CASE_ORDER]))),
           effect_type = factor(effect_type, levels = EFFECT_LEVELS)) |>
    select(endpoint, effect_type, p_no_effect, p_slight, p_clear) |>
    pivot_longer(c(p_no_effect, p_slight, p_clear),
                 names_to = "class", values_to = "prob") |>
    mutate(class = factor(
      case_when(class == "p_no_effect" ~ "No effect",
                class == "p_slight"    ~ "Slight effect",
                .default = "Severe effect"),
      levels = c("No effect", "Slight effect", "Severe effect")))

  # Replace the biologically irrelevant Increase bars of the community
  # endpoints by a grey band with a note (rows kept for panel alignment).
  excl_rows <- case_lab |>
    filter(endpoint %in% unname(END_LABELS[COMMUNITY_EPS]),
           effect_type == "indirect") |>
    distinct(endpoint, effect_type)
  case_bars <- case_lab |>
    dplyr::anti_join(excl_rows, by = c("endpoint", "effect_type"))
  excl_rows$x_mid <- max(case_bars$prob) / 2

  p <- ggplot(case_lab, aes(prob, endpoint, fill = class)) +
    geom_col(data = case_bars,
             width = 0.75, colour = "grey25", linewidth = 0.1) +
    geom_rect(data = excl_rows,
              aes(ymin = as.numeric(endpoint) - 0.5,
                  ymax = as.numeric(endpoint) + 0.5),
              xmin = -Inf, xmax = Inf, fill = "grey93",
              inherit.aes = FALSE) +
    geom_text(data = excl_rows,
              aes(x = x_mid, y = endpoint),
              label = "N/D",
              size = 2.4, colour = "grey30", lineheight = 0.9,
              inherit.aes = FALSE) +
    facet_grid(. ~ effect_type, labeller = labeller(
      effect_type = EFFECT_LABELS)) +
    scale_y_discrete(limits = levels(case_lab$endpoint)) +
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

  ggsave(file.path(FIG_DIR, "mixture_case_study.png"), p,
         width = 180, height = 200, units = "mm", dpi = DPI, bg = "white")
  ggsave(file.path(FIG_DIR, "mixture_case_study.pdf"), p,
         width = 180, height = 200, units = "mm")
  cat("Saved mixture_case_study\n")
  p
}

p_mixture <- make_mixture_figure(mix_results)
