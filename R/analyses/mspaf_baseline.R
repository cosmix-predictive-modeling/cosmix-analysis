# ── Baseline model for pesticide mixtures: msPAF-level CA/IA ──────────────────
# A SIMPLER mixture baseline than R/analyses/mixture.R (which applies CA on the
# concentration scale within TMoA groups through the ensemble's own
# single-pesticide curves). Here the combination happens at the PAF level:
#
#   1) Each substance's acute PAF is computed from its ssdbuilder SSD
#      (paf_i = pnorm(log10(c_i/1e3), mu_i, sd_i), the same quantity the
#      ensemble uses as exposure feature before min-max scaling).
#   2) Within a TMoA group, the PAFs are combined with PROPER concentration
#      addition on the SSD scale with a harmonized slope (the mean log10 sd of
#      the group's SSDs, sigma_bar):
#
#         q_g = pnorm( log10( sum_i c_i / HC50_i ) / sigma_bar )
#
#      with HC50_i = 10^mu_i (mg/L). For a single substance this reduces
#      exactly to its own PAF; for the mixture it is the classical
#      toxic-unit CA formula for log-normal SSDs with a common slope.
#      (NOTE: unlike mixture.R this does NOT use the ensemble's own curves —
#      it only needs the SSD parameters and the concentrations.)
#   3) Across TMoA groups, independent action: msPAF = 1 - prod_g(1 - q_g).
#   4) The resulting msPAF is fed to the ensemble as its paf_acute feature
#      (min-max scaled with the training range, like any other value), and the
#      PESTICIDE INFORMATION IS WITHHELD: the pesticide name and the whole
#      identity block are set to the ".unseen" sentinel (categoricals) or NA
#      (numerics). All base learners then treat the row as carrying no
#      pesticide-specific information (CatBoost/RF: unseen level; kNN: name and
#      identity excluded from / maximally distant in the Gower distance; nnet:
#      UNK embedding; glmnet: unseen level + training-mean imputation).
#      The model therefore predicts from the scenario conditions and the
#      msPAF alone.
#
# Case studies: the same two ERAHUMED scenarios as the CA/IA baseline —
# Albufera lake (2023-07-17) and ditch 22 / Campets (2023-07-04) — with the
# same experimental conditions (scenarios built in mixture.R section 8: all
# 19 endpoints x {direct, indirect} on the reference chlorpyrifos mesocosm).
#
# To stay in sync with mixture.R without re-running its (expensive) case
# study, this script EVALUATES mixture.R's source up to section 5 (ensemble,
# data, TMoA / identity tables, SSDs, paf <-> concentration conversions) and
# section 9 up to the figure function definition (figure constants and
# make_mixture_figure). Sections 5-8 of mixture.R (its own curve-based
# predictions) are NOT executed.

library(dplyr)
library(tidyr)

source_lines <- readLines("R/analyses/mixture.R")
i5    <- grep("^# ── 5)", source_lines)
i9    <- grep("^# ── 9)", source_lines)
icall <- grep("^p_mixture <- make_mixture_figure", source_lines)
stopifnot(length(i5) == 1, length(i9) == 1, length(icall) == 1, i5 < i9,
          icall == length(source_lines))
eval(parse(text = paste(source_lines[seq_len(i5 - 1)], collapse = "\n")))
eval(parse(text = paste(source_lines[i9:(icall - 1)], collapse = "\n")))

# ── 1) ERAHUMED scenarios ─────────────────────────────────────────────────────
# Same 8 chemicals and concentrations as mixture.R / mixture_ditch22.R (day of
# maximum acute msPAF in each element; cw_kg_m3 x 1e6 -> ug/L).

ERAHUMED_MIXTURE_D22 <- data.frame(
  chemical_name = c("Acetamiprid", "Azoxystrobin", "Bentazone", "Cycloxydim",
                    "Cyhalofop-butyl", "Difenoconazole", "MCPA", "Penoxsulam"),
  concentration_ug_L = c(1.57835e+0, 0, 1.49992e+2, 0,
                         1.38685e-5, 0, 4.52435e+1, 4.07852e-1)
)

# Experimental conditions: identical to mixture.R section 8 (first training
# row of chlorpyrifos, all 19 endpoints x {direct, indirect}).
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

# ── 2) PAF-level CA within TMoA groups, IA across groups ─────────────────────

#' Raw acute PAF of one substance from its ssdbuilder SSD (NOT min-max scaled).
paf_ssd <- function(chemical_name, conc_ug_L) {
  p <- ssd_of(chemical_name)
  stats::pnorm(log10(conc_ug_L / 1e3), p$mu_log10_mg_L, p$sd_log10)
}

#' Concentration addition within one TMoA group, on the SSD scale with a
#' harmonized slope.
#'
#' q_g = pnorm( log10( sum_i c_i / HC50_i ) / sigma_bar ), with
#' HC50_i = 10^mu_i (mg/L) and sigma_bar = mean of the members' log10 sd.
#' Reduces to the substance's own PAF for a single-member group.
ca_group_q_mspaf <- function(chemical_names, conc_ug_L) {
  if (length(chemical_names) == 1) return(paf_ssd(chemical_names, conc_ug_L))
  ps  <- ssd_of(chemical_names)
  TU  <- conc_ug_L / 1e3 / 10^ps$mu_log10_mg_L   # toxic units, mg/L basis
  if (sum(TU) <= 0) return(0)
  sigma_bar <- mean(ps$sd_log10)
  stopifnot(sigma_bar > 0)
  stats::pnorm(log10(sum(TU)) / sigma_bar)
}

#' msPAF of a mixture: CA within TMoA groups (TMOA_TABLE), IA across groups.
#' Returns the msPAF on the raw SSD-probability scale plus the group
#' contributions (diagnostics).
mspaf_of <- function(mixture) {
  tmoa <- tmoa_of(mixture$chemical_name)
  conc <- setNames(mixture$concentration_ug_L, mixture$chemical_name)
  q_g  <- vapply(split(names(conc), tmoa), \(members) {
    ca_group_q_mspaf(members, conc[members])
  }, numeric(1))
  list(msPAF = 1 - prod(1 - q_g), group_q = q_g)
}

#' Map a raw SSD-scale probability to the ensemble's paf_acute feature scale
#' (same min-max transform as conc_to_paf in mixture.R), clamped to [0, 1].
paf_feature <- function(raw_paf) {
  pmin(pmax((raw_paf - PAF_RANGE[1]) / (PAF_RANGE[2] - PAF_RANGE[1]), 0), 1)
}

#' Prediction data frame for a mixture: the scenarios with paf_acute replaced
#' by the mixture's scaled msPAF and ALL pesticide information withheld.
#' Categorical identity features use the pipeline's unseen-level sentinel
#'. ".unseen" (CatBoost cannot receive NA in a categorical column; for every
#' learner the effect is the same as NA: no pesticide information).
mspaf_prediction_data <- function(mixture, scenarios) {
  m  <- mspaf_of(mixture)
  df <- scenarios |>
    mutate(paf_acute = paf_feature(m$msPAF),
           effect_class = factor("0", levels = y_levels)) |>
    select(-all_of(intersect(PESTICIDE_COLS, names(scenarios))))
  for (col in PESTICIDE_COLS[PESTICIDE_COLS %in% names(data_train)]) {
    df[[col]] <-
      if (is.numeric(data_train[[col]])) NA_real_ else ".unseen"
  }
  attr(df, "msPAF") <- m$msPAF
  attr(df, "group_q") <- m$group_q
  df
}

#' Ensemble prediction for an msPAF-fed scenario table.
#' NOTE: glmnet's model-matrix path breaks on 1-row inputs (sparse cbind edge
#' case), so rows are predicted in chunks of at least 2.
mspaf_predict <- function(pred_df, chunk_size = 5000) {
  stopifnot(nrow(pred_df) >= 2)
  idx <- split(seq_len(nrow(pred_df)),
               ceiling(seq_len(nrow(pred_df)) / chunk_size))
  P <- do.call(rbind, lapply(seq_along(idx), function(j) {
    ii <- idx[[j]]
    message(sprintf("  ensemble chunk %d/%d (%d rows)",
                    j, length(idx), length(ii)))
    ensemble$predict_proba(pred_df[ii, names(data_train), drop = FALSE])
  }))
  pred_df |>
    mutate(p_no_effect = P[, "0"],
           p_slight    = P[, "1"],
           p_clear     = P[, "2"],
           predicted_class = y_levels[max.col(P, ties.method = "first")])
}

# ── 3) Case studies: lake and ditch 22 ────────────────────────────────────────

run_mspaf_case <- function(mixture, tag) {
  m  <- mspaf_of(mixture)
  cat(sprintf("[%s] group PAFs (CA, harmonized slope): ", tag))
  cat(paste(sprintf("%s=%.3g", names(m$group_q), m$group_q), collapse = ", "),
      "\n")
  cat(sprintf("[%s] msPAF (IA across groups) = %.4f -> scaled feature %.4f\n",
              tag, m$msPAF, paf_feature(m$msPAF)))
  mspaf_predict(mspaf_prediction_data(mixture, scenarios))
}

mspaf_results     <- run_mspaf_case(ERAHUMED_MIXTURE, "lake")
mspaf_results_d22 <- run_mspaf_case(ERAHUMED_MIXTURE_D22, "ditch22")

cat("\n── Lake (2023-07-17) ──\n")
print(as.data.frame(mspaf_results |> select(-any_of("scenario_id"))),
      row.names = FALSE, digits = 3)
cat("\n── Ditch 22 / Campets (2023-07-04) ──\n")
print(as.data.frame(mspaf_results_d22), row.names = FALSE, digits = 3)

write.csv(mspaf_results, "manuscript/exports/mspaf_case_study_predictions.csv",
          row.names = FALSE)
write.csv(mspaf_results_d22, "manuscript/exports/mspaf_case_study_ditch22_predictions.csv",
          row.names = FALSE)

# ── 4) Case-study figures ─────────────────────────────────────────────────────
# Same layout as the CA/IA baseline figures (make_mixture_figure, defined in
# mixture.R section 9).

p_mspaf <- make_mixture_figure(mspaf_results, tag = "mspaf_case_study")
p_mspaf_d22 <- make_mixture_figure(mspaf_results_d22,
                                   tag = "mspaf_case_study_ditch22")
