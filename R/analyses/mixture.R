# ── Baseline model for pesticide mixtures ─────────────────────────────────────
# Implements the mixture baseline described in
# manuscript/COSMIX_mixture_baseline_methods.docx:
#
#   - Concentration addition (CA) within groups of pesticides sharing a toxic
#     mode of action (TMoA), defined on the CONCENTRATION scale: given the
#     single-pesticide curve s_ik(c) of reaching threshold k, C_ik(q) is the
#     concentration at which pesticide i alone reaches probability q, and the
#     group probability q_g solves sum_i c_i / C_ik(q_g) = 1 with all
#     quantities in µg/L.
#   - Independent action (IA) across TMoA groups: S_k = 1 - prod_g(1 - q_gk).
#   - Three ordered effect classes (0 = no effect, 1 = slight, 2 = clear):
#     s1 = P(Y>=1), s2 = P(Y>=2), combined per threshold, then
#     P(Y=0) = 1 - S1, P(Y=1) = S1 - S2, P(Y=2) = S2.
#
# Inputs are the pesticide concentrations simulated by ERAHUMED for the
# Albufera lake. Each substance's paf_acute (the ensemble's exposure feature)
# is obtained by applying its OWN acute SSD -- estimated with the ssdbuilder
# package from ECOTOX data -- to the simulated concentration. For pesticides
# with no ECOTOX data in the local database, a fallback SSD is used: the MEAN
# of the acute SSD parameters (mu, sd) of all pesticides in the COSMIX
# database. Exception: cycloxydim uses a MANUAL acute SSD estimated from the
# curated toxicity table in aux_data/cycloxidim_ssd_data.xlsx (section 3b).
#
# Pesticides absent from the ensemble's training data are still predicted:
# the identity features treat them as "unknown" (CatBoost/R see an unseen
# categorical level, the kNN excludes the name from the Gower distance, the
# MLP maps the name to its UNK embedding). They still need a full identity
# block (TMoA, type and physicochemical properties), provided manually in
# ERAHUMED_IDENTITY below, with the same conventions as the COSMIX database
# (log P at pH 7 / 20 C, Henry constant in Pa m3/mol at 25 C, Koc in cm3/g;
# PPDB as the source).
#
# The TMoA grouping is NOT taken from the database: it must be provided
# manually in TMOA_TABLE below (one row per ERAHUMED pesticide).
#
# The mixture logic itself is plain R (no box modules); box is used only to
# load the existing cosmix ensemble via ensemble_setup.R.

# ── 1) Ensemble and data ──────────────────────────────────────────────────────
source("R/analyses/ensemble_setup.R")
library(dplyr)
library(tidyr)
library(readxl)

# Columns that vary within a scenario (varied by the mixture model / case study)
SCENARIO_COLS <- c("paf_acute", "endpoint", "endpoint_group", "effect_type",
                   "effect_class")

# Pesticide identity columns (the only ones that differ between the
# single-pesticide predictions under a fixed scenario)
PESTICIDE_COLS <- c("pesticide", "pesticide_tmoa", "pesticide_tmoa_group",
                    "pesticide_type", "pesticide_log_henry",
                    "pesticide_log_koc", "pesticide_log_kow")


# ── 2) ERAHUMED scenario ──────────────────────────────────────────────────────
# Pesticide concentrations simulated by ERAHUMED (default scenario) in the
# Albufera lake on 2023-07-17, the day of maximum acute msPAF over the
# simulated year. Units: ERAHUMED reports cw in kg/m3; since
# 1 kg/m3 = 1e6 ug/L (see erahumed's own risk module, where
# rq_acute = 1e6 * cw_kg_m3 / pnec_acute_ug_L), the conversion factor is 1e6.

ERAHUMED_MIXTURE <- data.frame(
  chemical_name = c("Acetamiprid", "Azoxystrobin", "Bentazone", "Cycloxydim",
                    "Cyhalofop-butyl", "Difenoconazole", "MCPA", "Penoxsulam"),
  concentration_ug_L = c(1.130e-1, 4.099e-2, 1.810e+1, 2.963e-1,
                         4.524e-9, 3.609e-3, 2.017e+0, 1.071e-1)
)

# CAS numbers (no hyphens: this is the format ssdbuilder expects)
ERAHUMED_CAS <- c(
  "Acetamiprid"     = "135410207",
  "Azoxystrobin"    = "131860338",
  "Bentazone"       = "25057890",
  "Cycloxydim"      = "101205021",
  "Cyhalofop-butyl" = "122008859",
  "Difenoconazole"  = "119446683",
  "MCPA"            = "94746",
  "Penoxsulam"      = "219714962"
)

# ── Manual TMoA assignment (EDIT ME) ──────────────────────────────────────────
# One row per pesticide in the ERAHUMED scenario. pesticide_tmoa must be
# filled in manually: it is the ONLY source of TMoA used for the CA grouping.
# Leave as NA_character_ until assigned; steps that require the TMoA stop and
# list the missing assignments.

TMOA_TABLE <- data.frame(
  chemical_name = c("Acetamiprid", "Azoxystrobin", "Bentazone", "Cycloxydim",
                    "Cyhalofop-butyl", "Difenoconazole", "MCPA", "Penoxsulam"),
  pesticide_tmoa = c(
    # From the erahumed chemical helpers' tmoa_id, except for pesticides
    # present in the COSMIX database, whose exact database labels are used
    # (azoxystrobin: erahumed "C_Respiration" -> "Respiration inhibitor";
    #  bentazone: erahumed "Photosynthesis_PSII" -> "Photosynthesis inhibitor")
    "NicotinicAcetylcholine",        # acetamiprid()
    "Respiration inhibitor",         # azoxystrobin, in COSMIX
    "Photosynthesis inhibitor",      # bentazone, in COSMIX
    "AcetylCoA",                     # cycloxydim()
    "AcetylCoA",                     # cyhalofop_butyl()
    "Sterol_biosynthesis",           # difenoconazole()
    "Auxin_mimics",                  # mcpa()
    "AcetoLactate"                   # penoxsulam()
  )
)

# ── Identity block of each ERAHUMED pesticide (model input) ───────────────────
# The ensemble needs the full pesticide identity block as model features. For
# pesticides present in the COSMIX database (azoxystrobin, bentazone) the exact
# database values are used; for the others the properties come from the PPDB,
# with the same conventions as the COSMIX database:
#   - log Kow at pH 7, 20 C (raw log10, stored as-is),
#   - Henry's law constant at 25 C in Pa m3/mol (raw; the pipeline takes the
#     NATURAL log),
#   - Koc in cm3/g (raw; the pipeline takes the NATURAL log). For
#     difenoconazole PPDB has no Koc, so the Freundlich Kfoc (3522) is used.
# The tmoa / tmoa_group / type labels follow the COSMIX database categories,
# mapping the erahumed tmoa_id to the closest existing COSMIX label; the only
# exception is penoxsulam (ALS/AHAS inhibitor, a TMoA class with no COSMIX
# category), mapped to "Other herbicide" / "Unclassified/other".
# NOTE: this table is only the MODEL INPUT. The CA grouping still uses
# TMOA_TABLE (the erahumed TMoA), independently of these labels.

ERAHUMED_IDENTITY <- data.frame(
  chemical_name = ERAHUMED_MIXTURE$chemical_name,
  pesticide_tmoa = c(
    # acetamiprid: erahumed "NicotinicAcetylcholine" -> COSMIX label
    "Nicotinic acetylcholine receptor competitive modulator",
    # azoxystrobin: exact COSMIX label and values
    "Respiration inhibitor",
    # bentazone: exact COSMIX label and values
    "Photosynthesis inhibitor",
    # cycloxydim / cyhalofop-butyl: erahumed "AcetylCoA" -> COSMIX label
    "ACCase inhibitors",
    "ACCase inhibitors",
    # difenoconazole: erahumed "Sterol_biosynthesis" -> COSMIX label
    "Ergosterol inhibitor",
    # mcpa: erahumed "Auxin_mimics" -> COSMIX label
    "Auxine simulator",
    # penoxsulam: erahumed "AcetoLactate" (ALS/AHAS), no COSMIX category
    "Other herbicide"
  ),
  pesticide_tmoa_group = c(
    "Neurotoxicity", "Energy/respiratory toxicity", "Photosynthetic disruption",
    "Metabolic/biosynthetic toxicity", "Metabolic/biosynthetic toxicity",
    "Membrane/sterol disruption", "Growth/developmental disruption",
    "Unclassified/other"
  ),
  pesticide_type = c("insecticide", "fungicide", "herbicide", "herbicide",
                     "herbicide", "fungicide", "herbicide", "herbicide"),
  pesticide_henry = c(
    5.30e-08,   # acetamiprid, PPDB
    7.4e-09,    # azoxystrobin, COSMIX DB
    7.2e-08,    # bentazone, COSMIX DB
    6.14e-05,   # cycloxydim, PPDB
    9.51e-04,   # cyhalofop-butyl, PPDB
    9.0e-07,    # difenoconazole, PPDB
    1.46e-05,   # MCPA, PPDB
    2.95e-14    # penoxsulam, PPDB
  ),
  pesticide_koc = c(
    200,        # acetamiprid, PPDB
    589,        # azoxystrobin, COSMIX DB
    55.3,       # bentazone, COSMIX DB
    59,         # cycloxydim, PPDB (= erahumed koc_cm3_g)
    5247,       # cyhalofop-butyl, PPDB
    3522,       # difenoconazole, PPDB Kfoc (Koc blank)
    73.88,      # MCPA, PPDB
    76.8        # penoxsulam, PPDB
  ),
  pesticide_log_kow = c(
    0.80,       # acetamiprid, PPDB
    2.5,        # azoxystrobin, COSMIX DB
    -0.46,      # bentazone, COSMIX DB
    1.36,       # cycloxydim, PPDB
    3.32,       # cyhalofop-butyl, PPDB
    4.36,       # difenoconazole, PPDB
    -0.81,      # MCPA, PPDB (pH 7)
    -0.602      # penoxsulam, PPDB
  )
)

# Coverage check: every ERAHUMED pesticide must have a row (even if NA)
stopifnot(setequal(TMOA_TABLE$chemical_name, ERAHUMED_MIXTURE$chemical_name))

tmoa_of <- function(chemical_name) {
  idx <- match(chemical_name, TMOA_TABLE$chemical_name)
  if (anyNA(idx)) {
    stop("TMoA table has no row for: ",
         paste(unique(chemical_name[is.na(idx)]), collapse = ", "))
  }
  missing <- unique(chemical_name[is.na(TMOA_TABLE$pesticide_tmoa[idx])])
  if (length(missing) > 0) {
    stop("TMoA assignment missing for the following pesticides; please fill ",
         "pesticide_tmoa in TMOA_TABLE: ", paste(missing, collapse = ", "))
  }
  TMOA_TABLE$pesticide_tmoa[idx]
}


# ── 3) Substance-specific acute SSDs (ssdbuilder / ECOTOX) ────────────────────
# build_ssd() estimates log-normal SSD parameters (mu, sd of log10 concentration
# in mg/L) from ECOTOX toxicity tests. Per specification, compound_type is
# always "fungicide" in the ssdbuilder call, regardless of the pesticide's
# actual type. Unit compatibility: ssdbuilder works on the log10 mg/L scale,
# the same scale as the pipeline's paf_acute feature
# (paf_acute = pnorm(log10(c_ug_L / 1e3), mu, sd) with c in µg/L), so the
# conversion is conc_mg_L = conc_ug_L / 1e3.

# The local ECOTOX database ships two versions; ssdbuilder warns on every call.
# The newest one (2026-09-15) is used throughout.
quiet_build_ssd <- function(compound_cas, compound_type = "fungicide") {
  tryCatch(
    suppressWarnings(ssdbuilder::build_ssd(compound_cas, compound_type)),
    error = function(e) NULL
  )
}

# CAS of chlorpyrifos, the reference pesticide of the unit-compatibility check
# below (included in the batched call so that no single-CAS call is ever made).
CHLORPYRIFOS_CAS <- "2921882"
#
# WORKAROUND for an ssdbuilder bug: build_ssd() errors ("argument is of length
# zero") when compound_cas contains a single (non-duplicated) CAS number, but
# works when several DISTINCT CAS numbers are passed. All SSD parameters are
# therefore estimated in ONE call with the full CAS vector, and the result is
# then split by compound_cas (each CAS gets its own acute + chronic rows).
ALL_SSD <- quiet_build_ssd(unname(c(ERAHUMED_CAS, CHLORPYRIFOS_CAS)))

#' Acute SSD rows for one CAS from the batched build_ssd() result above
acute_ssd_of_cas <- function(cas) {
  if (is.null(ALL_SSD)) return(NULL)
  r <- ALL_SSD[ALL_SSD$compound_cas == cas, , drop = FALSE]
  r[r$ssd_type == "acute", , drop = FALSE]
}

# Fallback SSD parameters: mean of the acute SSD parameters of ALL pesticides
# in the COSMIX database (used for pesticides with no ECOTOX data locally).
COSMIX_MEAN_SSD <- cosmix.data::cosmix_cases |>
  distinct(pesticide, mu_log10_mg_L_acute, sd_log10_acute) |>
  summarise(across(c(mu_log10_mg_L_acute, sd_log10_acute), \(x) mean(x, na.rm = TRUE)))

# ── 3b) Manual SSD from curated toxicity data (cycloxydim) ───────────────────
# Cycloxydim has no usable ECOTOX acute SSD in the local database (n = 1,
# degenerate fit), so its acute SSD is estimated directly from the curated
# toxicity table in aux_data/cycloxidim_ssd_data.xlsx (sheet "Cycloxidim SSD
# data", LEFT "Acute data" block: species, days, endpoint, effect and
# concentration in mg/L). The concentrations are converted to µg/L
# (x 1e3), log10-transformed, and the SSD parameters are the mean (mu) and
# the SAMPLE standard deviation (sd, n-1 denominator) of those logs.
# The pipeline works on the log10 mg/L scale (paf_acute =
# pnorm(log10(c_ug_L / 1e3), mu, sd)), so mu is shifted by -3 (sd is
# unaffected by the unit change).

MANUAL_SSD_XLSX  <- "aux_data/cycloxidim_ssd_data.xlsx"
MANUAL_SSD_SHEET <- "Cycloxidim SSD data"

#' Acute SSD parameters from the curated Excel table.
#'
#' Locates the left "Acute data" block inside the sheet (headers are merged
#' cells, so the sheet is read raw and parsed by content): rows with a species
#' name and a numeric concentration in the "Conc (mg/L)" column of that block.
manual_ssd_from_excel <- function(path, sheet) {
  raw <- readxl::read_excel(path, sheet = sheet, col_names = FALSE,
                            .name_repair = "minimal")
  m <- as.matrix(raw)
  # Header row of the acute block: the one containing "Species" and "Conc"
  hdr <- which(apply(m, 1, \(r)
    any(grepl("^Species$", r, ignore.case = TRUE)) &
    any(grepl("Conc", r, ignore.case = TRUE))))[1]
  stopifnot(length(hdr) == 1, !is.na(hdr))
  conc_col <- match(grep("Conc", m[hdr, ], ignore.case = TRUE, value = TRUE)[1],
                    m[hdr, ])
  species_col <- match(grep("^Species$", m[hdr, ], ignore.case = TRUE,
                            value = TRUE)[1], m[hdr, ])
  conc_mgL <- suppressWarnings(as.numeric(m[(hdr + 1):nrow(m), conc_col]))
  species  <- m[(hdr + 1):nrow(m), species_col]
  keep <- !is.na(conc_mgL) & !is.na(species) & nzchar(trimws(species))
  conc_ugL <- conc_mgL[keep] * 1e3
  lg <- log10(conc_ugL)
  list(
    n             = length(lg),
    conc_ugL      = conc_ugL,
    species       = trimws(species[keep]),
    mu_log10_ug_L = mean(lg),
    sd_log10      = stats::sd(lg),
    mu_log10_mg_L = mean(lg) - 3
  )
}

MANUAL_SSD_CYCLOXYDIM <- manual_ssd_from_excel(MANUAL_SSD_XLSX, MANUAL_SSD_SHEET)
cat(sprintf(
  "Manual cycloxydim acute SSD from %s: n = %d, mu_log10_ugL = %.4f, sd = %.4f (pipeline scale, log10 mg/L: mu = %.4f)\n",
  MANUAL_SSD_XLSX, MANUAL_SSD_CYCLOXYDIM$n, MANUAL_SSD_CYCLOXYDIM$mu_log10_ug_L,
  MANUAL_SSD_CYCLOXYDIM$sd_log10, MANUAL_SSD_CYCLOXYDIM$mu_log10_mg_L))

#' chemical_name -> manual SSD override, or NULL when the chemical has none
#' (edit here to add more curated-Excel SSDs).
manual_ssd_of <- function(chemical_name) {
  switch(chemical_name, Cycloxydim = MANUAL_SSD_CYCLOXYDIM, NULL)
}

SSD_PARAMS <- bind_rows(lapply(names(ERAHUMED_CAS), \(name) {
  manual <- manual_ssd_of(name)
  if (!is.null(manual)) {
    message(sprintf("Using the manual (curated Excel) acute SSD for %s ", name),
            sprintf("(mu = %.4f, sd = %.4f, n = %d)", manual$mu_log10_mg_L,
                    manual$sd_log10, manual$n))
    return(data.frame(chemical_name = name,
                      mu_log10_mg_L = manual$mu_log10_mg_L,
                      sd_log10 = manual$sd_log10,
                      n = manual$n, source = "manual_excel"))
  }
  acute <- acute_ssd_of_cas(ERAHUMED_CAS[[name]])
  # A usable log-normal SSD needs a location AND a scale: with fewer than two
  # ECOTOX records (or a missing sd) the fit is degenerate, so fall back to
  # the mean acute SSD of the COSMIX database.
  if (is.null(acute) || nrow(acute) == 0 || is.na(acute$mu_log10_mg_L) ||
      is.na(acute$sd_log10) || acute$n < 2) {
    n_val <- if (is.null(acute) || nrow(acute) == 0) 0L else acute$n
    message(sprintf("No usable ECOTOX SSD for %s (n = %d); using the mean ",
                    name, n_val),
            sprintf("COSMIX SSD (mu = %.2f, sd = %.2f)",
                    COSMIX_MEAN_SSD$mu_log10_mg_L_acute,
                    COSMIX_MEAN_SSD$sd_log10_acute))
    data.frame(chemical_name = name,
               mu_log10_mg_L = COSMIX_MEAN_SSD$mu_log10_mg_L_acute,
               sd_log10 = COSMIX_MEAN_SSD$sd_log10_acute,
               n = NA_integer_, source = "cosmix_mean")
  } else {
    data.frame(chemical_name = name, mu_log10_mg_L = acute$mu_log10_mg_L,
               sd_log10 = acute$sd_log10, n = acute$n, source = "ecotox")
  }
}))

ssd_of <- function(chemical_name) {
  idx <- match(chemical_name, SSD_PARAMS$chemical_name)
  if (anyNA(idx)) {
    stop("No SSD estimated for: ",
         paste(unique(chemical_name[is.na(idx)]), collapse = ", "))
  }
  SSD_PARAMS[idx, ]
}

# Unit-compatibility sanity check: for a pesticide present in the COSMIX
# training database, the ssdbuilder SSD must reproduce the database SSD
# parameters (both are log10 mg/L scales).
ref <- cosmix.data::cosmix_cases |>
  filter(pesticide == "chlorpyrifos") |>
  distinct(mu_log10_mg_L_acute, sd_log10_acute)
chk <- acute_ssd_of_cas(CHLORPYRIFOS_CAS)
if (is.null(chk) || nrow(chk) == 0) {
  stop("Chlorpyrifos reference SSD not found in the batched build_ssd() result")
}
stopifnot(abs(chk$mu_log10_mg_L - ref$mu_log10_mg_L_acute) < 1e-2,
          abs(chk$sd_log10 - ref$sd_log10_acute) < 1e-2)


# ── 4) paf <-> concentration conversions ──────────────────────────────────────
# The ensemble's exposure feature is paf_acute = pnorm(log10(c_ug_L / 1e3),
# mu, sd), afterwards min-max scaled with the training range. Conversions here
# go through the raw SSD probability and that range, so both maps are exact
# inverses. NOTE: the raw probabilities are computed with the ssdbuilder SSD
# of each substance (not the per-pesticide parameters of the training
# database); the min-max range is still the one used by the training pipeline,
# so scaled paf values live on the same [0, 1] feature scale the model was
# trained on.

# Training min/max of the RAW paf_acute (the min-max scaling parameters),
# computed with the training database's own SSD parameters.
PAF_RANGE <- vapply(
  list(min = min, max = max),
  \(f) f(stats::pnorm(log10(cosmix$data_train_raw$concentration_ug_L / 1e3),
                      cosmix.data::cosmix_cases$mu_log10_mg_L_acute[
                        match(cosmix$data_train_raw$pesticide,
                              cosmix.data::cosmix_cases$pesticide)],
                      cosmix.data::cosmix_cases$sd_log10_acute[
                        match(cosmix$data_train_raw$pesticide,
                              cosmix.data::cosmix_cases$pesticide)]),
         na.rm = TRUE),
  numeric(1)
)

#' concentration in µg/L -> raw SSD probability -> paf (scaled 0-1 feature)
conc_to_paf <- function(chemical_name, conc) {
  p <- ssd_of(chemical_name)
  raw <- stats::pnorm(log10(conc / 1e3), p$mu_log10_mg_L, p$sd_log10)
  (raw - PAF_RANGE[1]) / (PAF_RANGE[2] - PAF_RANGE[1])
}

#' paf (scaled 0-1 feature) -> raw SSD probability -> concentration in µg/L
paf_to_conc <- function(chemical_name, paf) {
  p <- ssd_of(chemical_name)
  raw <- stats::qnorm(paf * (PAF_RANGE[2] - PAF_RANGE[1]) + PAF_RANGE[1],
                      p$mu_log10_mg_L, p$sd_log10)
  1e3 * 10^raw
}

# paf_acute values passed to the ensemble for the ERAHUMED concentrations
ERAHUMED_MIXTURE$paf_acute <- conc_to_paf(ERAHUMED_MIXTURE$chemical_name,
                                          ERAHUMED_MIXTURE$concentration_ug_L)


# ── 5) Single-pesticide curves from the ensemble ──────────────────────────────

#' Name of the pesticide in the COSMIX training data matching an ERAHUMED
#' chemical (lower-cased, alphanumeric only).
cosmix_name <- function(chemical_name) {
  gsub("[^a-z0-9]", "", tolower(chemical_name))
}

#' Representative covariate profile of each COSMIX pesticide.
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

# Scaled identity features for ALL ERAHUMED pesticides, built the same way the
# training pipeline does (transform_features: natural log of the Henry constant
# and of Koc, log10 Kow as-is, then min-max scaling with the training range).
# The training min/max are read off data_train (which is already scaled, so its
# column min/max ARE the scaling parameters).
IDENTITY_SCALED_COLS <- c("pesticide_log_henry", "pesticide_log_koc",
                          "pesticide_log_kow")

identity_features <- ERAHUMED_IDENTITY |>
  mutate(
    pesticide = cosmix_name(chemical_name),
    pesticide_log_henry = log(pesticide_henry),
    pesticide_log_koc = log(pesticide_koc)
  )
for (col in IDENTITY_SCALED_COLS) {
  rng <- range(data_train[[col]])
  identity_features[[col]] <-
    (identity_features[[col]] - rng[1]) / (rng[2] - rng[1])
}
identity_features <- identity_features |>
  select(chemical_name, pesticide, all_of(PESTICIDE_COLS[-1]))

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
#' chemical_name, c (µg/L), s1_raw, s2_raw and the monotone versions s1, s2
#' (running maximum along c, a smoothing of the ensemble's wiggles that
#' guarantees invertible curves, as CA requires).
#'
#' The grid of each pesticide is equally spaced on its raw acute-SSD
#' probability scale (ssdbuilder) and mapped to µg/L, so it covers the
#' pesticide's whole meaningful concentration range.
#'
#' Pesticides absent from the ensemble's training data are predicted as
#' "unknown": the identity features (from ERAHUMED_IDENTITY) provide the
#' physicochemical block, while the name is a level the base learners treat as
#' unseen (CatBoost/RF: unseen categorical; kNN: excluded from the Gower
#' distance; MLP: UNK embedding).
threshold_curves <- function(chemical_names, scenarios, n_grid = 200) {
  chemical_names <- unique(chemical_names)
  mix_names <- cosmix_name(chemical_names)

  # Concentration grid per chemical: equally spaced on the raw SSD probability
  # scale, mapped to µg/L through the substance-specific ssdbuilder SSD.
  grid <- bind_rows(lapply(chemical_names, \(name) {
    p <- ssd_of(name)
    raw <- seq(1e-4, 1 - 1e-4, length.out = n_grid)
    conc <- 1e3 * 10^stats::qnorm(raw, p$mu_log10_mg_L, p$sd_log10)
    tibble(chemical_name = name, c = conc,
           paf_acute = conc_to_paf(name, conc))
  }))

  df <- scenarios |>
    select(-any_of(c(PESTICIDE_COLS, "paf_acute", "effect_class"))) |>
    mutate(scenario_id = row_number()) |>
    cross_join(grid) |>
    left_join(identity_features, by = "chemical_name") |>
    mutate(effect_class = factor("0", levels = y_levels))

  message(sprintf("Predicting %d curves (%d rows)",
                  nrow(scenarios) * length(chemical_names), nrow(df)))
  P <- predict_in_chunks(df[, names(data_train)])

  df |>
    transmute(scenario_id, chemical_name, c,
              s1_raw = P[, "1"] + P[, "2"],
              s2_raw = P[, "2"]) |>
    arrange(scenario_id, chemical_name, c) |>
    group_by(scenario_id, chemical_name) |>
    mutate(s1 = cummax(s1_raw), s2 = cummax(s2_raw)) |>
    ungroup()
}


# ── 6) Concentration addition within a TMoA group ─────────────────────────────

#' CA probability for one TMoA group and one threshold.
#'
#' `curves` is a named list (by chemical) of threshold curves (columns c and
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


# ── 7) Mixture prediction ─────────────────────────────────────────────────────

#' Mixture prediction for ONE scenario from precomputed curves.
#'
#' `mixture`: data frame with columns chemical_name, concentration_ug_L.
#' `curves`: named list (by chemical) of that scenario's threshold curves.
#' TMoA groups come exclusively from TMOA_TABLE (which must be complete).
#' Returns a 1-row data frame with S1 = P(Y >= 1), S2 = P(Y = 2), the three
#' class probabilities and diagnostics.
mixture_predict_one <- function(mixture, curves) {
  tmoa <- tmoa_of(mixture$chemical_name)
  conc <- setNames(mixture$concentration_ug_L, mixture$chemical_name)
  groups <- split(mixture$chemical_name, tmoa)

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
  curves <- threshold_curves(mixture$chemical_name, scenarios, n_grid = n_grid)
  curves_by_scen <- split(curves, curves$scenario_id)

  out <- bind_rows(lapply(seq_len(nrow(scenarios)), \(i) {
    cv <- curves_by_scen[[as.character(i)]]
    mixture_predict_one(mixture, split(cv, cv$chemical_name))
  }))

  if (any(out$n_unsupported > 0)) {
    warning(sum(out$n_unsupported > 0), " scenario(s) with TMoA groups whose ",
            "curves share no supported probability range; S computed over ",
            "supported groups only (see n_unsupported).")
  }
  bind_cols(scenarios[, id_cols], out)
}


# ── 8) Case study: Albufera mixture (ERAHUMED) ────────────────────────────────
# The ERAHUMED-simulated concentrations of the default scenario in the lake,
# on the day of maximum acute msPAF (see ERAHUMED_MIXTURE above). Predictions
# are produced for every (endpoint, endpoint_group) x effect_type combination,
# with the experimental conditions of a representative chlorpyrifos mesocosm
# (same convention as the single-pesticide case studies).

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

mix_results <- mixture_predict(ERAHUMED_MIXTURE, scenarios)

print(as.data.frame(mix_results), row.names = FALSE, digits = 3)
write.csv(mix_results, "manuscript/exports/mixture_case_study_predictions.csv",
          row.names = FALSE)


# ── 9) Case-study figure ──────────────────────────────────────────────────────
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

make_mixture_figure <- function(mix_results, tag = "mixture_case_study") {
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

  p <- ggplot2::ggplot(case_lab, ggplot2::aes(prob, endpoint, fill = class)) +
    ggplot2::geom_col(data = case_bars,
                      width = 0.75, colour = "grey25", linewidth = 0.1) +
    ggplot2::geom_rect(data = excl_rows,
                       ggplot2::aes(ymin = as.numeric(endpoint) - 0.5,
                                    ymax = as.numeric(endpoint) + 0.5),
                       xmin = -Inf, xmax = Inf, fill = "grey93",
                       inherit.aes = FALSE) +
    ggplot2::geom_text(data = excl_rows,
                       ggplot2::aes(x = x_mid, y = endpoint),
                       label = "N/D",
                       size = 2.4, colour = "grey30", lineheight = 0.9,
                       inherit.aes = FALSE) +
    ggplot2::facet_grid(. ~ effect_type, labeller = ggplot2::labeller(
      effect_type = EFFECT_LABELS)) +
    ggplot2::scale_y_discrete(limits = levels(case_lab$endpoint)) +
    ggplot2::scale_x_continuous(limits = c(0, NA),
                                breaks = c(0, 0.25, 0.5, 0.75),
                                expand = ggplot2::expansion(mult = c(0, 0.02))) +
    ggplot2::scale_fill_manual(values = CLASS_COLORS) +
    ggplot2::labs(x = "Predicted probability", y = NULL,
                  fill = "Predicted class") +
    ggplot2::theme_minimal(base_size = 9) +
    ggplot2::theme(
      legend.position = "top",
      strip.text = ggplot2::element_text(face = "bold"),
      axis.text.y = ggplot2::element_text(size = 8),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      legend.title = ggplot2::element_text(size = 9)
    )

  ggplot2::ggsave(file.path(FIG_DIR, paste0(tag, ".png")), p,
                  width = 180, height = 200, units = "mm", dpi = DPI,
                  bg = "white")
  ggplot2::ggsave(file.path(FIG_DIR, paste0(tag, ".pdf")), p,
                  width = 180, height = 200, units = "mm")
  cat("Saved", tag, "\n")
  p
}

p_mixture <- make_mixture_figure(mix_results)
