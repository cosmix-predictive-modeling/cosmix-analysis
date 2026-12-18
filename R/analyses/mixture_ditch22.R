# ── Baseline model for pesticide mixtures: DITCH 22 (Campets) ─────────────────
# Same mixture baseline as R/analyses/mixture.R (CA within shared-TMoA groups,
# IA across groups, ssdbuilder SSDs with the COSMIX-mean fallback), applied to
# the ERAHUMED-simulated concentrations in ditch 22 (Campets) instead of the
# Albufera lake.
#
# This script sources mixture.R (which loads the ensemble, estimates all the
# SSDs in the single batched build_ssd() call, defines the TMoA / identity
# tables and the prediction functions, and re-runs the LAKE case study), then
# repeats the case study for ditch d22.
#
# Reference day: 2023-07-04, the day of maximum acute msPAF in ditch d22 over
# the simulated year (computed from erahumed's own risk output as
# msPAF = 1 - prod_g(1 - paf_acute_one_g) over its TMoA groups; see section 4).
REF_DAY <- as.Date("2023-07-04")
#
# Units: ERAHUMED reports cw in kg/m3; since 1 kg/m3 = 1e6 ug/L (see
# erahumed's own risk module, where rq_acute = 1e6 * cw_kg_m3 / pnec_acute_ug_L),
# the conversion factor is 1e6.

source("R/analyses/mixture.R")
library(dplyr)
library(tidyr)

# ── 1) ERAHUMED scenario: ditch d22 (Campets) ─────────────────────────────────
# The concentrations below were extracted with:
#
#   sim <- erahumed::erahumed_simulation()
#   ex  <- erahumed::get_results(sim, "exposure", "ditch") |>
#     filter(element_id == "d22", date == "2023-07-04")
#   ex$concentration_ug_L <- ex$cw_kg_m3 * 1e6
#
# (day of maximum acute msPAF in d22, see the derivation in section 4).

ERAHUMED_MIXTURE_D22 <- data.frame(
  chemical_name = c("Acetamiprid", "Azoxystrobin", "Bentazone", "Cycloxydim",
                    "Cyhalofop-butyl", "Difenoconazole", "MCPA", "Penoxsulam"),
  concentration_ug_L = c(1.57835e+0, 0, 1.49992e+2, 0,
                         1.38685e-5, 0, 4.52435e+1, 4.07852e-1)
)

# Coverage: same 8 chemicals as the lake case study, so TMOA_TABLE,
# ERAHUMED_IDENTITY, ERAHUMED_CAS and SSD_PARAMS (all keyed by chemical_name)
# are reused as-is.
stopifnot(setequal(ERAHUMED_MIXTURE_D22$chemical_name, TMOA_TABLE$chemical_name))


# ── 2) Mixture prediction for the ditch scenario ──────────────────────────────
# Same experimental conditions as the lake case study (scenarios, built in
# mixture.R: all 19 endpoints x {direct, indirect} on the reference
# chlorpyrifos mesocosm profile).

mix_results_d22 <- mixture_predict(ERAHUMED_MIXTURE_D22, scenarios)

print(as.data.frame(mix_results_d22), row.names = FALSE, digits = 3)
write.csv(mix_results_d22, "manuscript/exports/mixture_case_study_ditch22_predictions.csv",
          row.names = FALSE)


# ── 3) Case-study figure ──────────────────────────────────────────────────────
# Same layout as the lake figure, saved under its own name.

p_mixture_d22 <- make_mixture_figure(mix_results_d22,
                                     tag = "mixture_case_study_ditch22")


# ── 4) PAF / msPAF comparison: ERAHUMED vs ssdbuilder SSDs ────────────────────
# ERAHUMED's per-chemical acute PAF comes from its own risk module (built-in
# SSDs); its msPAF is 1 - prod_g(1 - paf_g) over TMoA groups (independent
# action, no CA within groups). Ours uses the ssdbuilder SSDs estimated in
# mixture.R: per-chemical PAF = pnorm(log10(c_ug_L / 1e3), mu, sd) (raw, before
# the min-max scaling of the ensemble feature); msPAF applies CA within TMoA
# groups (C_i(q) = 10^(qnorm(q, mu_i, sd_i) + 3) ug/L) and IA across groups.

# Derivation of the reference day (run once when refreshing the numbers above):
#
#   sim <- erahumed::erahumed_simulation()
#   rk  <- erahumed::get_results(sim, "risk", "ditch") |>
#     filter(element_id == "d22", stressor_type == "tmoa")
#   msPAF_day <- rk |>
#     group_by(date) |>
#     summarise(msPAF = 1 - prod(1 - paf_acute_one), .groups = "drop") |>
#     arrange(desc(msPAF))
#   # -> 2023-07-04, msPAF = 0.170

# --- ERAHUMED side: run the simulation and read its own risk module
sim <- erahumed::erahumed_simulation()
rk_chem <- erahumed::get_results(sim, "risk", "ditch") |>
  filter(element_id == "d22", date == REF_DAY, stressor_type == "chemical") |>
  select(chemical_name = stressor, paf_erahumed = paf_acute_one)
rk_tmoa <- erahumed::get_results(sim, "risk", "ditch") |>
  filter(element_id == "d22", date == REF_DAY, stressor_type == "tmoa")
mspaf_erahumed <- 1 - prod(1 - rk_tmoa$paf_acute_one)

# --- ssdbuilder side: per-chemical PAF and CA/IA msPAF from SSD_PARAMS
paf_ssd_of <- function(chemical_name, conc_ug_L) {
  p <- ssd_of(chemical_name)
  stats::pnorm(log10(conc_ug_L / 1e3), p$mu_log10_mg_L, p$sd_log10)
}
conc_of_q_ssd <- function(chemical_name, q) {
  p <- ssd_of(chemical_name)
  1e3 * 10^stats::qnorm(q, p$mu_log10_mg_L, p$sd_log10)
}

# CA within a TMoA group on the ssdbuilder SSDs: solve sum_i c_i / C_i(q) = 1
ca_group_q_ssd <- function(chemical_names, conc_ug_L) {
  c_i <- setNames(conc_ug_L, chemical_names)
  pafs <- vapply(chemical_names, \(n) paf_ssd_of(n, c_i[[n]]), numeric(1))
  if (length(chemical_names) == 1) return(pafs[[1]])
  f <- function(q) sum(c_i / vapply(chemical_names, conc_of_q_ssd,
                                    numeric(1), q)) - 1
  # Floor the members' PAFs: for very toxic SSDs (tiny sd) a small
  # concentration can underflow to paf = 0, and L = 0 would make
  # C_i(L) = 0 (division by zero). Any positive floor keeps f(L) <= 0,
  # so the group probability is then correctly clamped at ~0.
  pafs <- pmax(pafs, 1e-300)
  L <- max(pafs); U <- 1 - 1e-9
  if (L >= U) return(NA_real_)
  if (f(L) <= 0) return(L)
  if (f(U) >= 0) return(U)
  lo <- L; hi <- U
  for (i in 1:50) { mid <- (lo + hi) / 2; if (f(mid) > 0) lo <- mid else hi <- mid }
  (lo + hi) / 2
}

paf_d22 <- ERAHUMED_MIXTURE_D22 |>
  left_join(rk_chem, by = "chemical_name") |>
  mutate(paf_ssdbuilder = mapply(paf_ssd_of, chemical_name, concentration_ug_L))
print(as.data.frame(paf_d22), row.names = FALSE, digits = 3)

tmoa_d22 <- tmoa_of(ERAHUMED_MIXTURE_D22$chemical_name)
group_q <- vapply(split(ERAHUMED_MIXTURE_D22$chemical_name, tmoa_d22),
                  \(members) ca_group_q_ssd(
                    members,
                    ERAHUMED_MIXTURE_D22$concentration_ug_L[
                      match(members, ERAHUMED_MIXTURE_D22$chemical_name)]),
                  numeric(1))

# ── Final one-line summary ────────────────────────────────────────────────────
# msPAF in ditch 22 (Campets) on the day of maximum acute msPAF: per-chemical
# PAFs and the total, according to ERAHUMED's built-in SSDs and to the
# ssdbuilder SSDs.
data.frame(
  chemical_name  = c(ERAHUMED_MIXTURE_D22$chemical_name, "msPAF_total"),
  paf_erahumed   = c(paf_d22$paf_erahumed, mspaf_erahumed),
  paf_ssdbuilder = c(paf_d22$paf_ssdbuilder,
                     1 - prod(1 - group_q[!is.na(group_q)]))
)


# ── 5) Daily msPAF time series: ERAHUMED vs ssdbuilder SSDs ───────────────────
# Daily acute msPAF in ditch 22 over the whole simulation, computed twice:
#   - msPAF_erahumed: erahumed's own risk module (IA across its TMoA groups);
#   - msPAF_ssd: per-chemical PAFs from the ssdbuilder SSDs (as in section 4),
#     CA within TMoA groups and IA across groups.
# Also reports the day of maximum msPAF under EACH definition.

ex22 <- erahumed::get_results(sim, "exposure", "ditch") |>
  filter(element_id == "d22") |>
  select(date, chemical, conc_ug_L = cw_kg_m3) |>
  mutate(conc_ug_L = replace_na(conc_ug_L, 0) * 1e6)

paf_ts <- ex22 |>
  mutate(paf_ssdbuilder = mapply(paf_ssd_of, chemical, conc_ug_L))

# CA within the multi-member TMoA groups, per day
caq_ts <- paf_ts |>
  filter(chemical %in% c("Cycloxydim", "Cyhalofop-butyl")) |>
  group_by(date) |>
  summarise(q_ca = ca_group_q_ssd(chemical, conc_ug_L), .groups = "drop")

msPAF_ts <- paf_ts |>
  filter(!chemical %in% c("Cycloxydim", "Cyhalofop-butyl")) |>
  group_by(date) |>
  summarise(q_ia = 1 - prod(1 - paf_ssdbuilder), .groups = "drop") |>
  full_join(caq_ts, by = "date") |>
  transmute(date, msPAF_ssd = 1 - (1 - q_ia) * (1 - replace_na(q_ca, 0))) |>
  left_join(
    get_results(sim, "risk", "ditch") |>
      filter(element_id == "d22", stressor_type == "tmoa") |>
      group_by(date) |>
      summarise(msPAF_erahumed = 1 - prod(1 - paf_acute_one), .groups = "drop"),
    by = "date"
  )

cat("Day of maximum acute msPAF in ditch 22 (Campets):\n",
    "  - ssdbuilder SSDs:", format(max_msPAF_ssd_day <- msPAF_ts$date[which.max(msPAF_ts$msPAF_ssd)]),
    sprintf("(msPAF = %.3f)\n", max(msPAF_ts$msPAF_ssd)),
    "  - ERAHUMED SSDs :", format(msPAF_ts$date[which.max(msPAF_ts$msPAF_erahumed)]),
    sprintf("(msPAF = %.3f)\n", max(msPAF_ts$msPAF_erahumed)))

p_msPAF_ts <- msPAF_ts |>
  select(date, `ERAHUMED SSDs` = msPAF_erahumed,
         `ssdbuilder SSDs` = msPAF_ssd) |>
  pivot_longer(-date, names_to = "ssd_source", values_to = "msPAF") |>
  ggplot2::ggplot(ggplot2::aes(date, msPAF, colour = ssd_source)) +
  ggplot2::geom_line(linewidth = 0.4) +
  ggplot2::scale_colour_brewer(palette = "Dark2") +
  ggplot2::scale_y_continuous(labels = scales::percent) +
  ggplot2::labs(x = NULL, y = "Acute msPAF (ditch 22, Campets)",
                colour = "PAFs from") +
  ggplot2::theme_minimal(base_size = 9) +
  ggplot2::theme(legend.position = "top")
print(p_msPAF_ts)

ggplot2::ggsave(file.path(FIG_DIR, "mixture_msPAF_timeseries_ditch22.png"),
                p_msPAF_ts, width = 180, height = 90, units = "mm", dpi = DPI,
                bg = "white")
ggplot2::ggsave(file.path(FIG_DIR, "mixture_msPAF_timeseries_ditch22.pdf"),
                p_msPAF_ts, width = 180, height = 90, units = "mm")

# Per-pesticide breakdown: daily acute PAF from each SSD source. The time
# patterns coincide by construction (both PAFs are monotone in the SAME
# ERAHUMED concentration series); the SSDs only shift the levels.
paf_cmp <- paf_ts |>
  left_join(
    get_results(sim, "risk", "ditch") |>
      filter(element_id == "d22", stressor_type == "chemical") |>
      select(date, chemical = stressor, paf_erahumed = paf_acute_one),
    by = c("date", "chemical")
  )
p_paf_facets <- paf_cmp |>
  filter(paf_erahumed > 0 | paf_ssdbuilder > 0) |>
  ggplot2::ggplot(ggplot2::aes(date)) +
  ggplot2::geom_line(ggplot2::aes(y = paf_erahumed, colour = "ERAHUMED SSDs"),
                     linewidth = 0.35) +
  ggplot2::geom_line(ggplot2::aes(y = paf_ssdbuilder, colour = "ssdbuilder SSDs"),
                     linewidth = 0.35, linetype = "dashed") +
  ggplot2::facet_wrap(~chemical, scales = "free_y", ncol = 2) +
  ggplot2::scale_colour_manual(values = c("#1B9E77", "#D95F02")) +
  ggplot2::scale_y_continuous(labels = scales::label_scientific()) +
  ggplot2::labs(x = NULL, y = "Acute PAF", colour = NULL) +
  ggplot2::theme_minimal(base_size = 8) +
  ggplot2::theme(legend.position = "top",
                 strip.text = ggplot2::element_text(face = "bold"))
print(p_paf_facets)

ggplot2::ggsave(file.path(FIG_DIR, "mixture_PAF_by_pesticide_ditch22.png"),
                p_paf_facets, width = 180, height = 130, units = "mm", dpi = DPI,
                bg = "white")
ggplot2::ggsave(file.path(FIG_DIR, "mixture_PAF_by_pesticide_ditch22.pdf"),
                p_paf_facets, width = 180, height = 130, units = "mm")

