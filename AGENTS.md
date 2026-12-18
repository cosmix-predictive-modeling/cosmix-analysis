# Project memory — cosmix-analysis

## Repo

COSMIX paper repo (Gherardi et al., pesticide effects on freshwater mesocosms via ML).
- `R/cosmix/` — box module (data prep, models, evaluation); loaded by `.Rprofile` as `cosmix`.
- `R/analyses/ensemble_setup.R` — loads `exports/ensemble.rds` (serialized stacked ensemble) + `proba_*` helpers; `ensemble$predict_proba(df)` → [N x 3] probabilities, columns `y_levels = c("0","1","2")` (0 no effect, 1 slight, 2 clear).
- Training data: `cosmix$data_train` (preprocessed, 8001 rows, 83 pesticides); raw: `cosmix$data_train_raw`.
- Ensemble input feature `paf_acute` = `pnorm(log10(conc_ug_L / 1e3), mu_log10_mg_L_acute, sd_log10_acute)` per pesticide (SSD from `cosmix.data::cosmix_cases`), then min-max scaled with training range.

## Mixture baseline (R/analyses/mixture.R)

Implements manuscript/COSMIX_mixture_baseline_methods.docx: concentration addition (CA) within shared-TMoA groups on the concentration scale (µg/L), independent action (IA) across groups; single-pesticide curves from the ensemble over a 200-point grid per pesticide, made monotone (cummax). Out-of-range mixtures clamped to curve boundaries (flat extrapolation), counted in `n_clamped`. Batched ensemble prediction (chunks of 5000 rows) — kNN-Gower dominates runtime (~1.5 ms/row).

Key facts / gotchas:
- `ssdbuilder::build_ssd()` expects CAS **without hyphens** ("131860338"); with hyphens it silently returns 0 rows; with a valid-but-absent CAS it THROWS ("argument is of length zero") — `quiet_build_ssd` wraps it in tryCatch. compound_type always set to `"fungicide"` per user spec. mu/sd are log10 **mg/L**.
- CAS numbers verified 2026-12-14 (user caught invented ones): Cycloxydim **101205-02-1**, Difenoconazole **119446-68-3**, Penoxsulam **219714-96-2**. With the correct CAS, difenoconazole HAS an ECOTOX acute SSD (mu −0.81, sd 1.18, n=12, source "ecotox"); the cosmix-mean fallback now applies only to cycloxydim (n=1, degenerate) and penoxsulam (n=0). Results were unchanged (affected chemicals are clamped at the grid minimum anyway).
- ERAHUMED `cw_kg_m3` → µg/L: **× 1e6** (confirmed via erahumed's `rq_acute = 1e6 * cw_kg_m3 / pnec_ug_L`). An earlier ×1000 conversion was wrong.
- TMoA for mixtures comes ONLY from `TMOA_TABLE` in mixture.R (manual, user-owned). For chemicals present in the COSMIX DB, use the exact COSMIX `pesticide_tmoa` labels (azoxystrobin "Respiration inhibitor", bentazone "Photosynthesis inhibitor"); otherwise erahumed `tmoa_id` (Acetamiprid NicotinicAcetylcholine; Cycloxydim & Cyhalofop-butyl AcetylCoA; Difenoconazole Sterol_biosynthesis; MCPA Auxin_mimics; Penoxsulam AcetoLactate).
- The ensemble CAN predict pesticides absent from its training data: pass the name, base learners treat it as unknown (CatBoost/RF unseen level, kNN excludes from Gower, MLP UNK embedding). BUT the full identity block (tmoa, tmoa_group, type, henry, koc, kow) must be supplied — NAs break nnet (NaN) and glmnet for ANY pesticide. Identity features for the 6 non-COSMIX chemicals come from PPDB in `ERAHUMED_IDENTITY` (conventions = COSMIX DB: logP at pH 7/20°C, Henry Pa·m³/mol 25°C, Koc cm³/g; pipeline applies natural log to henry & koc then min-max with training range; difenoconazole uses Kfoc 3522 since PPDB Koc is blank). Penoxsulam (ALS/AHAS) mapped to "Other herbicide"/"Unclassified/other" (no ALS category in COSMIX).
- Scenario convention (case studies): conditions from first training row of a reference pesticide (chlorpyrifos), all 19 endpoints × {direct, indirect}; community endpoints under "Increase" are masked N/D in figures (not biologically relevant).

## Case study status (RUNS end-to-end)

ERAHUMED default scenario, Albufera lake, day of max acute msPAF: **2023-07-17**. Concentrations (µg/L): Acetamiprid 0.113, Azoxystrobin 0.041, Bentazone 18.1, Cycloxydim 0.296, Cyhalofop-butyl 4.5e-9, Difenoconazole 3.6e-3, MCPA 2.02, Penoxsulam 0.107.

Resolved (2026-12-02):
1. Difenoconazole/Penoxsulam (no ECOTOX SSD): fallback = MEAN of acute SSD params of all COSMIX DB pesticides (mu −0.63, sd 1.10, log10 mg/L), marked `source = "cosmix_mean"`.
2. All 8 chemicals predicted; unknown-pesticide mechanism confirmed on data_test (7 unseen pesticides) and empirically.
3. 7 TMoA groups (only AcetylCoA pair Cycloxydim+Cyhalofop-butyl gets CA; IA across groups). Results: S1 0.32–0.87 across scenarios; n_clamped 4–6/8 (most ERAHUMED concentrations below grid min → flat extrapolation).

Cycloxydim manual SSD (2026-12-18, mixture.R section 3b): no longer cosmix_mean. `manual_ssd_from_excel()` reads `aux_data/cycloxidim_ssd_data.xlsx` (sheet "Cycloxidim SSD data", LEFT "Acute data" block, parsed by content — headers are merged cells; rows with species + numeric "Conc (mg/L)"). 7 species, conc ×1e3 → µg/L, log10, mu = mean, sd = sample sd. Values: mu_log10_µg/L = 4.5298, sd = 0.7487 → pipeline scale (log10 mg/L): **mu = 1.5298, sd = 0.7487**, `source = "manual_excel"`, n = 7. Overrides via `manual_ssd_of()` (switch by chemical_name, return NULL = no override). Also note: ditch22 scenario variant exists (`mixture_ditch22.R`, ERAHUMED_MIXTURE_D22, mix_results_d22, p_mixture_d22).

Pending: docx (`COSMIX_mixture_baseline_methods_v2.docx`) results section still refers to the old dummy mixture — needs updating to the ERAHUMED case.

## Outputs

- `manuscript/figures/mixture_case_study.png|pdf` (180×200 mm, 300 dpi, style of ensemble.R case-study figures).
- `exports/mixture_case_study_predictions.csv`.
- Docx reorganized by user (Dec 2026): `mixture_join*.docx` are GONE. Current split: `manuscript/mixture_methods_AR.docx` (methods, Word equations) and `manuscript/mixture_casestudy.docx` (case-study methods + results + Figure 1, ERAHUMED-based; no equations; media/image1.png). Patched via xml2 whole-paragraph replacement preserving pPr (officer run-by-run replacement is NOT enough for multi-run paragraphs); the casestudy doc's SSD-fallback sentence now correctly says TWO pesticides (cycloxydim, penoxsulam) — NOTE: with the manual cycloxydim SSD (Dec 2026) only penoxsulam still uses the fallback.

## Ensemble case studies (2026-12-16)

- ensemble.R sections 10/15 changed: single-pesticide imidacloprid + chlorpyrifos case studies REPLACED by `CASE_PESTS <- c("atrazine", "azoxystrobin", "imidacloprid")`, results in `case_results_list` (one xlsx per pesticide in exports/).
- ONE combined figure: `manuscript/figures/case_study_paf25.png|pdf`, `facet_grid(effect_type ~ pesticide_name)` (pesticides as COLUMNS, Decrease/Increase rows), 180×205 mm (fits journal limit 232.8 mm incl. caption; fonts base 12, y labels 10, "N/D" size 3). CSV summaries per pesticide in manuscript/exports/<pest>_case_study_paf25.csv.
- Gotcha: after editing ensemble.R functions, re-eval the edited section before re-running in the live session (the in-memory function keeps old dimensions).
- Conc. at PAF 0.25 (qnorm of the DB SSD, formula validated: reproduces imidacloprid 6.85): atrazine 217, azoxystrobin 229, imidacloprid 6.85 µg/L.
- Paste-ready docx with updated Figure 3 caption + discussion paragraph + methods 2.6 sentence: `manuscript/exports/case_study_figure3_text_update_v2.docx` (TNR 12, normal paragraphs; scenario regimes differ per panel: atrazine multiple ×3, azoxystrobin multiple ×2, imidacloprid single-pulse).
