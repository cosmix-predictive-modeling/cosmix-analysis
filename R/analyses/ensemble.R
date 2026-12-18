source("R/analyses/ensemble_setup.R")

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
# Same procedure as analyses/catboost.R, section 13, applied to the ensemble:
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

ggsave("manuscript/figures/ensemble_permutation_importance.png", p_perm,
       width = 175, height = 110, units = "mm", dpi = 300, bg = "white")
ggsave("manuscript/figures/ensemble_permutation_importance.pdf", p_perm,
       width = 175, height = 110, units = "mm")


# ── 9) ICE curves for the ensemble ───────────────────────────────────────────
# Same pipeline as R/plots/ice_catboost_predictions.R + ice_catboost_plots.R,
# with the ensemble as the predictor. For every observation in the pooled
# train+test reference set, class probabilities are predicted while varying
# the acute PAF (paf_acute, itself a fraction bounded in [0, 1]) over a
# common grid in [0, 1]; all other predictors are held at their observed
# values. Output: manuscript/exports/ice_ensemble_predictions_<STAMP>.rds and the
# manuscript figures in manuscript/figures/ (main panel, supporting S1-S6 and the
# imidacloprid case-study figure).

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
ICE_OUT   <- sprintf("manuscript/exports/ice_ensemble_predictions_%s.rds", format(Sys.Date(), "%Y%m%d"))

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

# ── 9c) Figures ──────────────────────────────────────────────────────────────
# All manuscript ICE figures (main panel + supporting figures S1-S6, grouped
# by endpoint group as in Section 2.1) are produced from the in-memory `ice`
# table by section 15 at the end of this script. The imidacloprid case-study
# figure is produced there too, once `imi_results` is available.



# ── 10) Imidacloprid study case 

library(dplyr)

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

# The proba helpers (including proba_catboost, which forces the full y_levels
# column names) also work with the constant dummy, so the ensemble's
# predict_proba can be used directly.
P_imi <- ensemble$predict_proba(imidacloprid_data)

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

# ── 10b) Case-study figure ───────────────────────────────────────────────────
# Produced by section 15 at the end of this script, together with the summary
# table manuscript/exports/imidacloprid_case_study_paf25.csv used for the results text.



# ── 10c) Chlorpyrifos study case ─────────────────────────────────────────────
# Same setup as section 10, with the first chlorpyrifos example in data_train.

chlorpyrifos_data <- data_train |>
  filter(pesticide == "chlorpyrifos") |>
  slice(1) |>  # Verified that this is representative
  select(-c(paf_acute, endpoint, endpoint_group, effect_class, effect_type)) |>
  cross_join( unique(select(data_train, endpoint, endpoint_group)) ) |>
  cross_join(tibble(paf_acute = seq(from = 0, to = 1, by = 0.01))) |>
  # The models need effect_type; chlorpyrifos is predicted under both
  # direct and indirect exposure. effect_class is a 3-level dummy (only
  # consumed by prepare_data, never by the predictors).
  mutate(effect_class = factor("0", levels = y_levels)) |>
  cross_join(tibble(effect_type = c("direct", "indirect")))

P_chl <- ensemble$predict_proba(chlorpyrifos_data)

chl_results <- chlorpyrifos_data |>
  select(-effect_class) |>
  mutate(
    p_class0        = P_chl[, "0"],
    p_class1        = P_chl[, "1"],
    p_effect        = P_chl[, "2"],
    predicted_class = y_levels[max.col(P_chl, ties.method = "first")]
  )

write_xlsx(chl_results, "exports/chlorpyrifos_case_study_predictions.xlsx")

# ── 10d) Chlorpyrifos case-study figure ──────────────────────────────────────
# Produced by section 15 (make_case_figure), together with the summary table
# manuscript/exports/chlorpyrifos_case_study_paf25.csv used for the results text.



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

TAB_DIR <- "manuscript/exports/tables"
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

# Point-estimate AUC: auc_of() is defined in section 11.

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


# ── 15) ICE figures for the manuscript (main + supporting + case study) ──────
# Generates the final ICE figures from the ensemble ICE predictions:
#   1 main figure: 6 selected endpoints x 3 pesticide types
#   6 supporting figures: endpoints grouped as in Section 2.1 of the manuscript
#   2 case-study figures (imidacloprid and chlorpyrifos): stacked class
#     probabilities at acute PAF = 0.25, endpoints ordered as agreed with the
#     supervisor
# Terminology: effect_type direct/indirect is displayed as decrease/increase.
# Self-contained: uses the in-memory `ice` table (section 9) if present,
# otherwise loads the latest exports/ice_ensemble_predictions_<STAMP>.rds.
# Each case-study figure requires the corresponding `*_results` table
# (sections 10 and 10c).

library(tidyr)

FIG_DIR <- "manuscript/figures"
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

# Community-level endpoints: under indirect effects (Increase) the model makes
# a formal prediction, but only the decrease case is biologically relevant.
# In the case-study figures these Increase bars are replaced by a grey
# "not biologically relevant" band (kept for row alignment across panels).
COMMUNITY_EPS <- c("phytoplankton_comm", "zooplankton_comm",
                   "macroinvertebrates_comm")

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

if (!exists("ice", envir = globalenv())) {
  ice_files <- sort(list.files("manuscript/exports", pattern = "^ice_ensemble_predictions_.*\\.rds$",
                               full.names = TRUE))
  ice <- readRDS(tail(ice_files, 1))
  cat("Loaded", tail(ice_files, 1), "\n")
}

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

# ------------------------- Case-study figures --------------------------------
# One figure per case-study pesticide. Requires the corresponding
# `*_results` table (section 10 for imidacloprid, 10c for chlorpyrifos);
# they are always available at this point of the script since the case
# studies are computed before this section runs.

make_case_figure <- function(case_results, pesticide_name) {

  results_name <- deparse(substitute(case_results))
  if (!exists(results_name, envir = globalenv())) {
    stop(results_name, " not found: run the corresponding case-study ",
         "section first before producing the figure.")
  }

  case_lab <- case_results |>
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

  # Replace the biologically irrelevant Increase bars of the community
  # endpoints by a grey band with a note (rows kept for panel alignment).
  # The y scale gets explicit limits: layer-specific data (e.g. geom_text,
  # which only contains the community endpoints) would otherwise reorder the
  # axis, since unused levels are dropped per layer during scale training.
  excl_rows <- case_lab |>
    filter(endpoint %in% unname(END_LABELS[COMMUNITY_EPS]),
           effect_type == "indirect") |>
    distinct(endpoint, effect_type)
  case_bars <- case_lab |>
    dplyr::anti_join(excl_rows, by = c("endpoint", "effect_type"))
  max_prob <- max(case_bars$prob)
  excl_rows$x_mid <- max_prob / 2

  p_case <- ggplot(case_lab, aes(prob, endpoint, fill = class)) +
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

  save_fig(p_case, paste0(pesticide_name, "_case_study_paf25"),
           width = 180, height = 200)

  # Case-study numbers at acute PAF = 0.25 for the results text
  cat("\n--- Case study at acute PAF = 0.25:", pesticide_name, "---\n")
  case_tab <- case_results |>
    filter(abs(paf_acute - 0.25) < 1e-9) |>
    mutate(endpoint = unname(END_LABELS[endpoint])) |>
    arrange(match(endpoint, unname(END_LABELS[CASE_ORDER]))) |>
    select(endpoint, effect_type, p_class0, p_class1, p_effect)
  print(as.data.frame(case_tab), digits = 2, row.names = FALSE)
  write.csv(case_tab,
            file.path("manuscript/exports", paste0(pesticide_name, "_case_study_paf25.csv")),
            row.names = FALSE)
}

make_ice_figures()
make_case_figure(imi_results, "imidacloprid")
make_case_figure(chl_results, "chlorpyrifos")
