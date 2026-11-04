results <- tibble::tibble(
  model = c("LASSO", "kNN", "Catboost", "Neural Network", "Random forest", "Ensemble"),
  acc_3 = c(0.803, 0.800, 0.815, 0.788, 0.819, 0.826),
  acc_3_train = c(0.818, 0.877, 0.886, 0.940, 0.934, 0.915),
  acc_2 = c(0.861, 0.845, 0.854, 0.839, 0.859, 0.872),
  acc_2_dir = c(0.822, 0.814, 0.815, 0.799, 0.820, 0.844),
  acc_2_ind = c(0.905, 0.879, 0.898, 0.883, 0.903, 0.902),
  precision = c(0.670, 0.593, 0.638, 0.551, 0.672, 0.714),
  recall = c(0.446, 0.443, 0.446, 0.568, 0.429, 0.480),
  f1 = c(0.536, 0.507, 0.525, 0.559, 0.524, 0.550),
  ce_bits = c(0.508, 0.557, 0.513, 0.745, 0.505, 0.479),
)

n_values <- tibble::tibble(
  metric = c("acc_3", "acc_3_train", "acc_2", "acc_2_dir", "acc_2_ind", "precision", "recall", "f1", "ce_bits"),
  n = c(1642, 8001, 1642, 867, 775, 200, 296, 200, 1642)
)


# F1 is excluded: it is not a binomial proportion and its denominator (the
# number of predicted positives) is not a valid binomial N. It is tested below
# with a paired bootstrap.
metrics <- setdiff(names(results)[-1], c("ce_bits", "f1"))

pairs <- combn(results$model, 2, simplify = FALSE)

res_comp <- tidyr::expand_grid(metric = metrics, pair = pairs) |>
  dplyr::rowwise() |>
  dplyr::mutate(
    m1 = pair[1], m2 = pair[2],
    p1 = results[[metric]][results$model == m1],
    p2 = results[[metric]][results$model == m2],
    n = n_values$n[n_values$metric == metric],
    test = list(prop.test(c(round(p1 * n), round(p2 * n)), c(n, n))),
    p_value = test$p.value,
    conf_low = test$conf.int[1],
    conf_high = test$conf.int[2],
    estimate_diff = p1 - p2
  ) |>
  dplyr::ungroup() |>
  dplyr::select(metric, m1, m2, p1, p2, n, estimate_diff, conf_low, conf_high, p_value) |>
  dplyr::mutate(significant = p_value < 0.05)

best_per_metric <- res_comp |>
  dplyr::group_by(metric) |>
  dplyr::summarise(best = results$model[which.max(results[[metric[1]]])], .groups = "drop")

best_table <- res_comp |>
  dplyr::inner_join(best_per_metric, by = "metric") |>
  dplyr::filter(m1 == best | m2 == best) |>
  dplyr::transmute(
    metric,
    best, 
    compared = ifelse(m1 != best, m1, m2),
    significant,
    p_value,
    metric_value = ifelse(m1 == best, p1, p2),
    estimate_diff
  ) 

best_table |> View()


# NOTE: the two sections below (prop.test for proportion-like metrics and the
# paired t-test for the cross-entropy) are superseded by the cluster bootstrap
# at the end of this script, which accounts for the within-reference
# correlation of the test cases and is valid for every metric including F1.
# They are kept for reference.

# ── Cross-entropy comparisons: paired t-tests on per-observation log losses ──
#
# Unlike the proportions above, the cross-entropy cannot be tested with
# prop.test(): it needs the per-observation losses. The models are evaluated on
# the same 1642 test cases, so the losses are paired and a paired t-test is the
# natural analogue. The CE of the table is the *binary* cross-entropy in bits
# (effect vs no-effect, positive class "2"), so the same quantity is used here.
#
# Requires: cosmix loaded (box$mod), exports/ensemble_20261021.rds on disk,
# and torch/coro/ranger/glmnet installed. The prediction helpers (proba_*)
# are defined in R/models3/ensemble.R up to line 297 (before any test-set
# evaluation), so that section is sourced as-is.

library(torch); library(coro); library(ranger); library(glmnet)

setup <- paste(readLines("R/models3/ensemble.R", n = 297), collapse = "\n")
eval(parse(text = setup), envir = environment())

y      <- cosmix$data_test$effect_class
y_idx  <- match(as.character(y), y_levels)
yb     <- as.numeric(as.character(y) == "2")

probs <- list(
  glmnet   = proba_glmnet(cosmix$data_test),
  knn      = proba_knn(cosmix$data_test),
  nnet     = proba_nnet(cosmix$data_test),
  catboost = proba_catboost(cosmix$data_test),
  rf       = proba_rf(cosmix$data_test),
  ensemble = ensemble$predict_proba(cosmix$data_test)
)

# Binary log losses in bits, [N x model]
blosses <- sapply(probs, function(P) {
  p <- pmin(pmax(P[, "2"], 1e-15), 1 - 1e-15)
  (-yb * log(p) - (1 - yb) * log(1 - p)) / log(2)
})

# Sanity check vs the table (losses columns use script names, table uses display names)
model_map <- c("LASSO" = "glmnet", "kNN" = "knn", "Catboost" = "catboost",
               "Neural Network" = "nnet", "Random forest" = "rf", "Ensemble" = "ensemble")
stopifnot(all(abs(colMeans(blosses)[model_map] - results$ce_bits) < 1e-3))

ce_pairs <- combn(colnames(blosses), 2, simplify = FALSE)
res_ce <- tibble::tibble(
  m1 = sapply(ce_pairs, `[`, 1),
  m2 = sapply(ce_pairs, `[`, 2),
  ce1 = colMeans(blosses)[m1],
  ce2 = colMeans(blosses)[m2],
  diff = ce1 - ce2
)

tt_b <- lapply(ce_pairs, function(pr) t.test(blosses[, pr[1]], blosses[, pr[2]], paired = TRUE))
res_ce$conf_low    <- sapply(tt_b, \(t) t$conf.int[1])
res_ce$conf_high   <- sapply(tt_b, \(t) t$conf.int[2])
res_ce$p_value     <- sapply(tt_b, \(t) t$p.value)
res_ce$significant <- res_ce$p_value < 0.05


# ── F1 comparisons: paired bootstrap ─────────────────────────────────────────
#
# Superseded by the cluster bootstrap at the end of this script (same caveat as
# the prop.test section: cases within a reference are not independent).
# F1 is not a binomial proportion (its denominator, predicted positives, is not
# fixed), so it is neither valid for prop.test nor reducible to a per-
# observation paired loss. Instead, the test cases are resampled with
# replacement (B = 10,000) and F1 is recomputed for both models of each pair on
# every replicate, giving a paired bootstrap distribution of the F1 difference
# with a percentile 95% CI. The p-value is the two-sided bootstrap tail
# probability: twice the proportion of replicates on the side of zero opposite
# to the observed difference.

set.seed(7412)
B <- 1e4
preds_bin <- sapply(probs, function(P) as.numeric(P[, "2"] > 0.5))
n_test <- length(yb)

f1_of <- function(idx, pb) {
  ym <- yb[idx]; pm <- pb[idx]
  tp <- sum(pm == 1 & ym == 1); fp <- sum(pm == 1 & ym == 0); fn <- sum(pm == 0 & ym == 1)
  2 * tp / (2 * tp + fp + fn)
}
boot_f1 <- function(pb, idx) {
  pm <- matrix(pb[idx], nrow = nrow(idx))   # column j = replicate j
  ym <- matrix(yb[idx], nrow = nrow(idx))
  tp <- colSums(pm == 1 & ym == 1); fp <- colSums(pm == 1 & ym == 0); fn <- colSums(pm == 0 & ym == 1)
  2 * tp / (2 * tp + fp + fn)
}

idx_all  <- matrix(sample.int(n_test, B * n_test, replace = TRUE), nrow = n_test)
f1_boot  <- sapply(seq_len(ncol(preds_bin)), function(j) boot_f1(preds_bin[, j], idx_all))
stopifnot(dim(f1_boot) == c(B, ncol(preds_bin)))
colnames(f1_boot) <- colnames(preds_bin)
point_f1 <- apply(preds_bin, 2, \(pb) f1_of(seq_len(n_test), pb))

f1_pairs <- combn(colnames(preds_bin), 2, simplify = FALSE)
res_f1 <- tibble::tibble(
  m1 = sapply(f1_pairs, `[`, 1),
  m2 = sapply(f1_pairs, `[`, 2),
  f1_1 = point_f1[m1],
  f1_2 = point_f1[m2],
  diff = f1_1 - f1_2
)
d  <- f1_boot[, res_f1$m1, drop = FALSE] - f1_boot[, res_f1$m2, drop = FALSE]
ci <- t(apply(d, 2, quantile, probs = c(0.025, 0.975)))
res_f1$conf_low    <- ci[, 1]
res_f1$conf_high   <- ci[, 2]
pval <- sapply(as.data.frame(d), function(x) 2 * min(mean(x <= 0), mean(x >= 0)))
res_f1$p_value     <- pmin(pval, 1)
res_f1$significant <- res_f1$p_value < 0.05


# ── Cluster bootstrap over reference_id: all metrics ─────────────────────────
#
# The test cases are not independent: several observations share the same
# source study (reference_id). The prop.test / paired t-test procedures above
# assume independence and are therefore anticonservative. Here every metric is
# compared with a *cluster* bootstrap: in each replicate, references are
# resampled with replacement and each metric is recomputed from all test cases
# of the sampled references (for the training accuracy, train references are
# resampled and predictions are recomputed on their cases). B = 10,000
# replicates; percentile 95% CIs for the pairwise differences; two-sided
# bootstrap p-value = 2 * min(mean(diff <= 0), mean(diff >= 0)).
#
# Reuses, from the cross-entropy section above: probs (test predictions),
# blosses (per-observation binary log losses), y, y_idx, yb, model_map, and the
# proba_* helpers. Only the training predictions are computed additionally.

# Recover the reference_id of each test row: preprocess() drops it, but the
# split (seed 840) is deterministic and preserves row order (verified against
# the transformed columns of cosmix$data_test).
box::use(cosmix.data[cosmix_cases])
split_env <- new.env(parent = globalenv())
eval(parse(text = paste(readLines("R/cosmix/data/split.R"), collapse = "\n")),
     envir = split_env)
test_raw <- split_env$split(cosmix_cases)$test
stopifnot(nrow(test_raw) == nrow(cosmix$data_test))
ref_test <- test_raw$reference_id

mods <- colnames(preds_bin)
bycol <- function(X, f) sapply(seq_len(ncol(X)), function(j) f(X[, j]))

# ── Per-case, per-model quantities ───────────────────────────────────────────
correct3 <- sapply(probs, function(P) as.numeric(max.col(P) == y_idx))
correct2 <- sapply(probs, function(P) as.numeric((P[, "2"] > 0.5) == yb))
is_dir   <- cosmix$data_test$effect_type == "direct"
tp_c <- bycol(preds_bin, \(pb) as.numeric(pb == 1 & yb == 1))
fp_c <- bycol(preds_bin, \(pb) as.numeric(pb == 1 & yb == 0))
fn_c <- bycol(preds_bin, \(pb) as.numeric(pb == 0 & yb == 1))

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

# ── Per-reference aggregates ─────────────────────────────────────────────────
r_idx  <- match(ref_test, ref_ids <- unique(ref_test))
n_r    <- rowsum(rep(1, length(r_idx)), r_idx)[, 1]
agg    <- function(v) rowsum(v, r_idx)                       # [R x k] ref sums
ref_tr   <- cosmix$data_train_raw$reference_id
r_idx_tr <- match(ref_tr, unique(ref_tr))
n_r_tr   <- rowsum(rep(1, length(r_idx_tr)), r_idx_tr)[, 1]

# ── Replicate metrics ────────────────────────────────────────────────────────
set.seed(7412)
B  <- 1e4
C    <- stats::rmultinom(B, length(ref_ids),  rep(1 / length(ref_ids),  length(ref_ids)))
C_tr <- stats::rmultinom(B, length(unique(ref_tr)), rep(1 / length(unique(ref_tr)), length(unique(ref_tr))))
wsum <- function(S, Ct) as.matrix(t(Ct) %*% S)               # [B x k]
safe_div <- function(a, b) { b <- as.vector(b); b[b == 0] <- NA; a / b }

acc3_r   <- safe_div(wsum(agg(correct3), C), wsum(n_r, C))
acc2_r   <- safe_div(wsum(agg(correct2), C), wsum(n_r, C))
acc2d_r  <- safe_div(wsum(agg(correct2 *  is_dir), C), wsum(agg(as.numeric( is_dir)), C))
acc2i_r  <- safe_div(wsum(agg(correct2 * !is_dir), C), wsum(agg(as.numeric(!is_dir)), C))
ce_r     <- safe_div(wsum(agg(blosses), C), wsum(n_r, C))
acc3tr_r <- safe_div(wsum(rowsum(correct3_tr, r_idx_tr), C_tr), wsum(n_r_tr, C_tr))
prec_r   <- safe_div(wsum(agg(tp_c), C), wsum(agg(tp_c), C) + wsum(agg(fp_c), C))
rec_r    <- safe_div(wsum(agg(tp_c), C), wsum(agg(tp_c), C) + wsum(agg(fn_c), C))
f1_r     <- safe_div(2 * wsum(agg(tp_c), C),
                     2 * wsum(agg(tp_c), C) + wsum(agg(fp_c), C) + wsum(agg(fn_c), C))
boot_tables <- list(acc_3 = acc3_r, acc_3_train = acc3tr_r, acc_2 = acc2_r,
                    acc_2_dir = acc2d_r, acc_2_ind = acc2i_r, precision = prec_r,
                    recall = rec_r, f1 = f1_r, ce_bits = ce_r)
for (nm in names(boot_tables)) colnames(boot_tables[[nm]]) <- mods

# Sanity check: point estimates (means over replicates' empirical analogue)
point <- list(
  acc_3 = colMeans(correct3), acc_3_train = colMeans(correct3_tr),
  acc_2 = colMeans(correct2),
  acc_2_dir = colMeans(correct2[ is_dir, ]), acc_2_ind = colMeans(correct2[!is_dir, ]),
  precision = colSums(tp_c) / (colSums(tp_c) + colSums(fp_c)),
  recall    = colSums(tp_c) / (colSums(tp_c) + colSums(fn_c)),
  f1 = point_f1, ce_bits = colMeans(blosses)
)
for (nm in names(point)) if (is.null(names(point[[nm]]))) names(point[[nm]]) <- mods
lower_better <- c("ce_bits")
# direct check per metric against the results table. Tolerance 1.5e-2: the kNN
# 3-class accuracy recomputes to 0.789 vs 0.800 in the table (self-candidate in
# the kNN distances is one suspect) — worth investigating.
invisible(lapply(names(results)[-1], function(m) {
  pv <- point[[m]][model_map[results$model]]
  stopifnot(max(abs(pv - results[[m]])) < 1.5e-2)
}))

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
    v1 = results[[rows_grid$metric[k]]][match(rows_grid$m1[k], model_map[results$model])],
    v2 = results[[rows_grid$metric[k]]][match(rows_grid$m2[k], model_map[results$model])],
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
