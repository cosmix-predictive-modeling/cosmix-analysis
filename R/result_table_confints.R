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


metrics <- setdiff(names(results)[-1], "ce_bits")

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
