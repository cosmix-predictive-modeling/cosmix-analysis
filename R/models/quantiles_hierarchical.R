# FINAL: ejecutar run_hierarchical_threshold_cv_final() (uso al final).
# Selecciona n_min con un solo nivel CV; ajusta umbrales por accuracy de training.
# El helper inferior conserva un modo CV opcional por compatibilidad, pero
# la funcion FINAL siempre usa selection_mode = "training": no hay CV interna.
#
# Jerarquia: (endpoint, pesticide) -> (endpoint, pesticide_tmoa)
#           -> (endpoint, pesticide_type). Minimo: min_n filas, no por clase,
# solo para pesticide y pesticide_tmoa. pesticide_type requiere solo una fila.
# Positivo: effect_class != 0. Regla: hu_log > threshold.
# Solo R base + stats. Accuracy simple para seleccionar y evaluar.
#
# Se conserva la seleccion por percentiles del script anterior: cada nodo
# selecciona su percentil con predicciones de validacion de los folds dados.
# Solo participan folds con >= min_n filas de ese nodo en entrenamiento.
# Si un nodo tiene >= min_n filas totales pero no soporte CV (p.ej., todos
# sus pesticidas estan en el mismo fold), se ajusta por accuracy de training
# y se identifica como training_accuracy_no_cv. NO se presenta como ajuste CV.
# Esto conserva exactamente la regla de elegibilidad N >= min_n.
# Los scores de seleccion son scores de tuning, no evaluacion independiente.
# Transformaciones previas de hu_log deben ajustarse dentro de cada fold
# para una CV estricta; este script recibe hu_log ya preparado y finito.

run_hierarchical_threshold_cv <- function(data_train, data_test, foldid,
                                           min_n = 10L,
                                           probs = seq(0, 1, by = 0.01),
                                           selection_mode = c("cv", "training")) {
  selection_mode <- match.arg(selection_mode)
  levels <- c("pesticide", "pesticide_tmoa", "pesticide_type")
  prepare <- function(data, label) {
    required <- c("hu_log", "endpoint", levels, "effect_class")
    if (!all(required %in% names(data))) stop(label, ": faltan columnas requeridas.")
    data <- as.data.frame(data)
    if (!nrow(data)) stop(label, ": dataset vacio.")
    if (!is.numeric(data$hu_log) || any(!is.finite(data$hu_log))) {
      stop(label, ": hu_log debe ser numerico, finito y sin NA.")
    }
    for (col in c("endpoint", levels)) {
      data[[col]] <- trimws(as.character(data[[col]]))
      data[[col]][!is.na(data[[col]]) & data[[col]] == ""] <- NA_character_
    }
    if (anyNA(data$endpoint)) stop(label, ": endpoint no puede faltar.")
    y <- as.character(data$effect_class)
    if (anyNA(y) || any(!y %in% c("0", "1", "2"))) {
      stop(label, ": effect_class debe contener 0, 1 o 2, sin NA.")
    }
    data$truth <- as.integer(y != "0")
    data
  }
  train <- prepare(data_train, "Training")
  test <- prepare(data_test, "Test")
  if (length(min_n) != 1L || !is.numeric(min_n) || !is.finite(min_n) ||
      min_n < 1 || min_n != as.integer(min_n)) stop("min_n debe ser entero positivo.")
  if (length(foldid) != nrow(train) || anyNA(foldid) ||
      (selection_mode == "cv" && length(unique(foldid)) < 2L)) {
    stop("foldid debe corresponder a las filas de training; seleccion CV requiere >=2 folds.")
  }
  folds <- as.character(foldid)
  if (!is.numeric(probs) || !length(probs) || any(!is.finite(probs)) ||
      any(probs < 0 | probs > 1)) stop("probs debe estar entre 0 y 1.")
  probs <- sort(unique(probs))
  candidates <- c(-1, probs, 2) # -1: siempre positivo; 2: siempre negativo.
  cuts_for <- function(x) c(-Inf, as.numeric(stats::quantile(
    x, probs, names = FALSE, type = 1)), Inf)
  best_index <- function(scores) {
    best <- which(is.finite(scores) & scores >= max(scores, na.rm = TRUE) - 1e-12)
    best[order(abs(candidates[best] - 0.5), candidates[best])][1L]
  }

  # Canonizar cada TMOA al tipo mas frecuente por numero de filas de training.
  # Empates: orden lexicografico (radix), independiente del orden de las filas.
  learn_type_map <- function(data) {
    known <- data[stats::complete.cases(data[c("pesticide_tmoa", "pesticide_type")]), ]
    tmoas <- sort(unique(known$pesticide_tmoa), method = "radix")
    rows <- lapply(tmoas, function(tmoa) {
      counts <- table(known$pesticide_type[known$pesticide_tmoa == tmoa])
      winners <- sort(names(counts)[counts == max(counts)], method = "radix")
      data.frame(pesticide_tmoa = tmoa, pesticide_type = winners[1L],
                 n_majority = as.integer(max(counts)), n_total = sum(counts),
                 n_types = length(counts), tied = length(winners) > 1L)
    })
    if (length(rows)) do.call(rbind, rows) else data.frame(
      pesticide_tmoa = character(), pesticide_type = character(),
      n_majority = integer(), n_total = integer(), n_types = integer(), tied = logical())
  }
  apply_type_map <- function(data, mapping) {
    j <- match(data$pesticide_tmoa, mapping$pesticide_tmoa)
    found <- !is.na(j)
    data$pesticide_type[found] <- mapping$pesticide_type[j[found]]
    # Para TMOA desconocido en training se conserva el tipo recibido.
    data
  }
  original_train <- train
  type_map <- learn_type_map(original_train)
  train <- apply_type_map(train, type_map)
  test$pesticide_type_original <- test$pesticide_type
  test <- apply_type_map(test, type_map)
  # Cada fold aprende su propio mapa, sin contar las filas de validacion.
  fold_data <- lapply(if (selection_mode == "cv") unique(folds) else character(), function(f) {
    analysis <- original_train[folds != f, , drop = FALSE]
    assessment <- original_train[folds == f, , drop = FALSE]
    mapping <- learn_type_map(analysis)
    list(analysis = apply_type_map(analysis, mapping),
         assessment = apply_type_map(assessment, mapping),
         assessment_rows = which(folds == f))
  })

  # Comprobar las demas relaciones despues de canonizar los tipos.
  # Incluir ambos conjuntos detecta tambien etiquetas inconsistentes en test;
  # ninguna etiqueta del outcome interviene en estas comprobaciones.
  hierarchy <- rbind(train[levels], test[levels])
  for (pair in list(c("pesticide", "pesticide_tmoa"),
                    c("pesticide", "pesticide_type"))) {
    known <- hierarchy[stats::complete.cases(hierarchy[pair]), pair, drop = FALSE]
    mapping <- unique(known)
    if (anyDuplicated(mapping[[pair[1L]]])) {
      stop("Jerarquia inconsistente: ", pair[1L], " tiene varios ", pair[2L], ".")
    }
  }

  nodes <- list()
  curves <- list()
  for (level in levels) {
    groups <- unique(train[!is.na(train[[level]]), c("endpoint", level), drop = FALSE])
    for (g in seq_len(nrow(groups))) {
      endpoint_value <- groups$endpoint[g]
      group_value <- groups[[level]][g]
      ii <- which(train$endpoint == endpoint_value & train[[level]] == group_value)
      x <- train$hu_log[ii]
      y <- train$truth[ii]
      ff <- folds[ii]
      n_group <- length(ii)
      cut <- percentile <- cv_accuracy <- NA_real_
      n_cv <- n_cv_folds <- 0L
      method <- "insufficient_n"
      required_n <- if (level == "pesticide_type") 1L else min_n
      if (n_group >= required_n) {
        oof <- matrix(NA_integer_, nrow = nrow(train), ncol = length(candidates))
        for (fd in fold_data) {
          analysis <- which(fd$analysis$endpoint == endpoint_value &
                              fd$analysis[[level]] == group_value)
          assessment <- which(fd$assessment$endpoint == endpoint_value &
                                fd$assessment[[level]] == group_value)
          if (length(analysis) < required_n || !length(assessment)) next
          oof[fd$assessment_rows[assessment], ] <- outer(
            fd$assessment$hu_log[assessment],
            cuts_for(fd$analysis$hu_log[analysis]), ">") * 1L
        }
        available <- !is.na(oof[, 1L])
        n_cv <- sum(available)
        n_cv_folds <- length(unique(folds[available]))
        if (n_cv > 0L) {
          scores <- colMeans(oof[available, , drop = FALSE] == train$truth[available])
          method <- "cv_accuracy"
        } else {
          # Sin validacion posible para este nodo: ajuste explicito por training.
          scores <- colMeans((outer(x, cuts_for(x), ">") * 1L) == y)
          method <- if (selection_mode == "training") "training_accuracy" else "training_accuracy_no_cv"
        }
        j <- best_index(scores)
        cut <- cuts_for(x)[j]
        percentile <- candidates[j]
        if (method == "cv_accuracy") cv_accuracy <- scores[j]
        curves[[length(curves) + 1L]] <- data.frame(
          endpoint = endpoint_value, level = level, group = group_value,
          candidate_percentile = candidates, selection_accuracy = scores,
          fit_method = method, n_cv = n_cv, n_cv_folds = n_cv_folds
        )
      }
      nodes[[length(nodes) + 1L]] <- data.frame(
        endpoint = endpoint_value, level = level, group = group_value,
        n_train = n_group, required_n = required_n,
        n_negative = sum(y == 0L), n_positive = sum(y == 1L),
        selected_percentile = percentile, threshold = cut,
        cv_accuracy = cv_accuracy, n_cv = n_cv, n_cv_folds = n_cv_folds,
        fit_method = method
      )
    }
  }
  thresholds <- if (length(nodes)) do.call(rbind, nodes) else data.frame(
    endpoint = character(), level = character(), group = character(),
    n_train = integer(), required_n = integer(), n_negative = integer(), n_positive = integer(),
    selected_percentile = numeric(), threshold = numeric(), cv_accuracy = numeric(),
    n_cv = integer(), n_cv_folds = integer(), fit_method = character()
  )

  # Primero el nivel mas especifico; nunca se sobrescribe una regla ya asignada.
  test$threshold <- NA_real_
  test$prediction <- NA_integer_
  test$level_used <- NA_character_
  test$group_used <- NA_character_
  test$n_train_used <- NA_integer_
  test$fit_method <- NA_character_
  test$prediction_status <- "no_available_training_rule"
  for (level in levels) {
    rules <- thresholds[thresholds$level == level &
                          thresholds$n_train >= thresholds$required_n, , drop = FALSE]
    for (g in seq_len(nrow(rules))) {
      rule <- rules[g, ]
      ii <- which(is.na(test$prediction) & test$endpoint == rule$endpoint &
                    !is.na(test[[level]]) & test[[level]] == rule$group)
      test$threshold[ii] <- rule$threshold
      test$prediction[ii] <- as.integer(test$hu_log[ii] > rule$threshold)
      test$level_used[ii] <- level
      test$group_used[ii] <- rule$group
      test$n_train_used[ii] <- rule$n_train
      test$fit_method[ii] <- rule$fit_method
      test$prediction_status[ii] <- "ok"
    }
  }
  metrics <- function(data) {
    predicted <- !is.na(data$prediction)
    ok <- predicted & !is.na(data$truth)
    y <- data$truth[ok]
    p <- data$prediction[ok]
    tp <- sum(y == 1L & p == 1L)
    tn <- sum(y == 0L & p == 0L)
    fp <- sum(y == 0L & p == 1L)
    fn <- sum(y == 1L & p == 0L)
    divide <- function(a, b) if (b > 0) a / b else NA_real_
    sensitivity <- divide(tp, tp + fn)
    specificity <- divide(tn, tn + fp)
    data.frame(
      n_total = nrow(data), n_predicted = sum(predicted), n_evaluated = sum(ok),
      coverage = divide(sum(predicted), nrow(data)),
      tp = tp, tn = tn, fp = fp, fn = fn,
      accuracy = divide(tp + tn, sum(ok)),
      sensitivity = sensitivity, specificity = specificity,
      balanced_accuracy = (sensitivity + specificity) / 2,
      precision = divide(tp, tp + fp),
      f1 = divide(2 * tp, 2 * tp + fp + fn)
    )
  }
  group_metrics <- function(cols) {
    groups <- unique(test[cols])
    do.call(rbind, lapply(seq_len(nrow(groups)), function(g) {
      ii <- rep(TRUE, nrow(test))
      for (col in cols) {
        value <- groups[[col]][g]
        ii <- ii & if (is.na(value)) is.na(test[[col]]) else
          (!is.na(test[[col]]) & test[[col]] == value)
      }
      cbind(groups[g, , drop = FALSE], metrics(test[ii, , drop = FALSE]))
    }))
  }
  n_without_cv <- sum(thresholds$fit_method == "training_accuracy_no_cv")
  if (n_without_cv) warning(n_without_cv, " nodos ajustados por accuracy de training por falta de soporte CV; ver fit_method.")
  if (anyNA(test$prediction)) warning(sum(is.na(test$prediction)), " filas de test sin prediccion; ver coverage.")
  list(thresholds = thresholds, type_mapping = type_map,
       cv_results = if (length(curves)) do.call(rbind, curves) else data.frame(),
       test_predictions = test, test_metrics = metrics(test),
       test_metrics_by_group = group_metrics(c("endpoint", "pesticide_type")),
       test_metrics_by_level = group_metrics("level_used"),
       test_confusion = table(truth = factor(test$truth, levels = 0:1),
                              prediction = factor(test$prediction, levels = 0:1),
                              useNA = "ifany"),
       min_n = min_n)
}

# results <- run_hierarchical_threshold_cv(
#   cosmix$data_train, cosmix$data_test, cosmix$foldid, min_n = 10
# )
# results$thresholds
# results$test_metrics
# results$test_metrics_by_level
# results$test_predictions

# -----------------------------------------------------------------------------
# FINAL ENTRY POINT: tune minimum sample size with ONE cross-validation level.
# For each n_min and each supplied fold, fit thresholds by training accuracy
# on the other folds, then evaluate the held-out fold. There is NO inner CV.
# The TMOA mapping, counts and thresholds use only the fold's training data.
#
# Selection score = correct predictions / ALL validation rows.
# Abstentions count as incorrect for this score. Conditional accuracy and
# coverage are also reported. Ties prefer greater coverage, then smaller N.
# The winning CV score is a tuning score, not an unbiased performance estimate.
# Final held-out test metrics are the independent evaluation.
# Inputs must contain finite hu_log values. Any data-dependent preprocessing
# done upstream must also be fitted within folds for fully isolated CV.

run_hierarchical_threshold_cv_final <- function(
    data_train, data_test, foldid,
    n_min_grid = c(5L, 10L, 15L, 20L, 30L, 50L),
    probs = seq(0, 1, by = 0.01), verbose = TRUE) {
  if (!is.numeric(n_min_grid) || !length(n_min_grid) ||
      any(!is.finite(n_min_grid)) || any(n_min_grid < 1) ||
      any(n_min_grid != floor(n_min_grid))) {
    stop("n_min_grid must contain positive integers.")
  }
  n_min_grid <- sort(unique(n_min_grid))
  if (length(foldid) != nrow(data_train) || anyNA(foldid)) {
    stop("foldid must match the training rows, in the same order, without NA.")
  }
  folds <- as.character(foldid)
  outer_ids <- unique(folds)
  if (length(outer_ids) < 2L) stop("CV requires at least two distinct folds.")
  train <- as.data.frame(data_train)
  truth <- as.character(train$effect_class)
  if (length(truth) != nrow(train) || anyNA(truth) ||
      any(!truth %in% c("0", "1", "2"))) stop("Training effect_class must contain 0, 1 or 2.")
  truth <- as.integer(truth != "0")

  # Capture expected coverage/support warnings in returned diagnostics.
  # Unexpected warnings remain visible.
  fit_capture <- function(...) {
    notes <- character()
    value <- withCallingHandlers(run_hierarchical_threshold_cv(...), warning = function(w) {
      msg <- conditionMessage(w)
      expected <- grepl("nodos ajustados por accuracy de training|filas de test sin prediccion", msg)
      if (expected) {
        notes <<- c(notes, msg)
        invokeRestart("muffleWarning")
      }
    })
    list(value = value, notes = paste(unique(notes), collapse = " | "))
  }
  score_predictions <- function(y, pred) {
    available <- !is.na(pred)
    correct <- sum(pred[available] == y[available])
    data.frame(
      n_total = length(y), n_predicted = sum(available), n_correct = correct,
      coverage = mean(available),
      selection_accuracy = correct / length(y),
      accuracy_on_predicted = if (any(available)) correct / sum(available) else NA_real_
    )
  }
  score_rows <- list()
  fold_rows <- list()
  prediction_rows <- list()
  for (n_min in n_min_grid) {
    if (verbose) message("CV: n_min = ", n_min)
    oof <- data.frame(row_id = seq_len(nrow(train)), foldid = folds,
                      truth = truth, prediction = NA_integer_,
                      level_used = NA_character_, group_used = NA_character_,
                      n_train_used = NA_integer_, threshold = NA_real_,
                      fit_method = NA_character_)
    for (f in outer_ids) {
      analysis <- folds != f
      assessment <- folds == f
      fit <- fit_capture(
        data_train = train[analysis, , drop = FALSE],
        data_test = train[assessment, , drop = FALSE],
        foldid = folds[analysis], min_n = n_min, probs = probs,
        selection_mode = "training"
      )
      predictions <- fit$value$test_predictions
      cols <- c("prediction", "level_used", "group_used", "n_train_used",
                "threshold", "fit_method")
      oof[assessment, cols] <- predictions[cols]
      fold_rows[[length(fold_rows) + 1L]] <- cbind(
        data.frame(n_min = n_min, fold = f),
        score_predictions(truth[assessment], predictions$prediction),
        data.frame(diagnostics = fit$notes)
      )
    }
    score_rows[[length(score_rows) + 1L]] <- cbind(
      data.frame(n_min = n_min), score_predictions(truth, oof$prediction)
    )
    oof$n_min <- n_min
    prediction_rows[[length(prediction_rows) + 1L]] <- oof
  }
  cv_n_min <- do.call(rbind, score_rows)
  cv_by_fold <- do.call(rbind, fold_rows)
  cv_predictions <- do.call(rbind, prediction_rows)
  rownames(cv_n_min) <- rownames(cv_by_fold) <- rownames(cv_predictions) <- NULL
  if (!any(cv_n_min$n_predicted > 0L)) {
    stop("No candidate produced any CV predictions. Try smaller n_min values or inspect group/fold support.")
  }
  best <- order(-cv_n_min$selection_accuracy, -cv_n_min$coverage, cv_n_min$n_min)[1L]
  best_n_min <- cv_n_min$n_min[best]
  if (verbose) message("Selected n_min = ", best_n_min,
                       "; fitting thresholds on full training and evaluating final test.")
  # Only now access the final test set. It cannot select n_min or thresholds.
  final <- run_hierarchical_threshold_cv(
    data_train = data_train, data_test = data_test, foldid = foldid,
    min_n = best_n_min, probs = probs, selection_mode = "training"
  )
  final$best_n_min <- best_n_min
  final$cv_n_min <- cv_n_min
  final$cv_n_min_by_fold <- cv_by_fold
  final$cv_n_min_predictions <- cv_predictions
  final$cv_selected_predictions <- cv_predictions[cv_predictions$n_min == best_n_min, , drop = FALSE]
  # Original accuracy remains conditional on a prediction; expose the same
  # full-denominator score used for tuning alongside all original metrics.
  final$test_metrics$accuracy_all_rows <-
    (final$test_metrics$tp + final$test_metrics$tn) / final$test_metrics$n_total
  final
}

results <- run_hierarchical_threshold_cv_final(
  data_train = cosmix$data_train,
  data_test = cosmix$data_test,
  foldid = cosmix$make_pesticide_folds(cosmix$data_train),
  n_min_grid = 75:85
)

results$best_n_min
results$cv_n_min
results$test_metrics
results$test_metrics_by_level
results$test_predictions

library(dplyr)


thresholds_df <- results$test_predictions |>
  dplyr::distinct(pesticide, endpoint, threshold, level_used, group_used, n_train_used)

train_df <- cosmix$data_train |>
  inner_join(thresholds_df, by = c("pesticide", "endpoint")) |>
  transmute(x = hu_log - threshold, y = effect_class != "0")
test_df <- cosmix$data_test |>
  inner_join(thresholds_df, by = c("pesticide", "endpoint")) |>
  transmute(x = hu_log - threshold, y = effect_class != "0")


y_train <- train_df$y
y_test <- test_df$y

mod <- glm(y ~ x - 1, data = train_df, family = "binomial")
mod

probs_train <- predict(mod, type = "response")
preds_train <- probs_train > 0.5
probs_test <- predict(mod, newdata = test_df, type = "response")
preds_test <- probs_test > 0.5

# Accuracy
mean(preds_train == y_train)
mean(preds_test == y_test)

mean(-y_test * log(probs_test) - (1-y_test) * log(1-probs_test))
