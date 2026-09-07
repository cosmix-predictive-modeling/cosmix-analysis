# Jerarquia: (endpoint, pesticide) -> (endpoint, pesticide_tmoa)
#           -> (endpoint, pesticide_type). Minimo: min_n filas, no por clase.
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
                                           probs = seq(0, 1, by = 0.01)) {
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
      length(unique(foldid)) < 2L) stop("foldid debe corresponder a las filas de training y tener >=2 folds.")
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
  fold_data <- lapply(unique(folds), function(f) {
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
      if (n_group >= min_n) {
        oof <- matrix(NA_integer_, nrow = nrow(train), ncol = length(candidates))
        for (fd in fold_data) {
          analysis <- which(fd$analysis$endpoint == endpoint_value &
                              fd$analysis[[level]] == group_value)
          assessment <- which(fd$assessment$endpoint == endpoint_value &
                                fd$assessment[[level]] == group_value)
          if (length(analysis) < min_n || !length(assessment)) next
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
          method <- "training_accuracy_no_cv"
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
        n_train = n_group, n_negative = sum(y == 0L), n_positive = sum(y == 1L),
        selected_percentile = percentile, threshold = cut,
        cv_accuracy = cv_accuracy, n_cv = n_cv, n_cv_folds = n_cv_folds,
        fit_method = method
      )
    }
  }
  thresholds <- if (length(nodes)) do.call(rbind, nodes) else data.frame(
    endpoint = character(), level = character(), group = character(),
    n_train = integer(), n_negative = integer(), n_positive = integer(),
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
  test$prediction_status <- "no_level_with_sufficient_n"
  for (level in levels) {
    rules <- thresholds[thresholds$level == level & thresholds$n_train >= min_n, , drop = FALSE]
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

results <- run_hierarchical_threshold_cv(
  data_train = cosmix$data_train,
  data_test = cosmix$data_test,
  foldid = cosmix$make_pesticide_folds(cosmix$data_train),
  min_n = 10
)
results$thresholds
results$test_metrics
results$test_metrics_by_level
results$test_predictions
