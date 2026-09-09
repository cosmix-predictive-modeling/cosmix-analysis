# Umbrales por (pesticide_type, endpoint), con folds externos ya definidos.
# Solo requiere R base y stats. Uso al final de este archivo.
# Positivo = effect_class en {1, 2}; regla ordinaria: hu_log > threshold.
# Para las reglas constantes, threshold exporta min(training del grupo)-1
# o max(training del grupo)+1. decision_rule conserva la prediccion constante,
# incluso fuera del rango de training. CV mantiene las reglas originales.
#
# CV selecciona un percentil por grupo, no un umbral absoluto compartido
# entre folds: cada umbral se calcula SOLO con los hu_log del training fold.
# Se maximiza accuracy simple sobre las predicciones de validacion reunidas.
# Se reajusta el percentil elegido con todo el training para obtener el umbral
# final. El test no participa en ninguna de estas decisiones.
# El score CV seleccionado es un score de tuning, no una estimacion imparcial.
#
# Si hu_log ya fue imputado/normalizado antes de crear estos folds, esa
# transformacion no se puede deshacer aqui. Para CV estricta, debe haberse
# aprendido dentro de cada fold (o usar hu_log original, finito y completo).

binary_metrics <- function(y, pred) {
  ok <- !is.na(y) & !is.na(pred)
  yy <- y[ok]
  pp <- pred[ok]
  tp <- sum(yy == 1L & pp == 1L)
  tn <- sum(yy == 0L & pp == 0L)
  fp <- sum(yy == 0L & pp == 1L)
  fn <- sum(yy == 1L & pp == 0L)
  divide <- function(a, b) if (b > 0) a / b else NA_real_
  sensitivity <- divide(tp, tp + fn)
  specificity <- divide(tn, tn + fp)
  data.frame(
    n_total = length(y), n_predicted = sum(!is.na(pred)),
    n_evaluated = sum(ok), coverage = divide(sum(!is.na(pred)), length(y)),
    tp = tp, tn = tn, fp = fp, fn = fn,
    accuracy = divide(tp + tn, sum(ok)),
    sensitivity = sensitivity, specificity = specificity,
    balanced_accuracy = (sensitivity + specificity) / 2,
    precision = divide(tp, tp + fp), f1 = divide(2 * tp, 2 * tp + fp + fn)
  )
}

run_threshold_cv <- function(data_train, data_test, foldid,
                             probs = seq(0, 1, by = 0.01)) {
  prepare <- function(data, label) {
    required <- c("hu_log", "endpoint", "pesticide_type", "effect_class")
    if (!all(required %in% names(data))) {
      stop(label, ": faltan columnas requeridas.")
    }
    data <- as.data.frame(data)
    if (!is.numeric(data$hu_log) || any(!is.finite(data$hu_log))) {
      stop(label, ": hu_log debe ser numerico, finito y sin NA.")
    }
    for (col in c("endpoint", "pesticide_type")) {
      data[[col]] <- as.character(data[[col]])
      if (anyNA(data[[col]]) || any(!nzchar(trimws(data[[col]])))) {
        stop(label, ": faltan valores en ", col, ".")
      }
    }
    y <- as.character(data$effect_class)
    if (anyNA(y) || any(!y %in% c("0", "1", "2"))) {
      stop(label, ": effect_class debe contener solo 0, 1 o 2, sin NA.")
    }
    data$truth <- as.integer(y != "0")
    data
  }

  train <- prepare(data_train, "Training")
  test <- prepare(data_test, "Test")
  if (nrow(train) == 0L || nrow(test) == 0L) stop("Training y test deben tener filas.")
  if (length(foldid) != nrow(train) || anyNA(foldid)) {
    stop("foldid debe tener un ID no ausente por fila del training, en el mismo orden.")
  }
  folds <- as.character(foldid)
  if (length(unique(folds)) < 2L) stop("Se necesitan al menos dos folds.")
  if (!is.numeric(probs) || !length(probs) || any(!is.finite(probs)) ||
      any(probs < 0 | probs > 1)) stop("probs debe contener probabilidades entre 0 y 1.")

  # -1 y 2 representan las reglas constantes: siempre positivo / negativo.
  candidates <- c(-1, sort(unique(probs)), 2)
  thresholds_for <- function(x) {
    c(-Inf, as.numeric(stats::quantile(x, probs = sort(unique(probs)),
                                     names = FALSE, type = 1)), Inf)
  }
  group_cols <- c("pesticide_type", "endpoint")
  groups <- unique(train[group_cols])
  threshold_rows <- vector("list", nrow(groups))
  curve_rows <- vector("list", nrow(groups))

  for (g in seq_len(nrow(groups))) {
    group <- groups[g, , drop = FALSE]
    ii <- which(train$pesticide_type == group$pesticide_type &
                train$endpoint == group$endpoint)
    x <- train$hu_log[ii]
    y <- train$truth[ii]
    ff <- folds[ii]
    oof <- matrix(NA_integer_, nrow = length(ii), ncol = length(candidates))

    for (f in unique(ff)) {
      analysis <- ff != f
      assessment <- ff == f
      # Un grupo presente en un solo fold no permite validacion interna.
      if (!any(analysis)) next
      cuts <- thresholds_for(x[analysis])
      oof[assessment, ] <- outer(x[assessment], cuts, ">") * 1L
    }

    scores <- vapply(seq_along(candidates), function(j) {
      binary_metrics(y, oof[, j])$accuracy
    }, numeric(1))
    cv_n <- sum(!is.na(oof[, 1L]))
    cv_folds <- length(unique(ff[!is.na(oof[, 1L])]))
    curve_rows[[g]] <- cbind(
      group[rep(1L, length(candidates)), , drop = FALSE],
      data.frame(candidate_percentile = candidates, cv_accuracy = scores,
                 n_cv = cv_n, n_cv_folds = cv_folds)
    )
    status <- if (!any(is.finite(scores))) {
      "insufficient_cv_support"
    } else "ok"

    selected <- cut <- score <- NA_real_
    decision_rule <- NA_character_
    if (status == "ok") {
      best <- which(is.finite(scores) & scores >= max(scores, na.rm = TRUE) - 1e-12)
      # Desempate determinista: percentil mas cercano a 0.5, luego el menor.
      best <- best[order(abs(candidates[best] - 0.5), candidates[best])][1L]
      selected <- candidates[best]
      cut <- thresholds_for(x)[best]
      score <- scores[best]
      decision_rule <- "threshold"
      if (selected == -1) {
        cut <- min(x) - 1
        decision_rule <- "always_positive"
      } else if (selected == 2) {
        cut <- max(x) + 1
        decision_rule <- "always_negative"
      }
    }
    threshold_rows[[g]] <- cbind(group, data.frame(
      n_train = length(y), n_negative = sum(y == 0L), n_positive = sum(y == 1L),
      n_cv = cv_n, n_cv_folds = cv_folds, selected_percentile = selected,
      threshold = cut, decision_rule = decision_rule, cv_accuracy = score, status = status
    ))
  }

  thresholds <- do.call(rbind, threshold_rows)
  cv_results <- do.call(rbind, curve_rows)
  rownames(thresholds) <- rownames(cv_results) <- NULL

  # Asignacion explicita para conservar exactamente el orden del test.
  test$threshold <- NA_real_
  test$decision_rule <- NA_character_
  test$prediction <- NA_integer_
  test$prediction_status <- "unseen_combination"
  for (g in seq_len(nrow(thresholds))) {
    rule <- thresholds[g, , drop = FALSE]
    ii <- which(test$pesticide_type == rule$pesticide_type &
                test$endpoint == rule$endpoint)
    test$prediction_status[ii] <- rule$status
    if (rule$status == "ok") {
      test$threshold[ii] <- rule$threshold
      test$decision_rule[ii] <- rule$decision_rule
      test$prediction[ii] <- switch(rule$decision_rule,
        always_positive = rep(1L, length(ii)),
        always_negative = rep(0L, length(ii)),
        threshold = as.integer(test$hu_log[ii] > rule$threshold)
      )
    }
  }

  test_groups <- unique(test[group_cols])
  metrics_by_group <- do.call(rbind, lapply(seq_len(nrow(test_groups)), function(g) {
    group <- test_groups[g, , drop = FALSE]
    ii <- which(test$pesticide_type == group$pesticide_type &
                test$endpoint == group$endpoint)
    cbind(group, prediction_status = test$prediction_status[ii[1L]],
          binary_metrics(test$truth[ii], test$prediction[ii]))
  }))
  metrics <- binary_metrics(test$truth, test$prediction)
  confusion <- table(
    truth = factor(test$truth, levels = 0:1),
    prediction = factor(test$prediction, levels = 0:1), useNA = "ifany"
  )
  if (anyNA(test$prediction)) {
    warning(sum(is.na(test$prediction)), " filas del test sin umbral estimable; ",
            "las metricas excluyen esas filas. Consultar coverage y prediction_status.")
  }
  list(thresholds = thresholds, cv_results = cv_results,
       test_predictions = test, test_metrics = metrics,
       test_metrics_by_group = metrics_by_group, test_confusion = confusion)
}

results <- run_threshold_cv(
  data_train = cosmix$data_train,
  data_test = cosmix$data_test,
  foldid = cosmix$make_pesticide_folds(cosmix$data_train)
)
results$thresholds
results$test_metrics
results$test_metrics_by_group
results$test_confusion
results$test_predictions

library(dplyr)

train_df <- cosmix$data_train |>
  inner_join(results$thresholds, by = c("pesticide_type", "endpoint")) |>
  transmute(x = hu_log - threshold, y = effect_class != "0")
test_df <- cosmix$data_test |>
  inner_join(results$thresholds, by = c("pesticide_type", "endpoint")) |>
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

