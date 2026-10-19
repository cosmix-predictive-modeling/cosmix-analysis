# =============================================================================
# HIERARCHICAL QUANTILE THRESHOLDS
#
# Three-dimensional backoff:
#   - effect type: effect_type -> effect_type_all (constant "all")
#   - ecological dimension: endpoint -> endpoint_group
#   - pesticide dimension: pesticide -> pesticide_tmoa
#                          -> pesticide_tmoa_group -> pesticide_type
#
# All endpoint/pesticide levels are tried within effect_type first.
# Only then are direct and indirect pooled, in the same ordered hierarchy.
#
# IMPORTANT:
# The hierarchy is NOT assumed to be nested.
# The order of HIERARCHY_LEVELS below is the EXACT backoff priority.
#
# Reorder these rows to change the backoff strategy.
#
# min_n_override:
#   NA = use the globally tuned n_min
#   1  = require only one training observation
#        (currently used only for the final fallback)
# =============================================================================


# -----------------------------------------------------------------------------
# 0. BACKOFF ORDER
# -----------------------------------------------------------------------------

library(tibble)

HIERARCHY_LEVELS <- tribble(
  ~effect_type_level, ~endpoint_level, ~pesticide_level, ~min_n_override,
  "effect_type", "endpoint", "pesticide", NA,
  "effect_type", "endpoint_group", "pesticide", NA,
  "effect_type", "endpoint", "pesticide_tmoa", NA,
  "effect_type", "endpoint_group", "pesticide_tmoa", NA,
  "effect_type", "endpoint", "pesticide_tmoa_group", NA,
  "effect_type", "endpoint_group", "pesticide_tmoa_group", NA,
  "effect_type", "endpoint", "pesticide_type", NA,
  "effect_type", "endpoint_group", "pesticide_type", 1,
  "effect_type_all", "endpoint", "pesticide", NA,
  "effect_type_all", "endpoint_group", "pesticide", NA,
  "effect_type_all", "endpoint", "pesticide_tmoa", NA,
  "effect_type_all", "endpoint_group", "pesticide_tmoa", NA,
  "effect_type_all", "endpoint", "pesticide_tmoa_group", NA,
  "effect_type_all", "endpoint_group", "pesticide_tmoa_group", NA,
  "effect_type_all", "endpoint", "pesticide_type", NA,
  "effect_type_all", "endpoint_group", "pesticide_type", 1
)


# Row order is authoritative; these combinations need not be nested.
# effect_type_all is generated internally and is always "all".
# Only the final pooled fallback overrides min_n.

# -----------------------------------------------------------------------------
# Internal helper: validate hierarchy and derive names/priorities
# -----------------------------------------------------------------------------

normalize_hierarchy_levels <- function(hierarchy_levels) {

  required <- c(
    "effect_type_level",
    "endpoint_level",
    "pesticide_level",
    "min_n_override"
  )

  if (!all(required %in% names(hierarchy_levels))) {
    stop(
      "hierarchy_levels must contain: ",
      paste(required, collapse = ", ")
    )
  }

  hierarchy_levels <- as.data.frame(hierarchy_levels)

  hierarchy_levels$effect_type_level <-
    as.character(hierarchy_levels$effect_type_level)

  if (!nrow(hierarchy_levels) ||
      anyNA(hierarchy_levels$effect_type_level) ||
      any(!hierarchy_levels$effect_type_level %in%
          c("effect_type", "effect_type_all"))) {
    stop("effect_type_level must contain effect_type or effect_type_all.")
  }

  pooled <- hierarchy_levels$effect_type_level == "effect_type_all"
  if (any(diff(as.integer(pooled)) < 0L)) {
    stop("All effect_type rows must precede effect_type_all rows.")
  }

  hierarchy_levels$endpoint_level <-
    as.character(hierarchy_levels$endpoint_level)

  hierarchy_levels$pesticide_level <-
    as.character(hierarchy_levels$pesticide_level)

  if (anyNA(hierarchy_levels$endpoint_level) ||
      anyNA(hierarchy_levels$pesticide_level)) {
    stop("Hierarchy levels cannot contain NA.")
  }

  if (any(
    !is.na(hierarchy_levels$min_n_override) &
      (
        !is.finite(hierarchy_levels$min_n_override) |
          hierarchy_levels$min_n_override < 1 |
          hierarchy_levels$min_n_override !=
            floor(hierarchy_levels$min_n_override)
      )
  )) {
    stop("min_n_override must contain positive integers or NA.")
  }

  key <- paste(
    hierarchy_levels$effect_type_level,
    hierarchy_levels$endpoint_level,
    hierarchy_levels$pesticide_level,
    sep = "__"
  )

  if (anyDuplicated(key)) {
    stop("Duplicated combinations in hierarchy_levels.")
  }

  hierarchy_levels$priority <- seq_len(nrow(hierarchy_levels))

  hierarchy_levels$level <- paste(
    hierarchy_levels$effect_type_level,
    hierarchy_levels$endpoint_level,
    hierarchy_levels$pesticide_level,
    sep = "__"
  )

  hierarchy_levels <- hierarchy_levels[
    ,
    c(
      "priority",
      "level",
      "effect_type_level",
    "endpoint_level",
      "pesticide_level",
      "min_n_override"
    )
  ]

  hierarchy_levels
}


# =============================================================================
# CORE FITTING FUNCTION
# =============================================================================

run_hierarchical_threshold_cv <- function(
    data_train,
    data_test,
    foldid,
    min_n = 10L,
    probs = seq(0, 1, by = 0.01),
    selection_mode = c("cv", "training"),
    hierarchy_levels = HIERARCHY_LEVELS
) {

  selection_mode <- match.arg(selection_mode)

  hierarchy <- normalize_hierarchy_levels(hierarchy_levels)

  endpoint_levels <- unique(hierarchy$endpoint_level)
  pesticide_levels <- unique(hierarchy$pesticide_level)

  grouping_columns <- unique(c(
    "effect_type",
    hierarchy$effect_type_level,
    endpoint_levels,
    pesticide_levels,
    "pesticide_tmoa",
    "pesticide_type"
  ))


  # ---------------------------------------------------------------------------
  # Prepare data
  # ---------------------------------------------------------------------------

  paf_reference <- median(data_train$paf_acute, na.rm = TRUE)

  if (!is.finite(paf_reference)) {
    stop("Cannot calculate a finite training median for paf_acute.")
  }

  prepare <- function(data, label) {

    data <- as.data.frame(data)
    data$effect_type_all <- rep("all", nrow(data))

    required <- unique(c(
      "paf_acute",
      grouping_columns,
      "effect_class"
    ))

    if (!all(required %in% names(data))) {
      missing <- setdiff(required, names(data))

      stop(
        label,
        ": missing required columns: ",
        paste(missing, collapse = ", ")
      )
    }

    data <- as.data.frame(data)

    if (!nrow(data)) {
      stop(label, ": empty dataset.")
    }

    data$paf_acute <- as.numeric(data$paf_acute)

    data$paf_acute[is.na(data$paf_acute)] <- paf_reference

    if (any(!is.finite(data$paf_acute))) {
      stop(label, ": paf_acute contains non-finite values.")
    }

    for (col in grouping_columns) {

      data[[col]] <- trimws(as.character(data[[col]]))

      data[[col]][
        !is.na(data[[col]]) &
          data[[col]] == ""
      ] <- NA_character_
    }

    if (anyNA(data$effect_type) ||
        any(!data$effect_type %in% c("direct", "indirect"))) {
      stop(label, ": effect_type must contain direct or indirect, without NA.")
    }

    # Exact endpoint remains mandatory.
    if ("endpoint" %in% grouping_columns &&
        anyNA(data$endpoint)) {
      stop(label, ": endpoint cannot contain NA.")
    }

    y <- as.character(data$effect_class)

    if (
      anyNA(y) ||
      any(!y %in% c("0", "1", "2"))
    ) {
      stop(
        label,
        ": effect_class must contain 0, 1 or 2, without NA."
      )
    }

    data$truth <- as.integer(y == "2")

    data
  }


  train <- prepare(data_train, "Training")
  test <- prepare(data_test, "Test")


  # ---------------------------------------------------------------------------
  # Validate basic arguments
  # ---------------------------------------------------------------------------

  if (
    length(min_n) != 1L ||
      !is.numeric(min_n) ||
      !is.finite(min_n) ||
      min_n < 1 ||
      min_n != as.integer(min_n)
  ) {
    stop("min_n must be a positive integer.")
  }

  if (
    length(foldid) != nrow(train) ||
      anyNA(foldid) ||
      (
        selection_mode == "cv" &&
          length(unique(foldid)) < 2L
      )
  ) {
    stop(
      "foldid must correspond to training rows; ",
      "CV selection requires >= 2 folds."
    )
  }

  folds <- as.character(foldid)

  if (
    !is.numeric(probs) ||
      !length(probs) ||
      any(!is.finite(probs)) ||
      any(probs < 0 | probs > 1)
  ) {
    stop("probs must lie between 0 and 1.")
  }

  probs <- sort(unique(probs))

  candidates <- c(
    -1,
    probs,
    2
  )

# -1: threshold just below min(paf_acute) -> always positive
#  2: threshold just above max(paf_acute) -> always negative


  EPSILON <- 1e-8

  cuts_for <- function(x, epsilon = EPSILON) {
    c(
      min(x) - epsilon,
      as.numeric(
        stats::quantile(
          x,
          probs,
          names = FALSE,
          type = 1
        )
      ),
      max(x) + epsilon
    )
  }

  best_index <- function(scores) {

    best <- which(
      is.finite(scores) &
        scores >= max(scores, na.rm = TRUE) - 1e-12
    )

    best[
      order(
        abs(candidates[best] - 0.5),
        candidates[best]
      )
    ][1L]
  }


  # ---------------------------------------------------------------------------
  # Canonicalize pesticide_type using pesticide_tmoa
  # ---------------------------------------------------------------------------

  learn_type_map <- function(data) {

    known <- data[
      stats::complete.cases(
        data[c(
          "pesticide_tmoa",
          "pesticide_type"
        )]
      ),
    ]

    tmoas <- sort(
      unique(known$pesticide_tmoa),
      method = "radix"
    )

    rows <- lapply(
      tmoas,
      function(tmoa) {

        counts <- table(
          known$pesticide_type[
            known$pesticide_tmoa == tmoa
          ]
        )

        winners <- sort(
          names(counts)[
            counts == max(counts)
          ],
          method = "radix"
        )

        data.frame(
          pesticide_tmoa = tmoa,
          pesticide_type = winners[1L],
          n_majority = as.integer(max(counts)),
          n_total = sum(counts),
          n_types = length(counts),
          tied = length(winners) > 1L
        )
      }
    )

    if (length(rows)) {

      do.call(rbind, rows)

    } else {

      data.frame(
        pesticide_tmoa = character(),
        pesticide_type = character(),
        n_majority = integer(),
        n_total = integer(),
        n_types = integer(),
        tied = logical()
      )
    }
  }


  apply_type_map <- function(data, mapping) {

    j <- match(
      data$pesticide_tmoa,
      mapping$pesticide_tmoa
    )

    found <- !is.na(j)

    data$pesticide_type[found] <-
      mapping$pesticide_type[j[found]]

    # Unknown TMOA:
    # keep the supplied pesticide_type.

    data
  }


  original_train <- train

  type_map <- learn_type_map(original_train)

  train <- apply_type_map(
    train,
    type_map
  )

  test$pesticide_type_original <-
    test$pesticide_type

  test <- apply_type_map(
    test,
    type_map
  )


  # ---------------------------------------------------------------------------
  # Fold-specific mappings for optional INTERNAL CV mode
  # ---------------------------------------------------------------------------

  fold_data <- lapply(
    if (selection_mode == "cv")
      unique(folds)
    else
      character(),
    function(f) {

      analysis <- original_train[
        folds != f,
        ,
        drop = FALSE
      ]

      assessment <- original_train[
        folds == f,
        ,
        drop = FALSE
      ]

      mapping <- learn_type_map(analysis)

      list(
        analysis = apply_type_map(
          analysis,
          mapping
        ),

        assessment = apply_type_map(
          assessment,
          mapping
        ),

        assessment_rows = which(
          folds == f
        )
      )
    }
  )


  # ---------------------------------------------------------------------------
  # Check structural consistency
  # ---------------------------------------------------------------------------

  hierarchy_data <- rbind(
    train[grouping_columns],
    test[grouping_columns]
  )


  check_unique_mapping <- function(
      data,
      parent,
      child
  ) {

    if (
      !all(
        c(parent, child) %in% names(data)
      )
    ) {
      return(invisible(NULL))
    }

    known <- data[
      stats::complete.cases(
        data[c(parent, child)]
      ),
      c(parent, child),
      drop = FALSE
    ]

    mapping <- unique(known)

    if (
      anyDuplicated(mapping[[parent]])
    ) {
      stop(
        "Inconsistent hierarchy: ",
        parent,
        " maps to multiple values of ",
        child,
        "."
      )
    }

    invisible(NULL)
  }


  # Pesticide hierarchy consistency

  check_unique_mapping(
    hierarchy_data,
    "pesticide",
    "pesticide_tmoa"
  )

  check_unique_mapping(
    hierarchy_data,
    "pesticide",
    "pesticide_tmoa_group"
  )

  check_unique_mapping(
    hierarchy_data,
    "pesticide",
    "pesticide_type"
  )


  # Endpoint hierarchy consistency

  check_unique_mapping(
    hierarchy_data,
    "endpoint",
    "endpoint_group"
  )


  # ===========================================================================
  # FIT THRESHOLD NODES
  # ===========================================================================

  nodes <- list()
  curves <- list()


  for (h in seq_len(nrow(hierarchy))) {

    rule_definition <- hierarchy[h, ]

    effect_type_col <- rule_definition$effect_type_level

    endpoint_col <-
      rule_definition$endpoint_level

    pesticide_col <-
      rule_definition$pesticide_level

    level_name <-
      rule_definition$level


    required_n <- if (
      is.na(rule_definition$min_n_override)
    ) {
      min_n
    } else {
      as.integer(rule_definition$min_n_override)
    }


    # Unique triples represented in training data

    valid <- stats::complete.cases(
      train[c(
        effect_type_col,
        endpoint_col,
        pesticide_col
      )]
    )

    groups <- unique(
      train[
        valid,
        c(
          effect_type_col,
          endpoint_col,
          pesticide_col
        ),
        drop = FALSE
      ]
    )


    if (!nrow(groups)) {
      next
    }


    for (g in seq_len(nrow(groups))) {

      effect_type_value <- groups[[effect_type_col]][g]

      endpoint_value <-
        groups[[endpoint_col]][g]

      pesticide_value <-
        groups[[pesticide_col]][g]


      ii <- which(
        !is.na(train[[effect_type_col]]) &
          train[[effect_type_col]] == effect_type_value &
        !is.na(train[[endpoint_col]]) &
          train[[endpoint_col]] == endpoint_value &
          !is.na(train[[pesticide_col]]) &
          train[[pesticide_col]] == pesticide_value
      )


      x <- train$paf_acute[ii]
      y <- train$truth[ii]

      n_group <- length(ii)


      cut <- NA_real_
      percentile <- NA_real_
      cv_accuracy <- NA_real_

      n_cv <- 0L
      n_cv_folds <- 0L

      method <- "insufficient_n"


      # -----------------------------------------------------------------------
      # Eligible node
      # -----------------------------------------------------------------------

      if (n_group >= required_n) {

        oof <- matrix(
          NA_integer_,
          nrow = nrow(train),
          ncol = length(candidates)
        )


        for (fd in fold_data) {

          analysis <- which(
            !is.na(fd$analysis[[effect_type_col]]) &
              fd$analysis[[effect_type_col]] == effect_type_value &
            !is.na(fd$analysis[[endpoint_col]]) &
              fd$analysis[[endpoint_col]] ==
                endpoint_value &
              !is.na(fd$analysis[[pesticide_col]]) &
              fd$analysis[[pesticide_col]] ==
                pesticide_value
          )


          assessment <- which(
            !is.na(fd$assessment[[effect_type_col]]) &
              fd$assessment[[effect_type_col]] == effect_type_value &
            !is.na(fd$assessment[[endpoint_col]]) &
              fd$assessment[[endpoint_col]] ==
                endpoint_value &
              !is.na(fd$assessment[[pesticide_col]]) &
              fd$assessment[[pesticide_col]] ==
                pesticide_value
          )


          if (
            length(analysis) < required_n ||
              !length(assessment)
          ) {
            next
          }


          fold_cuts <- cuts_for(
            fd$analysis$paf_acute[analysis]
          )


          oof[
            fd$assessment_rows[assessment],
          ] <- outer(
            fd$assessment$paf_acute[assessment],
            fold_cuts,
            ">"
          ) * 1L
        }


        available <- !is.na(
          oof[, 1L]
        )

        n_cv <- sum(available)

        n_cv_folds <- length(
          unique(
            folds[available]
          )
        )


        if (n_cv > 0L) {

          scores <- colMeans(
            oof[
              available,
              ,
              drop = FALSE
            ] ==
              train$truth[available]
          )

          method <- "cv_accuracy"

        } else {

          # Training selection:
          # used by the FINAL fitting procedure,
          # or when internal CV cannot evaluate this node.

          training_cuts <- cuts_for(x)

          scores <- colMeans(
            (
              outer(
                x,
                training_cuts,
                ">"
              ) * 1L
            ) == y
          )

          method <- if (
            selection_mode == "training"
          ) {
            "training_accuracy"
          } else {
            "training_accuracy_no_cv"
          }
        }


        j <- best_index(scores)

        cut <- cuts_for(x)[j]

        percentile <- candidates[j]


        if (method == "cv_accuracy") {
          cv_accuracy <- scores[j]
        }


        curves[[length(curves) + 1L]] <- data.frame(

          priority =
            rule_definition$priority,

          level =
            level_name,

          effect_type_level = effect_type_col,
          effect_type_value = effect_type_value,

          endpoint_level =
            endpoint_col,

          endpoint_value =
            endpoint_value,

          pesticide_level =
            pesticide_col,

          pesticide_value =
            pesticide_value,

          candidate_percentile =
            candidates,

          selection_accuracy =
            scores,

          fit_method =
            method,

          required_n =
            required_n,

          n_cv =
            n_cv,

          n_cv_folds =
            n_cv_folds,

          stringsAsFactors = FALSE
        )
      }


      # -----------------------------------------------------------------------
      # Store node
      # -----------------------------------------------------------------------

      nodes[[length(nodes) + 1L]] <- data.frame(

        priority =
          rule_definition$priority,

        level =
          level_name,

        effect_type_level = effect_type_col,
        effect_type_value = effect_type_value,

        endpoint_level =
          endpoint_col,

        endpoint_value =
          endpoint_value,

        pesticide_level =
          pesticide_col,

        pesticide_value =
          pesticide_value,

        n_train =
          n_group,

        required_n =
          required_n,

        n_negative =
          sum(y == 0L),

        n_positive =
          sum(y == 1L),

        selected_percentile =
          percentile,

        threshold =
          cut,

        cv_accuracy =
          cv_accuracy,

        n_cv =
          n_cv,

        n_cv_folds =
          n_cv_folds,

        fit_method =
          method,

        stringsAsFactors = FALSE
      )
    }
  }


  thresholds <- if (length(nodes)) {

    do.call(
      rbind,
      nodes
    )

  } else {

    data.frame(
      priority = integer(),
      level = character(),
      effect_type_level = character(),
      effect_type_value = character(),
      endpoint_level = character(),
      endpoint_value = character(),
      pesticide_level = character(),
      pesticide_value = character(),
      n_train = integer(),
      required_n = integer(),
      n_negative = integer(),
      n_positive = integer(),
      selected_percentile = numeric(),
      threshold = numeric(),
      cv_accuracy = numeric(),
      n_cv = integer(),
      n_cv_folds = integer(),
      fit_method = character()
    )
  }


  # ===========================================================================
  # APPLY BACKOFF TO TEST SET
  # ===========================================================================

  test$threshold <- NA_real_
  test$prediction <- NA_integer_

  test$level_used <- NA_character_
  test$effect_type_level_used <- NA_character_
  test$effect_type_value_used <- NA_character_

  test$endpoint_level_used <- NA_character_
  test$endpoint_value_used <- NA_character_

  test$pesticide_level_used <- NA_character_
  test$pesticide_value_used <- NA_character_

  # Compatibility with old output:
  # group_used corresponds to the pesticide-side grouping value.
  test$group_used <- NA_character_

  test$n_train_used <- NA_integer_
  test$fit_method <- NA_character_

  test$prediction_status <-
    "no_available_training_rule"


  # IMPORTANT:
  # The loop follows hierarchy row order.
  # Once a prediction is assigned, it is NEVER overwritten.

  for (h in seq_len(nrow(hierarchy))) {

    rule_definition <- hierarchy[h, ]

    effect_type_col <- rule_definition$effect_type_level

    endpoint_col <-
      rule_definition$endpoint_level

    pesticide_col <-
      rule_definition$pesticide_level


    rules <- thresholds[
      thresholds$priority ==
        rule_definition$priority &
        thresholds$n_train >=
        thresholds$required_n,
      ,
      drop = FALSE
    ]


    if (!nrow(rules)) {
      next
    }


    for (g in seq_len(nrow(rules))) {

      rule <- rules[g, ]


      ii <- which(

        is.na(test$prediction) &
          !is.na(test[[effect_type_col]]) &
          test[[effect_type_col]] == rule$effect_type_value &

          !is.na(
            test[[endpoint_col]]
          ) &

          test[[endpoint_col]] ==
            rule$endpoint_value &

          !is.na(
            test[[pesticide_col]]
          ) &

          test[[pesticide_col]] ==
            rule$pesticide_value
      )


      if (!length(ii)) {
        next
      }


      test$threshold[ii] <-
        rule$threshold


      test$prediction[ii] <-
        as.integer(
          test$paf_acute[ii] >
            rule$threshold
        )


      test$level_used[ii] <-
        rule$level


      test$effect_type_level_used[ii] <- rule$effect_type_level
      test$effect_type_value_used[ii] <- rule$effect_type_value

      test$endpoint_level_used[ii] <-
        rule$endpoint_level

      test$endpoint_value_used[ii] <-
        rule$endpoint_value


      test$pesticide_level_used[ii] <-
        rule$pesticide_level

      test$pesticide_value_used[ii] <-
        rule$pesticide_value


      test$group_used[ii] <-
        rule$pesticide_value


      test$n_train_used[ii] <-
        rule$n_train


      test$fit_method[ii] <-
        rule$fit_method


      test$prediction_status[ii] <-
        "ok"
    }
  }


  # ===========================================================================
  # METRICS
  # ===========================================================================

  metrics <- function(data) {

    predicted <- !is.na(
      data$prediction
    )

    ok <- predicted &
      !is.na(data$truth)


    y <- data$truth[ok]
    p <- data$prediction[ok]


    tp <- sum(
      y == 1L &
        p == 1L
    )

    tn <- sum(
      y == 0L &
        p == 0L
    )

    fp <- sum(
      y == 0L &
        p == 1L
    )

    fn <- sum(
      y == 1L &
        p == 0L
    )


    divide <- function(a, b) {

      if (b > 0) {
        a / b
      } else {
        NA_real_
      }
    }


    sensitivity <-
      divide(
        tp,
        tp + fn
      )

    specificity <-
      divide(
        tn,
        tn + fp
      )


    data.frame(

      n_total =
        nrow(data),

      n_predicted =
        sum(predicted),

      n_evaluated =
        sum(ok),

      coverage =
        divide(
          sum(predicted),
          nrow(data)
        ),

      tp = tp,
      tn = tn,
      fp = fp,
      fn = fn,

      accuracy =
        divide(
          tp + tn,
          sum(ok)
        ),

      sensitivity =
        sensitivity,

      specificity =
        specificity,

      balanced_accuracy =
        (
          sensitivity +
            specificity
        ) / 2,

      precision =
        divide(
          tp,
          tp + fp
        ),

      f1 =
        divide(
          2 * tp,
          2 * tp +
            fp +
            fn
        )
    )
  }


  group_metrics <- function(cols) {

    groups <- unique(
      test[cols]
    )

    do.call(
      rbind,
      lapply(
        seq_len(nrow(groups)),
        function(g) {

          ii <- rep(
            TRUE,
            nrow(test)
          )

          for (col in cols) {

            value <-
              groups[[col]][g]

            ii <- ii &
              if (is.na(value)) {

                is.na(
                  test[[col]]
                )

              } else {

                !is.na(
                  test[[col]]
                ) &
                  test[[col]] ==
                    value
              }
          }

          cbind(
            groups[
              g,
              ,
              drop = FALSE
            ],
            metrics(
              test[
                ii,
                ,
                drop = FALSE
              ]
            )
          )
        }
      )
    )
  }


  n_without_cv <- sum(
    thresholds$fit_method ==
      "training_accuracy_no_cv"
  )


  if (n_without_cv) {

    warning(
      n_without_cv,
      " nodos ajustados por accuracy de training ",
      "por falta de soporte CV; ver fit_method."
    )
  }


  if (anyNA(test$prediction)) {

    warning(
      sum(is.na(test$prediction)),
      " filas de test sin prediccion; ver coverage."
    )
  }


  # ---------------------------------------------------------------------------
  # Return
  # ---------------------------------------------------------------------------

  list(

    hierarchy_levels =
      hierarchy,

    thresholds =
      thresholds,

    type_mapping =
      type_map,

    cv_results =
      if (length(curves)) {
        do.call(
          rbind,
          curves
        )
      } else {
        data.frame()
      },

    test_predictions =
      test,

    test_metrics =
      metrics(test),

    test_metrics_by_group =
      group_metrics(
        c(
          "effect_type",
          "endpoint",
          "endpoint_group",
          "pesticide_type"
        )
      ),

    test_metrics_by_level =
      group_metrics(
        "level_used"
      ),

    test_confusion =
      table(
        truth = factor(
          test$truth,
          levels = 0:1
        ),
        prediction = factor(
          test$prediction,
          levels = 0:1
        ),
        useNA = "ifany"
      ),

    min_n =
      min_n
  )
}


# =============================================================================
# FINAL ENTRY POINT
#
# Tune n_min with ONE level of cross-validation.
#
# For each n_min:
#
#   train folds
#       -> fit thresholds by TRAINING accuracy
#       -> apply complete ordered backoff hierarchy
#       -> predict held-out fold
#
# There is NO inner CV.
#
# n_min is selected using:
#
#   correct predictions / ALL validation rows
#
# Therefore abstentions count as incorrect.
#
# Ties:
#   1. greater selection accuracy
#   2. greater coverage
#   3. smaller n_min
#
# Final test is touched only after n_min has been selected.
# =============================================================================

run_hierarchical_threshold_cv_final <- function(
    data_train,
    data_test,
    foldid,
    n_min_grid = c(
      5L,
      10L,
      20L,
      30L,
      40L,
      50L, 
      60L,
      80L,
      90L,
      100L,
      120L,
      140L,
      160L,
      180L,
      200L
    ),
    probs = seq(
      0,
      1,
      by = 0.01
    ),
    verbose = TRUE,
    hierarchy_levels = HIERARCHY_LEVELS
) {

  hierarchy_levels <-
    normalize_hierarchy_levels(
      hierarchy_levels
    )


  if (
    !is.numeric(n_min_grid) ||
      !length(n_min_grid) ||
      any(!is.finite(n_min_grid)) ||
      any(n_min_grid < 1) ||
      any(
        n_min_grid !=
          floor(n_min_grid)
      )
  ) {
    stop(
      "n_min_grid must contain positive integers."
    )
  }


  n_min_grid <- sort(
    unique(n_min_grid)
  )


  if (
    length(foldid) !=
      nrow(data_train) ||
      anyNA(foldid)
  ) {
    stop(
      "foldid must match the training rows, ",
      "in the same order, without NA."
    )
  }


  folds <- as.character(
    foldid
  )

  outer_ids <- unique(
    folds
  )


  if (
    length(outer_ids) < 2L
  ) {
    stop(
      "CV requires at least two distinct folds."
    )
  }


  train <- as.data.frame(
    data_train
  )


  truth <- as.character(
    train$effect_class
  )


  if (
    length(truth) !=
      nrow(train) ||
      anyNA(truth) ||
      any(
        !truth %in%
          c("0", "1", "2")
      )
  ) {
    stop(
      "Training effect_class must contain 0, 1 or 2."
    )
  }


  truth <- as.integer(
    truth == "2"
  )


  # ---------------------------------------------------------------------------
  # Capture expected warnings
  # ---------------------------------------------------------------------------

  fit_capture <- function(...) {

    notes <- character()


    value <- withCallingHandlers(

      run_hierarchical_threshold_cv(...),

      warning = function(w) {

        msg <- conditionMessage(w)

        expected <- grepl(
          paste0(
            "nodos ajustados por accuracy de training",
            "|filas de test sin prediccion"
          ),
          msg
        )

        if (expected) {

          notes <<- c(
            notes,
            msg
          )

          invokeRestart(
            "muffleWarning"
          )
        }
      }
    )


    list(
      value = value,
      notes = paste(
        unique(notes),
        collapse = " | "
      )
    )
  }


  # ---------------------------------------------------------------------------
  # Score predictions
  # ---------------------------------------------------------------------------

  score_predictions <- function(
      y,
      pred
  ) {

    available <- !is.na(
      pred
    )

    correct <- sum(
      pred[available] ==
        y[available]
    )


    data.frame(

      n_total =
        length(y),

      n_predicted =
        sum(available),

      n_correct =
        correct,

      coverage =
        mean(available),

      # Main selection score:
      # abstention = incorrect

      selection_accuracy =
        correct /
          length(y),

      # Diagnostic only

      accuracy_on_predicted =
        if (any(available)) {
          correct /
            sum(available)
        } else {
          NA_real_
        }
    )
  }


  score_rows <- list()
  fold_rows <- list()
  prediction_rows <- list()


  # ===========================================================================
  # OUTER CV OVER n_min
  # ===========================================================================

  for (n_min in n_min_grid) {

    if (verbose) {
      message(
        "CV: n_min = ",
        n_min
      )
    }


    oof <- data.frame(

      row_id =
        seq_len(nrow(train)),

      foldid =
        folds,

      truth =
        truth,

      prediction =
        NA_integer_,

      level_used =
        NA_character_,

      effect_type_level_used = NA_character_,
      effect_type_value_used = NA_character_,

      endpoint_level_used =
        NA_character_,

      endpoint_value_used =
        NA_character_,

      pesticide_level_used =
        NA_character_,

      pesticide_value_used =
        NA_character_,

      group_used =
        NA_character_,

      n_train_used =
        NA_integer_,

      threshold =
        NA_real_,

      fit_method =
        NA_character_,

      stringsAsFactors = FALSE
    )


    for (f in outer_ids) {

      analysis <-
        folds != f

      assessment <-
        folds == f


      fit <- fit_capture(

        data_train =
          train[
            analysis,
            ,
            drop = FALSE
          ],

        data_test =
          train[
            assessment,
            ,
            drop = FALSE
          ],

        foldid =
          folds[analysis],

        min_n =
          n_min,

        probs =
          probs,

        selection_mode =
          "training",

        hierarchy_levels =
          hierarchy_levels
      )


      predictions <-
        fit$value$test_predictions


      cols <- c(
        "prediction",
        "level_used",
        "effect_type_level_used",
        "effect_type_value_used",
        "endpoint_level_used",
        "endpoint_value_used",
        "pesticide_level_used",
        "pesticide_value_used",
        "group_used",
        "n_train_used",
        "threshold",
        "fit_method"
      )


      oof[
        assessment,
        cols
      ] <- predictions[cols]


      fold_rows[[length(fold_rows) + 1L]] <- cbind(

        data.frame(
          n_min = n_min,
          fold = f
        ),

        score_predictions(
          truth[assessment],
          predictions$prediction
        ),

        data.frame(
          diagnostics =
            fit$notes
        )
      )
    }


    score_rows[[length(score_rows) + 1L]] <- cbind(

      data.frame(
        n_min = n_min
      ),

      score_predictions(
        truth,
        oof$prediction
      )
    )


    oof$n_min <- n_min


    prediction_rows[[length(prediction_rows) + 1L]] <- oof
  }


  # ===========================================================================
  # SELECT n_min
  # ===========================================================================

  cv_n_min <- do.call(
    rbind,
    score_rows
  )

  cv_by_fold <- do.call(
    rbind,
    fold_rows
  )

  cv_predictions <- do.call(
    rbind,
    prediction_rows
  )


  rownames(cv_n_min) <- NULL
  rownames(cv_by_fold) <- NULL
  rownames(cv_predictions) <- NULL


  if (
    !any(
      cv_n_min$n_predicted >
        0L
    )
  ) {
    stop(
      "No candidate produced any CV predictions. ",
      "Try smaller n_min values or inspect ",
      "group/fold support."
    )
  }


  best <- order(
    -cv_n_min$selection_accuracy,
    -cv_n_min$coverage,
    cv_n_min$n_min
  )[1L]


  best_n_min <-
    cv_n_min$n_min[best]


  if (verbose) {

    message(
      "Selected n_min = ",
      best_n_min,
      "; fitting thresholds on full training ",
      "and evaluating final test."
    )
  }


  # ===========================================================================
  # FINAL FIT
  # ===========================================================================

  final <- run_hierarchical_threshold_cv(

    data_train =
      data_train,

    data_test =
      data_test,

    foldid =
      foldid,

    min_n =
      best_n_min,

    probs =
      probs,

    selection_mode =
      "training",

    hierarchy_levels =
      hierarchy_levels
  )


  final$best_n_min <-
    best_n_min

  final$cv_n_min <-
    cv_n_min

  final$cv_n_min_by_fold <-
    cv_by_fold

  final$cv_n_min_predictions <-
    cv_predictions

  final$cv_selected_predictions <-
    cv_predictions[
      cv_predictions$n_min ==
        best_n_min,
      ,
      drop = FALSE
    ]


  # Accuracy using ALL test rows,
  # counting abstentions as incorrect.

  final$test_metrics$accuracy_all_rows <-
    (
      final$test_metrics$tp +
        final$test_metrics$tn
    ) /
    final$test_metrics$n_total


  final
}


# =============================================================================
# RUN
# =============================================================================

results <- run_hierarchical_threshold_cv_final(

  data_train =
    cosmix$data_train,

  data_test =
    cosmix$data_test,

  foldid =
    cosmix$make_pesticide_folds(
      cosmix$data_train
    ),

  n_min_grid = c(1, seq(from = 10, to = 200, by = 10)), 

  hierarchy_levels =
    HIERARCHY_LEVELS
)


# =============================================================================
# RESULTS
# =============================================================================

#saveRDS(results, "exports/dsbackoff_20261016.rds")
results <- readRDS("exports/dsbackoff_20261016.rds")

results$hierarchy_levels

results$best_n_min

results$cv_n_min$accuracy_on_predicted |> plot()

results$test_metrics

results$test_metrics_by_level

results$test_predictions

results$thresholds


# Useful diagnostic:
#
# How many test observations were predicted at each backoff level?

table(
  results$test_predictions$level_used,
  useNA = "ifany"
)


# =============================================================================
# OPTIONAL LOGISTIC CALIBRATION
# =============================================================================

library(dplyr)


thresholds_df <- results$test_predictions |>
  dplyr::distinct(
    effect_type,
    pesticide,
    endpoint,
    threshold,
    level_used,
    effect_type_level_used,
    effect_type_value_used,
    endpoint_level_used,
    endpoint_value_used,
    pesticide_level_used,
    pesticide_value_used,
    n_train_used
  )


train_df <- cosmix$data_train |>
  inner_join(
    thresholds_df,
    by = c(
      "effect_type",
      "pesticide",
      "endpoint"
    )
  ) |>
  transmute(
    x = paf_acute - threshold,
    y = effect_class == "2"
  )


test_df <- cosmix$data_test |>
  inner_join(
    thresholds_df,
    by = c(
      "effect_type",
      "pesticide",
      "endpoint"
    )
  ) |>
  transmute(
    x = paf_acute - threshold,
    y = effect_class == "2"
  )


y_train <- train_df$y
y_test <- test_df$y


mod <- glm(
  y ~ x - 1,
  data = train_df,
  family = "binomial"
)

mod


probs_train <- predict(
  mod,
  type = "response"
)

preds_train <-
  probs_train > 0.5


probs_test <- predict(
  mod,
  newdata = test_df,
  type = "response"
)

probs_test <- coalesce(probs_test, mean(train_df$y))

preds_test <- probs_test > 0.5


# ... All metrics are for the binary prediction problem!

# Accuracy train
mean(preds_train == y_train)

# Accuracy test
mean(preds_test == y_test)
mean((preds_test == y_test)[cosmix$data_test$effect_type == "direct"])
mean((preds_test == y_test)[cosmix$data_test$effect_type == "indirect"])

# Accuracy seen
mean( (preds_test == y_test)[cosmix$test_seen_idx] )

# Accuracy unseen
mean( (preds_test == y_test)[cosmix$test_unseen_idx] )

# Cross-entropy
mean(-y_test * log(probs_test) - (1 - y_test) * log(1 - probs_test)) / log(2)

# Precision
mean((preds_test == y_test)[preds_test])

# Recall
mean((preds_test == y_test)[y_test])

sum(preds_test)
