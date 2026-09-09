# Standalone box module. Uses only base R and qualified stats::quantile.
# Input hu_log must already be imputed using the TRAINING median.
# Same candidate grid, accuracy, tie-breaking and constant rules as threshold_cv.R.
# No test data or test outcomes are accepted by this fitting function.
#
#' Fit one threshold per (pesticide_type, endpoint) on training data.
#' @param foldid Predefined training folds, in exactly the input row order.
#' @export
get_quantile_thresholds <- function(data_train, foldid,
                                   target_col = "effect_class",
                                   probs = seq(0, 1, by = 0.01)) {
  required <- c("pesticide_type", "endpoint", "hu_log", target_col)
  if (!all(required %in% names(data_train))) stop("Missing threshold input columns.")
  data <- as.data.frame(data_train)
  if (!nrow(data)) stop("Cannot fit thresholds on empty training data.")
  if (!is.numeric(data$hu_log) || any(!is.finite(data$hu_log))) {
    stop("hu_log must be finite and imputed before fitting thresholds.")
  }
  if (length(foldid) != nrow(data) || anyNA(foldid) || length(unique(foldid)) < 2L) {
    stop("Supply threshold_foldid: one nonmissing fold ID per training row, with >=2 folds.")
  }
  if (!is.numeric(probs) || !length(probs) || any(!is.finite(probs)) ||
      any(probs < 0 | probs > 1)) stop("probs must contain probabilities in [0, 1].")
  for (col in c("pesticide_type", "endpoint")) {
    data[[col]] <- as.character(data[[col]])
    if (anyNA(data[[col]]) || any(!nzchar(trimws(data[[col]])))) {
      stop("Missing group identifiers in ", col, ".")
    }
  }
  y <- as.character(data[[target_col]])
  if (anyNA(y) || any(!y %in% c("0", "1", "2"))) {
    stop(target_col, " must contain only 0, 1 or 2, without NA.")
  }
  y <- as.integer(y != "0")
  folds <- as.character(foldid)
  probs <- sort(unique(probs))
  candidates <- c(-1, probs, 2)
  cuts_for <- function(x) c(-Inf, as.numeric(stats::quantile(
    x, probs = probs, names = FALSE, type = 1)), Inf)
  groups <- unique(data[c("pesticide_type", "endpoint")])
  rows <- vector("list", nrow(groups))
  for (g in seq_len(nrow(groups))) {
    group <- groups[g, , drop = FALSE]
    ii <- which(data$pesticide_type == group$pesticide_type & data$endpoint == group$endpoint)
    xg <- data$hu_log[ii]
    yg <- y[ii]
    fg <- folds[ii]
    oof <- matrix(NA_integer_, nrow = length(ii), ncol = length(candidates))
    for (f in unique(fg)) {
      analysis <- fg != f
      assessment <- fg == f
      if (!any(analysis)) next
      oof[assessment, ] <- outer(xg[assessment], cuts_for(xg[analysis]), ">") * 1L
    }
    available <- !is.na(oof[, 1L])
    selected <- threshold <- score <- NA_real_
    decision_rule <- NA_character_
    status <- "insufficient_cv_support"
    if (any(available)) {
      scores <- colMeans(oof[available, , drop = FALSE] == yg[available])
      best <- which(scores >= max(scores) - 1e-12)
      best <- best[order(abs(candidates[best] - .5), candidates[best])][1L]
      selected <- candidates[best]
      threshold <- cuts_for(xg)[best]
      score <- scores[best]
      decision_rule <- "threshold"
      if (selected == -1) {
        threshold <- min(xg) - 1
        decision_rule <- "always_positive"
      } else if (selected == 2) {
        threshold <- max(xg) + 1
        decision_rule <- "always_negative"
      }
      status <- "ok"
    }
    rows[[g]] <- cbind(group, data.frame(
      threshold = threshold, selected_percentile = selected,
      decision_rule = decision_rule, cv_accuracy = score,
      n_train = length(ii), n_cv = sum(available), status = status
    ))
  }
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  result
}
