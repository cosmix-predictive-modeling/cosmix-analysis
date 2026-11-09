# ==============================================================================
# Utilities: preprocessing and data pipeline for the torch nnet model
#
# This module deliberately does NOT import torch or coro via box::use, and
# torch is never evaluated when the box module itself is loaded.  Torch and
# coro functions are called with explicit `torch::` / `coro::` prefixes, which
# resolve lazily at call time — the calling session must have both packages
# loaded first (library(torch); library(coro)).
#
# All factor levels and imputation values must be derived from training data
# only.  `preprocess_specs()` collects them once from the training data;
# `prep_inputs()` then applies them to any data frame (training rows, CV
# validation folds, test set) so that encodings stay consistent everywhere.
# ==============================================================================


# ── Internal: check that the required packages are loaded ─────────────────────

#' Check that torch and coro are loaded in the calling session.
#'
#' The nnet module deliberately does not import torch/coro (loading torch
#' inside a box module crashes the session), so this guard produces a clear
#' error message when the packages are not loaded.
#'
#' @export
ensure_pkgs_loaded <- function() {
  need    <- c("torch", "coro")
  missing <- need[!need %in% loadedNamespaces()]
  if (length(missing) > 0L)
    stop(
      "nnet module needs the following packages loaded first: ",
      paste0("library(", missing, ")", collapse = "; "),
      call. = FALSE
    )
}


# ── Feature layout ────────────────────────────────────────────────────────────

cat_vars <- c(
  "pesticide_tmoa", "pesticide_tmoa_group",
  "pesticide_type", "effect_type", "endpoint", "endpoint_group",
  "hydrology", "exposure_type", "climate", "sediment", "n_applications"
)

num_vars <- c(
  "pesticide_log_henry", "pesticide_log_koc", "pesticide_log_kow",
  "paf_acute", "log_dt50"
)


#' Derive preprocessing constants from the training data.
#'
#' Collects one-hot levels, numeric imputation means, the pesticide vocabulary
#' and the sediment imputation value.  Must only be called on training data so
#' that no information leaks from validation or test rows.
#'
#' @param data_train The training data frame.
#'
#' @return A list with `levels_list`, `pest_levels`, `num_means` and
#'   `sediment_mean` (plus the feature column vectors `cat_vars`, `num_vars`).
#'
#' @export
preprocess_specs <- function(data_train) {
  levels_list <- lapply(cat_vars, function(v) sort(unique(data_train[[v]])))
  names(levels_list) <- cat_vars

  num_means <- vapply(num_vars, function(v) mean(data_train[[v]], na.rm = TRUE), numeric(1))

  # Sediment imputation (logical → 0/1)
  sediment_mean <- mean(as.numeric(data_train$sediment), na.rm = TRUE)

  pest_levels <- sort(unique(data_train$pesticide))

  list(
    cat_vars      = cat_vars,
    num_vars      = num_vars,
    levels_list   = levels_list,
    pest_levels   = pest_levels,
    num_means     = num_means,
    sediment_mean = sediment_mean
  )
}


#' Build model inputs: pesticide indices, design matrix and labels.
#'
#' @param df    A data frame (train, validation fold or test).
#' @param specs Preprocessing constants from [preprocess_specs()].
#'
#' @return A list with:
#'   \describe{
#'     \item{pest_idx}{1-based pesticide embedding indices; unknown pesticides
#'       map to the trailing UNK index.}
#'     \item{X}{Numeric design matrix (one-hot blocks + imputed numerics +
#'       0/1 sediment).}
#'     \item{y}{1-based integer class labels for torch.}
#'   }
#'
#' @export
prep_inputs <- function(df, specs) {

  # Pesticide embedding index (1-based for torch); unknown pesticides → UNK index
  unk_idx  <- length(specs$pest_levels) + 1L
  pest_idx <- as.integer(factor(df$pesticide, levels = specs$pest_levels))
  pest_idx[is.na(pest_idx)] <- unk_idx

  # One-hot matrices for remaining categorical variables
  cat_blocks <- lapply(names(specs$levels_list), function(v) {
    # Compare as character: factors with differing level sets can't use `==`
    outer(as.character(df[[v]]), as.character(specs$levels_list[[v]]), `==`) * 1.0
  })

  # Numeric block: impute NAs with training means
  num_block <- do.call(cbind, lapply(names(specs$num_means), function(v) {
    x <- as.numeric(df[[v]])
    x[is.na(x)] <- specs$num_means[[v]]
    x
  }))

  # Logical sediment → 0/1
  sed <- as.numeric(df$sediment)
  sed[is.na(sed)] <- specs$sediment_mean

  X <- cbind(do.call(cbind, cat_blocks), num_block, sed)

  list(
    pest_idx = pest_idx,
    X        = X,
    y        = as.integer(as.character(df$effect_class)) + 1L  # 1-based for torch
  )
}


#' Build a dataloader over prepared inputs.
#'
#' The dataset class is created inside this function because torch must not be
#' evaluated when the box module itself is loaded.
#'
#' @param d          Output of [prep_inputs()].
#' @param batch_size Batch size.
#' @param shuffle    Shuffle rows each epoch (training only).
#' @param drop_last  Drop a final batch of size 1 (required for BatchNorm,
#'   whose running variance is NaN on singleton batches).
#'
#' @export
make_dataloader <- function(d, batch_size, shuffle = FALSE, drop_last = FALSE) {
  ensure_pkgs_loaded()

  ds <- torch::dataset(
    initialize = function(data) {
      self$pest_idx <- torch::torch_tensor(data$pest_idx, dtype = torch::torch_long())
      self$X        <- torch::torch_tensor(data$X, dtype = torch::torch_float())  # [N, d_in]
      self$y        <- torch::torch_tensor(data$y, dtype = torch::torch_long())
    },
    .getitem = function(i) list(
      pest_idx = self$pest_idx[i],
      X        = self$X[i, ],
      y        = self$y[i]
    ),
    .length = function() self$y$size(1L)
  )

  torch::dataloader(ds(d), batch_size = batch_size, shuffle = shuffle, drop_last = drop_last)
}
