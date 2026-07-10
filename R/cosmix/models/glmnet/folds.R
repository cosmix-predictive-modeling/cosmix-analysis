#' Build pesticide-aware CV folds for glmnet.
#'
#' Designs `n_folds` folds such that each fold's validation set contains
#' approximately 50% "seen" pesticides (also present in the complementary
#' training portion) and 50% "unseen" pesticides (exclusive to that fold).
#'
#' ## Algorithm
#'
#' The optimal number of shared pesticides for a 50:50 ratio is
#' `n_pesticides / (n_folds + 1)`. The top-ranked pesticides by row count
#' are designated as *shared*: their rows are distributed evenly across all
#' folds, so every fold's validation set contains them AND they appear in
#' every fold's training set. The remaining pesticides are *exclusive*: all
#' of their rows are assigned to a single fold via greedy bin-packing so
#' that total fold sizes stay balanced.
#'
#' @param data A data frame with a `pesticide` column. Typically
#'   `cosmix$data_train`. Row order must match the model matrix that will
#'   be passed to [glmnet::cv.glmnet()].
#' @param n_folds Number of CV folds (default 10).
#' @param seed Integer seed for reproducibility.
#'
#' @return An integer vector of length `nrow(data)` with values in
#'   `1:n_folds`, suitable for the `foldid` argument of
#'   [glmnet::cv.glmnet()].
#'
#' @export
make_pesticide_folds <- function(data, n_folds = 10L, seed = 840L) {
  box::use(
    dplyr[count, filter, arrange, desc, mutate, group_by, ungroup,
          left_join, select, pull, case_when, n]
  )

  withr::with_seed(seed, {

    # ── How many pesticides to designate as "shared"? ───────────────────────
    # Derivation: for k folds, S shared and E = P - S exclusive pesticides,
    # the 50:50 condition E/k = S solves to S = P / (k + 1).
    pest_counts  <- count(data, pesticide, name = "n_rows") |>
      arrange(desc(n_rows))
    n_pesticides <- nrow(pest_counts)
    n_shared     <- round(n_pesticides / (n_folds + 1L))

    shared_pests <- pest_counts$pesticide[seq_len(n_shared)]
    excl_df      <- pest_counts[seq(n_shared + 1L, n_pesticides), ]

    # ── Exclusive pesticides → greedy bin-packing ──────────────────────────
    # Assign the next-largest unassigned pesticide to the currently
    # smallest fold, balancing total row counts across folds.
    excl_df  <- arrange(excl_df, desc(n_rows))
    fold_load <- integer(n_folds)
    excl_fold <- integer(nrow(excl_df))

    for (i in seq_len(nrow(excl_df))) {
      lightest        <- which.min(fold_load)
      excl_fold[i]    <- lightest
      fold_load[lightest] <- fold_load[lightest] + excl_df$n_rows[i]
    }

    pest_to_fold <- stats::setNames(excl_fold, excl_df$pesticide)

    # ── Shared pesticide rows → distributed evenly across folds ────────────
    # Within each shared pesticide, rows are randomly assigned so that each
    # fold receives an equal (±1) share.
    shared_folds <- data |>
      mutate(.row = seq_len(n())) |>
      filter(pesticide %in% shared_pests) |>
      group_by(pesticide) |>
      mutate(.fold = sample(rep_len(seq_len(n_folds), n()))) |>
      ungroup() |>
      select(.row, .fold)

    # ── Assemble final foldid vector ────────────────────────────────────────
    data |>
      mutate(.row = seq_len(n())) |>
      left_join(shared_folds, by = ".row") |>
      mutate(.foldid = case_when(
        pesticide %in% names(pest_to_fold) ~ pest_to_fold[pesticide],
        TRUE                               ~ .fold
      )) |>
      pull(.foldid) |>
      as.integer()
  })
}
