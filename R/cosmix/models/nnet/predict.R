# ==============================================================================
# Predictions from a trained "cosmix_nnet" model
#
# This module deliberately does NOT import torch or coro via box::use: torch
# functions are called with explicit `torch::` / `coro::` prefixes, which
# resolve lazily at call time — the calling session must have both packages
# loaded first (library(torch); library(coro)).
# ==============================================================================

box::use(./utils[prep_inputs, make_dataloader, ensure_pkgs_loaded])


#' Predict class probabilities for new observations.
#'
#' Runs the trained network in eval mode (no gradients) over `newdata`,
#' preprocessed with the constants stored in the model.
#'
#' @param model      A `cosmix_nnet` model returned by [train()].
#' @param newdata    A data frame with the same columns used at training.
#'   Unknown pesticide names map to the UNK embedding; unseen categorical
#'   levels are one-hot encoded as all zeros.
#' @param batch_size Inference batch size.
#'
#' @return A numeric matrix (n_newdata × n_classes) of class probabilities,
#'   columns ordered as `model$classes`.  Rows align with `newdata` because
#'   the dataloader does not shuffle.
#'
#' @export
predict_proba_nnet <- function(model, newdata, batch_size = 512L) {
  ensure_pkgs_loaded()

  if (is.null(model$net) || is.null(model$classes) ||
      is.null(model$specs) || is.null(model$specs$levels_list))
    stop(
      "'model' is not a valid 'cosmix_nnet' object: it must contain 'net', ",
      "'classes' and 'specs' (see train()).  Legacy nnet.R exports must be ",
      "repackaged before prediction.", call. = FALSE
    )

  dl  <- make_dataloader(prep_inputs(newdata, model$specs), batch_size = batch_size)
  net <- model$net

  net$eval()
  batches <- list()
  torch::with_no_grad({
    coro::loop(for (b in dl) {
      batches[[length(batches) + 1L]] <-
        as.matrix(torch::nnf_softmax(net(b$pest_idx, b$X), dim = 2L))
    })
  })
  P <- do.call(rbind, batches)
  colnames(P) <- model$classes
  P
}


#' Predict class labels for new observations.
#'
#' @param model   A `cosmix_nnet` model returned by [train()].
#' @param newdata A data frame with the same columns used at training.
#' @param batch_size Inference batch size.
#'
#' @return A factor of predicted class labels (levels matching `model$classes`).
#'
#' @export
predict_nnet <- function(model, newdata, batch_size = 512L) {
  P <- predict_proba_nnet(model, newdata, batch_size = batch_size)
  factor(model$classes[max.col(P, ties.method = "first")], levels = model$classes)
}
