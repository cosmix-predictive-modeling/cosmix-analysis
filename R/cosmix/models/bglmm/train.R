#' Fit a Bayesian categorical mixed model via brms.
#'
#' Wraps [brms::brm()] with a `categorical` family for multi-class
#' classification, automatically appending a `(1 | reference_id)` random
#' intercept to the supplied fixed-effects formula.
#'
#' @param formula A one-sided or two-sided R formula containing only
#'   fixed effects. The response variable and the `(1 | reference_id)`
#'   random intercept are added automatically.
#' @param data A data frame that must contain a `reference_id` column and
#'   all predictors referenced in `formula`.
#' @param chains Number of MCMC chains.
#' @param iter Total number of MCMC iterations per chain (including warmup).
#' @param warmup Number of warmup iterations per chain.
#' @param cores Number of CPU cores to use for parallel chains.
#' @param seed Optional integer seed for reproducibility.
#' @param ... Additional arguments passed to [brms::brm()].
#'
#' @return A `brmsfit` object.
#'
#' @export
train <- function(
    formula,
    data,
    chains  = 4,
    iter    = 2000,
    warmup  = 1000,
    cores   = parallel::detectCores(),
    seed    = 840,
    ...
) {
  box::use(brms[brm, brmsformula, categorical], withr[with_seed])

  # Extract response and RHS from the supplied formula, then append
  # the reference_id random intercept.
  lhs <- deparse(formula[[2]])
  rhs <- deparse(formula[[3]])
  full_formula <- brmsformula(
    stats::as.formula(
      paste0(lhs, " ~ ", rhs, " + (1 | reference_id)")
    )
  )

  withr::with_seed(seed, {
    brm(
      formula = full_formula,
      data    = data,
      family  = categorical(link = "logit"),
      chains  = chains,
      iter    = iter,
      warmup  = warmup,
      cores   = cores,
      seed    = seed,
      backend = "cmdstanr",
      ...
    )
  })
}
