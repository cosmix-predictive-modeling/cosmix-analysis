#' Fit a multinomial generalized linear mixed model via glmmTMB.
#'
#' A thin wrapper around [glmmTMB::glmmTMB()] with the family fixed to
#' `multinomial(link = "logit")`, automatically appending a
#' `(1 | reference_id)` random intercept to the supplied fixed-effects
#' formula.
#'
#' @param formula A two-sided R formula containing only fixed effects.
#'   The `(1 | reference_id)` random intercept is appended automatically.
#' @param data A data frame that must contain a `reference_id` column and
#'   all predictors referenced in `formula`.
#' @param seed Optional integer seed for reproducibility.
#' @param ... Additional arguments passed to [glmmTMB::glmmTMB()].
#'
#' @return A `glmmTMB` object.
#'
#' @export
train <- function(formula, data, seed = 840, ...) {
  box::use(glmmTMB[glmmTMB, multinomial], withr[with_seed])

  lhs <- deparse(formula[[2]])
  rhs <- deparse(formula[[3]])
  full_formula <- stats::as.formula(
    paste0(lhs, " ~ ", rhs, " + (1 | reference_id)")
  )

  withr::with_seed(seed, {
    glmmTMB(
      formula = full_formula,
      data    = data,
      family  = multinomial(link = "logit"),
      ...
    )
  })
}
