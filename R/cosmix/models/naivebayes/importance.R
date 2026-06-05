#' Extract variable importance from a fitted RFE profile.
#'
#' Returns the variable importance scores as ranked by the RFE procedure.
#' These reflect feature utility across all evaluated subset sizes.
#'
#' @param model A `"cosmix_naivebayes"` object returned by [train()].
#'
#' @return A `varImp` object (data frame with an `Overall` column, rows named
#'   by feature).
#'
#' @export
variable_importance <- function(model) {
  box::use(caret[varImp])
  varImp(model$rfe_profile)
}
