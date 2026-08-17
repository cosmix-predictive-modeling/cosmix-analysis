#' Train a multiclass CatBoost model.
#'
#' All hyperparameter defaults match the sandbox script exactly.
#' `class_weights` defaults to `NULL` (commented out in the sandbox).
#'
#' @param train_pool A CatBoost pool (from [make_pool()]).
#' @param test_pool  Optional evaluation pool passed to [catboost::catboost.train()].
#'   `NULL` (default) matches the sandbox.
#' @param iterations      Number of boosting iterations.
#' @param learning_rate   Step size shrinkage.
#' @param depth           Maximum tree depth.
#' @param l2_leaf_reg     L2 regularisation on leaf values.
#' @param random_strength Variance of the random score added to split scores.
#' @param bagging_temperature Temperature for the Bayesian bootstrap.
#' @param bootstrap_type  Bootstrap scheme (`"Bayesian"`, `"Bernoulli"`, etc.).
#' @param class_weights   Named/ordered numeric vector of per-class weights, or
#'   `NULL` to disable (default, as in the sandbox).
#' @param od_type  Overfitting detector type (`"Iter"` or `"IncToDec"`).
#' @param od_wait  Number of iterations to wait after the last improvement.
#' @param random_seed Integer seed for reproducibility.
#' @param verbose   Print evaluation every this many iterations.
#'
#' @return A CatBoost model object.
#'
#' @export
train <- function(train_pool,
                  test_pool           = NULL,
                  iterations          = 6000,
                  learning_rate       = 0.05,
                  depth               = 12,
                  l2_leaf_reg         = 5,
                  random_strength     = 1,
                  bagging_temperature = 1,
                  bootstrap_type      = "Bayesian",
                  class_weights       = NULL,
                  od_type             = "Iter",
                  od_wait             = 100,
                  random_seed         = 840,
                  verbose             = 100) {
  box::use(catboost[catboost.train], withr[with_seed])

  params <- list(
    loss_function       = "MultiClass",
    eval_metric         = "Accuracy",
    iterations          = iterations,
    learning_rate       = learning_rate,
    depth               = depth,
    l2_leaf_reg         = l2_leaf_reg,
    random_strength     = random_strength,
    bagging_temperature = bagging_temperature,
    bootstrap_type      = bootstrap_type,
    # class_weights     = class_weights,
    od_type             = od_type,
    od_wait             = od_wait,
    random_seed         = random_seed,
    verbose             = verbose
  )

  withr::with_seed(random_seed, {
    catboost.train(
      learn_pool = train_pool,
      test_pool  = test_pool,
      params     = params
    )
  })
}
