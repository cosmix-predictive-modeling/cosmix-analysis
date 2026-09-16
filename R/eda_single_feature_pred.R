library(dplyr)

base_df <- cosmix$data_train |>
  mutate(effect_class = effect_class != 0) |>
  rename(y = effect_class)


retained <- character()

# Unified df with non-numeric features coerced to character (reused by both steps)
model_df <- base_df |>
  mutate(across(where(\(x) !is.numeric(x) & !is.logical(x)), as.character))

compute_univariate_associations <- function(df) {
  features <- setdiff(names(df), "y")

  purrr::map(features, \(feat) {
    x    <- df[[feat]]
    mask <- !is.na(x)
    y_sub <- df$y[mask]
    x_sub <- x[mask]
    tryCatch({
      glm_feat <- glm(y_sub ~ x_sub, family = "binomial")
      glm_null <- glm(y_sub ~ 1,     family = "binomial")
      tibble::tibble(feature = feat, delta_aic = AIC(glm_feat) - AIC(glm_null))
    }, error = \(e) tibble::tibble(feature = feat, delta_aic = NA_real_))
  }) |> purrr::list_rbind()
}

univariate_associations_df <- compute_univariate_associations(model_df)
  
retained_univariate <- univariate_associations_df |>
  filter(delta_aic < -1) |>
  with(feature)
filtered_univariate <- univariate_associations_df |>
  filter(delta_aic > -1) |>
  with(feature)

retained <- c(retained, retained_univariate)


# Interaction screening for non-retained features -------------------------
# For each NR feature, fit y ~ NR * feat for all other features.
# Null model is y ~ feat. Retain NR if any delta AIC < -1.

compute_interaction_screening <- function(df, nr_features) {
  all_features <- setdiff(names(df), "y")

  purrr::map(nr_features, \(nr) {
    x_nr <- df[[nr]]
    other_features <- setdiff(all_features, nr)

    purrr::map(other_features, \(feat) {
      x_feat <- df[[feat]]
      # Restrict to rows complete for both variables so both models
      # are fitted on identical observations (and AICs are comparable).
      mask   <- !is.na(x_nr) & !is.na(x_feat)
      y_sub      <- df$y[mask]
      x_nr_sub   <- x_nr[mask]
      x_feat_sub <- x_feat[mask]
      tryCatch({
        glm_int  <- glm(y_sub ~ x_nr_sub * x_feat_sub, family = "binomial")
        glm_null <- glm(y_sub ~ x_feat_sub,             family = "binomial")
        tibble::tibble(
          nr_feature    = nr,
          other_feature = feat,
          delta_aic     = AIC(glm_int) - AIC(glm_null)
        )
      }, error = \(e) tibble::tibble(
        nr_feature = nr, other_feature = feat, delta_aic = NA_real_
      ))
    }) |> purrr::list_rbind()
  }) |> purrr::list_rbind()
}

interaction_screening_df <- compute_interaction_screening(model_df, filtered_univariate)

retained_interaction <- interaction_screening_df |>
  group_by(nr_feature) |>
  summarize(min_delta_aic = min(delta_aic, na.rm = TRUE)) |>
  filter(min_delta_aic < -1) |>
  with(nr_feature)

retained_interaction

retained <- c(retained, retained_interaction)

# All feature were retained
setdiff(names(cosmix$data_train), retained)

cosmix$data_train 