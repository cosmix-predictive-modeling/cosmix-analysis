file_name <- "data/data_test_20260930_completed_indirect.csv"

if(!file.exists(file_name)) {
  file_name <- "exports/data_test_20260930_indirect.csv"
  cosmix$data_test_indirect |> 
    dplyr::mutate(effect_class = NA) |>
    write.csv(file_name)
}

data_test <- read.csv(file_name)
# data_test_orig <- read.csv("exports/data_test_20260930_indirect.csv") |> dplyr::select(-effect_class)
# 
# waldo::compare(
#   data_test_orig,
#   data_test |> dplyr::select(-effect_class)
# )

mean(data_test$effect_class == cosmix$data_test_indirect$effect_class)

# ── Binarized accuracy ────────────────────────────────────────────────────────

binarize <- function(x) ifelse(x == "0", "0", "1")

mean(
  binarize(data_test$effect_class) == binarize(cosmix$data_test_indirect$effect_class)
)

# ── Confusion matrices ────────────────────────────────────────────────────────

all_levels <- sort(unique(cosmix$data_test_indirect$effect_class))

# Multi-class
caret::confusionMatrix(
  factor(data_test$effect_class, levels = all_levels),
  factor(cosmix$data_test_indirect$effect_class,  levels = all_levels)
)

# Binary (no-effect vs. any-effect)
caret::confusionMatrix(
  factor(binarize(data_test$effect_class)),
  factor(binarize(cosmix$data_test_indirect$effect_class)),
  positive = "1"
)

# Binary (seen pesticides)
caret::confusionMatrix(
  factor(binarize(data_test$effect_class))[cosmix$test_seen_idx_indirect],
  factor(binarize(cosmix$data_test_indirect$effect_class))[cosmix$test_seen_idx_indirect],
  positive = "1"
)

# Binary (unseen pesticides)
caret::confusionMatrix(
  factor(binarize(data_test$effect_class))[cosmix$test_unseen_idx_indirect],
  factor(binarize(cosmix$data_test_indirect$effect_class))[cosmix$test_unseen_idx_indirect],
  positive = "1"
)
