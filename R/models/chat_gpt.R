test_gpt <- read.csv(here::here("data/completed_test.csv"))

test_gpt <- test_gpt |> dplyr::as_tibble()


waldo::compare(
  cosmix$data_test_all |> dplyr::select(-effect_class),
  test_gpt |> dplyr::select(-effect_class),
)


# Multi-class accuracy
mean(test_gpt$effect_class == cosmix$data_test_all$effect_class)

# ── Binarized accuracy ────────────────────────────────────────────────────────

binarize <- function(x) ifelse(x == "0", "0", "1")

mean(
  binarize(test_gpt$effect_class) == binarize(cosmix$data_test_all$effect_class)
)

# ── Confusion matrices ────────────────────────────────────────────────────────

all_levels <- sort(unique(cosmix$data_test_all$effect_class))

# Multi-class
caret::confusionMatrix(
  factor(test_gpt$effect_class,              levels = all_levels),
  factor(cosmix$data_test_all$effect_class,  levels = all_levels)
)

# Binary (no-effect vs. any-effect)
caret::confusionMatrix(
  factor(binarize(test_gpt$effect_class)),
  factor(binarize(cosmix$data_test_all$effect_class)),
  positive = "1"
)
