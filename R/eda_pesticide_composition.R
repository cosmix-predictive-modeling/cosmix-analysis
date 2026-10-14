## Pesticide composition of the test dataset and its subdivisions
##
## Studies the class-0 (no-effect) baseline of cosmix$data_test, overall and
## within each subdivision: effect_type (direct / indirect) and the
## seen / unseen pesticide split used for model evaluation.
##
## Motivation: the class-0 baseline is lower on unseen pesticides than on seen
## ones. This script checks whether that gap is a composition artifact (a few
## pesticides dominate the unseen subset) or reflects a systematic property.

library(dplyr)
library(ggplot2)

df <- cosmix$data_test

# ── Subset labels ─────────────────────────────────────────────────────────────
df$subset <- NA_character_
df$subset[cosmix$test_seen_idx] <- "seen"
df$subset[cosmix$test_unseen_idx] <- "unseen"
stopifnot(!any(is.na(df$subset)))

# ── Subset-level summary ──────────────────────────────────────────────────────
# Rows, distinct pesticides, and class-0 rate per subdivision.
# Subsets overlap by design (e.g. "direct" includes both seen and unseen rows).
subset_summary <- lapply(
  c("all", "seen", "unseen", "direct", "indirect"),
  function(s) {
    d <- switch(s,
      all      = df,
      seen     = df[df$subset == "seen", ],
      unseen   = df[df$subset == "unseen", ],
      direct   = df[df$effect_type == "direct", ],
      indirect = df[df$effect_type == "indirect", ]
    )
    data.frame(
      subset      = s,
      n_rows      = nrow(d),
      n_pests     = n_distinct(d$pesticide),
      p0          = mean(d$effect_class == "0"),
      prop_indirect = mean(d$effect_type == "indirect")
    )
  }
) |> bind_rows()

print(subset_summary)

# ── Per-pesticide table ───────────────────────────────────────────────────────
# One row per pesticide x effect_type: number of rows and class-0 rate.
pest_summary <- df |>
  group_by(pesticide, effect_type) |>
  summarise(
    subset   = paste(unique(subset), collapse = "&"),
    n        = n(),
    p0       = mean(effect_class == "0"),
    .groups  = "drop"
  ) |>
  arrange(subset, effect_type, p0)

print(pest_summary, n = Inf)

# ── Dominance: how much each pesticide contributes to each subset ─────────────
# A subset with few pesticides and a dominant one is sensitive to the
# idiosyncratic class-0 rate of that pesticide.
dominance <- df |>
  group_by(subset, pesticide) |>
  summarise(n = n(), .groups = "drop") |>
  group_by(subset) |>
  mutate(prop = n / sum(n)) |>
  arrange(subset, desc(prop))

print(dominance, n = Inf)

# No grouping by subset
dominance_overall <- df |>
  group_by(pesticide) |>
  summarise(n = n(), .groups = "drop") |>
  mutate(prop = n / sum(n)) |>
  arrange(desc(prop))
print(dominance_overall, n = Inf)

dominance_indirect <- df |>
  filter(effect_type == "indirect") |>
  group_by(pesticide) |>
  summarise(n = n(), .groups = "drop") |>
  mutate(prop = n / sum(n)) |>
  arrange(desc(prop)) |>
  print(n = Inf)

# ── Plots ─────────────────────────────────────────────────────────────────────
# Per-pesticide class-0 rate, split by effect_type; point size = rows.
pest_summary |>
  filter(effect_type == "direct") |>
  ggplot(aes(pesticide, p0)) +
  geom_point(aes(size = n)) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(y = "P(effect_class == 0)", title = "Class-0 rate per pesticide (direct)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Per-pesticide class-0 rate for unseen vs seen pesticides (all rows)
df |>
  group_by(pesticide, subset) |>
  summarise(n = n(), p0 = mean(effect_class == "0"), .groups = "drop") |>
  ggplot(aes(pesticide, p0, color = subset)) +
  geom_point(aes(size = n), alpha = 0.7,
             position = position_dodge(width = 0.4)) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(y = "P(effect_class == 0)", title = "Class-0 rate per pesticide: seen vs unseen") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
