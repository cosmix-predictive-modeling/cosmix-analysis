box::use(R/cosmix)
library(ggplot2)
library(dplyr)
library(tidyr)

# ── Build folds ───────────────────────────────────────────────────────────────

foldid     <- cosmix $ models $ glmnet $ make_pesticide_folds(cosmix$data_train)
data_train <- cosmix $ data_train

# ── Classify every pesticide as shared or exclusive ───────────────────────────
# Exclusive: all rows land in a single fold (unseen in that fold's CV round).
# Shared:    rows spread across all folds (seen in every fold's CV round).

pest_type <- data_train |>
  mutate(fold = foldid) |>
  summarise(
    n_rows         = n(),
    n_folds_present = n_distinct(fold),
    assigned_fold  = if_else(n_distinct(fold) == 1L, first(fold), NA_integer_),
    .by = pesticide
  ) |>
  mutate(type = if_else(n_folds_present == 1L, "Exclusive", "Shared")) |>
  arrange(type, desc(n_rows))

shared_pests <- filter(pest_type, type == "Shared")$pesticide
excl_pests   <- filter(pest_type, type == "Exclusive")$pesticide

cat("── Fold design summary ──────────────────────────────────────────────────\n")
cat("Total pesticides :", nrow(pest_type), "\n")
cat("  Shared         :", length(shared_pests), "(rows split evenly across all folds)\n")
cat("  Exclusive      :", length(excl_pests),   "(each assigned entirely to one fold)\n")
cat("Total rows       :", nrow(data_train), "\n\n")

# ── Per-fold seen / unseen analysis ──────────────────────────────────────────

fold_stats <- lapply(seq_len(max(foldid)), function(k) {
  pest_val   <- unique(data_train$pesticide[foldid == k])
  pest_train <- unique(data_train$pesticide[foldid != k])
  data.frame(
    fold     = k,
    n_rows   = sum(foldid == k),
    n_seen   = sum( pest_val %in% pest_train),
    n_unseen = sum(!pest_val %in% pest_train)
  )
}) |>
  bind_rows() |>
  mutate(
    pct_seen   = n_seen   / (n_seen + n_unseen),
    pct_unseen = n_unseen / (n_seen + n_unseen)
  )

print(fold_stats)


# ── Plot 1: Row balance across folds ─────────────────────────────────────────
# All folds should be near-equal in size.

fold_stats |>
  ggplot(aes(x = factor(fold), y = n_rows)) +
  geom_col(fill = "#4E79A7", width = 0.7) +
  geom_hline(yintercept = mean(fold_stats$n_rows), linetype = "dashed", colour = "grey40") +
  annotate("text", x = 0.6, y = mean(fold_stats$n_rows) + 8,
           label = paste0("mean = ", round(mean(fold_stats$n_rows))),
           hjust = 0, size = 3.2, colour = "grey30") +
  labs(title = "Plot 1 – Row balance across folds",
       x = "Fold", y = "# observations") +
  theme_minimal(base_size = 12)


# ── Plot 2: Seen / unseen pesticide ratio per fold ───────────────────────────
# The key property: each fold's validation set should be ~50% seen, ~50% unseen.

fold_stats |>
  pivot_longer(c(n_seen, n_unseen), names_to = "type", values_to = "n_pesticides") |>
  mutate(type = recode(type,
    n_seen   = "Seen (shared – also in training)",
    n_unseen = "Unseen (exclusive to this fold)"
  )) |>
  ggplot(aes(x = factor(fold), y = n_pesticides, fill = type)) +
  geom_col(position = "stack", width = 0.7) +
  geom_text(aes(label = n_pesticides),
            position = position_stack(vjust = 0.5), size = 3.5) +
  scale_fill_manual(values = c(
    "Seen (shared – also in training)"  = "#4E79A7",
    "Unseen (exclusive to this fold)"   = "#F28E2B"
  )) +
  labs(title = "Plot 2 – Seen vs. unseen pesticides per fold",
       subtitle = sprintf("Average: %.0f%% seen / %.0f%% unseen",
                          mean(fold_stats$pct_seen)   * 100,
                          mean(fold_stats$pct_unseen) * 100),
       x = "Fold", y = "# distinct pesticides in validation set", fill = NULL) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")


# ── Plot 3: Row distribution of shared pesticides across folds ───────────────
# Each shared pesticide's rows should be spread ~evenly so that every fold's
# training set has a comparable signal from that compound.

data_train |>
  filter(pesticide %in% shared_pests) |>
  mutate(fold = foldid) |>
  count(pesticide, fold) |>
  ggplot(aes(x = factor(fold), y = n)) +
  geom_col(fill = "#4E79A7", width = 0.7) +
  facet_wrap(~ pesticide, scales = "free_y") +
  labs(title = "Plot 3 – Row distribution of shared pesticides across folds",
       x = "Fold", y = "# rows") +
  theme_minimal(base_size = 11) +
  theme(strip.text = element_text(size = 8))


# ── Plot 4: Exclusive pesticide assignment ────────────────────────────────────
# Shows which exclusive pesticide lands in which fold and how many rows it
# contributes, so you can spot any fold dominated by a single large compound.

pest_type |>
  filter(type == "Exclusive") |>
  mutate(pesticide = reorder(pesticide, n_rows)) |>
  ggplot(aes(x = n_rows, y = pesticide, fill = factor(assigned_fold))) +
  geom_col(width = 0.75) +
  scale_fill_brewer(palette = "Paired", name = "Fold") +
  labs(title = "Plot 4 – Exclusive pesticides: row count and fold assignment",
       x = "# rows", y = NULL) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "right")
