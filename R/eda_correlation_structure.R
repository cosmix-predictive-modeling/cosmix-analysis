library(dplyr)
library(ggplot2)
library(patchwork)

# ── Data ──────────────────────────────────────────────────────────────────────

df <- cosmix.data::cosmix_cases |> filter(effect_type == "direct")

# ── Issue 1: (pesticide × endpoint) combos per reference ─────────────────────
# Each reference_id may test multiple (pesticide, endpoint) pairs, which
# creates within-study correlation between otherwise distinct observations.

combos_per_ref <- df |>
  distinct(reference_id, pesticide, endpoint) |>
  count(reference_id, name = "n_combos")

# Summary stats for annotation
med1  <- median(combos_per_ref$n_combos)
mean1 <- mean(combos_per_ref$n_combos)
pct_gt1 <- mean(combos_per_ref$n_combos > 1)

p1 <- ggplot(combos_per_ref, aes(x = n_combos)) +
  geom_histogram(binwidth = 1, boundary = 0.5, fill = "#4292c6", color = "white") +
  geom_vline(xintercept = med1, linetype = "dashed", color = "#d94701", linewidth = 0.8) +
  annotate(
    "text", x = med1 + 0.5, y = Inf, vjust = 1.5, hjust = 0,
    label = sprintf("median = %g\nmean = %.1f\n%g%% refs have >1 combo",
                    med1, mean1, round(100 * pct_gt1)),
    size = 3, color = "#d94701"
  ) +
  scale_x_continuous(breaks = seq(0, max(combos_per_ref$n_combos), by = 5)) +
  labs(
    x = "# (pesticide, endpoint) combinations",
    y = "# references",
    title = "How many (pesticide, endpoint) combinations does each reference test?",
    subtitle = sprintf(
      "%d references, %d unique (pesticide, endpoint) combos",
      n_distinct(df$reference_id), nrow(distinct(df, pesticide, endpoint))
    )
  ) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank())

# Row-count distribution: does more combos = more rows in that reference?
rows_per_ref <- df |>
  count(reference_id, name = "n_rows") |>
  left_join(combos_per_ref, by = "reference_id")

p2 <- ggplot(rows_per_ref, aes(x = n_combos, y = n_rows)) +
  geom_point(alpha = 0.5, size = 1.8, color = "#2c7fb8") +
  geom_smooth(method = "lm", se = FALSE, color = "#d94701", linewidth = 0.8) +
  scale_x_log10() +
  scale_y_log10() +
  labs(
    x = "# (pesticide, endpoint) combinations (log scale)",
    y = "# rows (log scale)",
    title = "Rows vs. combinations per reference"
  ) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank())

# ── Issue 2: concentration counts per (reference, pesticide, endpoint) ────────
# Within each group there are multiple tested concentrations, each yielding a
# separate row. Even conditioning on concentration, residual autocorrelation
# may remain (same study conditions).

conc_per_group <- df |>
  group_by(reference_id, pesticide, endpoint) |>
  summarise(n_conc = n_distinct(concentration_ug_L), .groups = "drop")

med2  <- median(conc_per_group$n_conc)
mean2 <- mean(conc_per_group$n_conc)

p3 <- ggplot(conc_per_group, aes(x = n_conc)) +
  geom_histogram(binwidth = 1, boundary = 0.5, fill = "#41ab5d", color = "white") +
  geom_vline(xintercept = med2, linetype = "dashed", color = "#d94701", linewidth = 0.8) +
  annotate(
    "text", x = med2 + 0.3, y = Inf, vjust = 1.5, hjust = 0,
    label = sprintf("median = %g\nmean = %.2f", med2, mean2),
    size = 3, color = "#d94701"
  ) +
  scale_x_continuous(breaks = 1:max(conc_per_group$n_conc)) +
  labs(
    x = "# distinct concentrations",
    y = "# (reference, pesticide, endpoint) groups",
    title = "Concentration replication within groups",
    subtitle = sprintf(
      "%d total groups across %d references",
      nrow(conc_per_group), n_distinct(df$reference_id)
    )
  ) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank())

# ── Concentration value distribution ─────────────────────────────────────────

# Overall distribution on log10 scale
p4 <- ggplot(df, aes(x = concentration_ug_L)) +
  geom_histogram(bins = 40, fill = "#807dba", color = "white") +
  scale_x_log10(
    breaks = 10^(-2:5),
    labels = scales::label_log()
  ) +
  labs(
    x = "Concentration (µg/L, log scale)",
    y = "# observations",
    title = "Overall concentration distribution"
  ) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank())

# Concentration distribution by endpoint (shows coverage differences)
p5 <- ggplot(df, aes(x = concentration_ug_L, y = reorder(endpoint, concentration_ug_L, median))) +
  geom_boxplot(outlier.size = 0.8, fill = "#bcbddc", color = "#3f007d", linewidth = 0.4) +
  scale_x_log10(
    breaks = 10^(-2:5),
    labels = scales::label_log()
  ) +
  labs(
    x = "Concentration (µg/L, log scale)",
    y = NULL,
    title = "Concentration distribution by endpoint"
  ) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())

# ── Combined figure ───────────────────────────────────────────────────────────

fig_issue1 <- (p1 | p2) +
  plot_annotation(
    title    = "Issue 1 — Within-reference correlation",
    subtitle = "References testing many (pesticide, endpoint) combos create correlated observation clusters",
    theme    = theme(plot.title = element_text(face = "bold", size = 13))
  )

fig_issue2 <- (p3 | p4 | p5) +
  plot_layout(widths = c(1, 1, 1.3)) +
  plot_annotation(
    title    = "Issue 2 — Within-group concentration replication & distribution",
    subtitle = "Multiple concentrations per group create dosimetric autocorrelation",
    theme    = theme(plot.title = element_text(face = "bold", size = 13))
  )

print(fig_issue1)
print(fig_issue2)

# ggsave("exports/eda_correlation_structure_issue1.png", fig_issue1, width = 13, height = 5, dpi = 150)
# ggsave("exports/eda_correlation_structure_issue2.png", fig_issue2, width = 16, height = 5.5, dpi = 150)
