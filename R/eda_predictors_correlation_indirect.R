library(dplyr)
library(ggplot2)
library(patchwork)

# ── Association functions ─────────────────────────────────────────────────────

cramer_v <- function(x, y) {
  ok   <- !is.na(x) & !is.na(y)
  tbl  <- table(x[ok], y[ok])
  chi2 <- suppressWarnings(chisq.test(tbl, correct = FALSE)$statistic)
  n    <- sum(tbl)
  k    <- min(nrow(tbl) - 1L, ncol(tbl) - 1L)
  as.numeric(sqrt(chi2 / (n * k)))
}

eta <- function(cat, num) {
  ok          <- !is.na(cat) & !is.na(num)
  cat         <- cat[ok]; num <- num[ok]
  grand_mean  <- mean(num)
  ss_total    <- sum((num - grand_mean)^2)
  group_means <- tapply(num, cat, mean)
  group_ns    <- as.integer(table(cat))
  ss_between  <- sum(group_ns * (group_means - grand_mean)^2)
  sqrt(ss_between / ss_total)
}

# ── Association matrix ────────────────────────────────────────────────────────

preds <- cosmix$data_train_indirect |> select(-effect_class)
vars  <- names(preds)
types <- sapply(preds, function(x) if (is.numeric(x)) "num" else "cat")

assoc <- matrix(NA_real_, nrow = length(vars), ncol = length(vars), dimnames = list(vars, vars))
diag(assoc) <- 1

for (i in seq_along(vars)) {
  for (j in seq_len(i - 1)) {
    v <- if (types[i] == "cat" && types[j] == "cat") {
      cramer_v(preds[[i]], preds[[j]])
    } else if (types[i] == "cat" && types[j] == "num") {
      eta(preds[[i]], preds[[j]])
    } else if (types[i] == "num" && types[j] == "cat") {
      eta(preds[[j]], preds[[i]])
    } else {
      abs(cor(preds[[i]], preds[[j]], use = "complete.obs"))
    }
    assoc[i, j] <- assoc[j, i] <- v
  }
}

# ── Plot 1: association heatmap ───────────────────────────────────────────────

measure_label <- function(v1, v2) {
  t1 <- types[v1]; t2 <- types[v2]
  if (v1 == v2) return("—")
  if (t1 == "cat" && t2 == "cat") "Cramér's V"
  else if (t1 == "num" && t2 == "num") "|Pearson r|"
  else "η"
}

assoc_long <- as.data.frame(as.table(assoc)) |>
  setNames(c("var1", "var2", "value")) |>
  mutate(
    measure = mapply(measure_label, var1, var2),
    label = ifelse(
      var1 == var2, "1",
      as.character(round(value, 3))
    ),
    var1 = factor(var1, levels = rev(vars)),
    var2 = factor(var2, levels = vars)
  )

p_assoc <- ggplot(assoc_long, aes(var2, var1, fill = value)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = label), size = 3.2, lineheight = 1.3) +
  scale_fill_gradient(low = "white", high = "#2166ac", limits = c(0, 1)) +
  labs(x = NULL, y = NULL, title = "Predictor association",
       subtitle = "Cramér's V (cat–cat) · η (cat–num)") +
  theme_minimal(base_size = 11) +
  theme(panel.grid  = element_blank(),
        axis.text   = element_text(face = "bold"),
        legend.position = "none")

# ── Plot 2: endpoint distribution by pesticide_type ──────────────────────────

endpoint_counts <- cosmix$data_train_indirect |>
  count(pesticide_type, endpoint) |>
  group_by(endpoint) |>
  mutate(prop = n / sum(n)) |>
  ungroup() |>
  mutate(endpoint = reorder(endpoint, prop * (pesticide_type == "herbicide")))

p_endpoint <- ggplot(
  endpoint_counts,
  aes(x = prop, y = endpoint, fill = pesticide_type)
) +
  geom_col() +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_fill_brewer(palette = "Set2", name = NULL) +
  labs(x = "Proportion", y = NULL,
       title = "Endpoint composition by pesticide type") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom",
        panel.grid.major.y = element_blank(),
        axis.text.y = element_text(size = 8))

# ── Plot 3: hu_log distribution by pesticide_type ────────────────────────────

p_hu <- ggplot(cosmix$data_train_indirect, aes(x = pesticide_type, y = hu_log)) +
  geom_boxplot(outlier.size = 0.8, width = 0.5) +
  labs(x = NULL, y = "hu_log",
       title = "hu_log by pesticide type") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major.x = element_blank(),
        axis.text.x = element_text(angle = 20, hjust = 1))

# ── Combined figure ───────────────────────────────────────────────────────────

fig <- (p_endpoint | (p_assoc / p_hu)) +
  plot_layout(widths = c(2, 1)) +
  plot_annotation(title = "Predictor relationships — training data")

print(fig)

# ggsave("output/eda_predictors.png", fig, width = 14, height = 8, dpi = 150)
