# EDA for the supporting material of the paper.
#
# Analyses:
#   1. Composition of the full dataset (train + test): horizontal bar charts
#      of observations per endpoint and per pesticide.
#   2. Effect-type x effect-class contingency table (training set only).
#   3. Distribution of raw paf_acute by effect class (training set only),
#      kernel density curves (geom_density), each integrating to 1.
#
# Output:
#   manuscript/figures/eda_supporting_bar_endpoint_{pdf,png}
#   manuscript/figures/eda_supporting_bar_pesticide_{pdf,png}
#   manuscript/figures/eda_supporting_paf_acute_density_{pdf,png}
#   manuscript/exports/tables/eda_supporting_effect_class_table_{csv,docx}
#   manuscript/exports/tables/eda_supporting_composition_counts.csv

STAMP   <- format(Sys.Date(), "%Y%m%d")
FIG_DIR <- "manuscript/figures"
TAB_DIR <- "manuscript/exports/tables"
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)

box::use(
  dplyr[bind_rows, count, mutate, select, arrange, desc, filter, summarise, n, left_join, n_distinct],
  ggplot2[...],
  scales[percent]
)
box::use(cosmix.data[cosmix_cases])

# ── Data: train + test raw rows from the same split used by the models ───────
# Re-evaluating split.R here keeps this script self-contained and guarantees
# the identical (seed 840) split.
split_env <- new.env()
eval(parse(text = paste(readLines("R/cosmix/data/split.R"), collapse = "\n")),
     envir = split_env)

split_out <- split_env$split(cosmix_cases)
train_raw <- split_out$train
test_raw  <- split_out$test

combo <- bind_rows(
  train_raw |> mutate(split = "train"),
  test_raw  |> mutate(split = "test")
) |> select(-n_applications)  # incompatible types across splits, not needed

CLASS_LAB <- c(`0` = "No Effect", `1` = "Slight Effect", `2` = "Clear Effect")

# ── Missingness report ────────────────────────────────────────────────────────
miss <- sapply(combo[c("endpoint", "pesticide", "effect_type", "effect_class")],
               \(x) sum(is.na(x)))
cat("Missing values in key variables (combined dataset):\n"); print(miss)

paf_train <- with(train_raw,
                  pnorm(log10(concentration_ug_L / 1e3),
                        mean = mu_log10_mg_L_acute,
                        sd   = sd_log10_acute))
cat(sprintf("paf_acute missing in training set: %d of %d rows (excluded from Fig. C)\n",
            sum(is.na(paf_train)), length(paf_train)))
stopifnot(!any(is.na(combo$endpoint)), !any(is.na(combo$pesticide)))

# ── 1. Composition of the full dataset: horizontal bar charts ──────────────────
# Bars sorted by count; many-category variables are truncated to the top n
# categories plus an aggregated "Other" bar (full counts are in the CSV).
pie_df <- function(var) {
  count(combo, .data[[var]], name = "n_obs") |>
    arrange(desc(n_obs))
}

bar_plot <- function(var, x_title, fname, n_top = Inf, width = 6.5, height = 5.5) {
  df <- pie_df(var) |> mutate(cat = .data[[var]], is_other = FALSE)
  if (nrow(df) > n_top) {
    n_rest <- nrow(df) - n_top
    df <- bind_rows(
      df[seq_len(n_top), ],
      data.frame(cat = sprintf("Other (%d %ss)", n_rest, var),
                 n_obs = sum(df$n_obs[-seq_len(n_top)]), is_other = TRUE)
    )
  }
  df <- df |>
    mutate(cat = gsub("_", " ", cat),
           lab = sprintf("%s (%s)", format(n_obs, big.mark = ","),
                         percent(n_obs / nrow(combo), accuracy = 0.1)),
           cat = factor(cat, levels = rev(cat)))
  p <- ggplot(df, aes(n_obs, cat, fill = is_other)) +
    geom_col(width = 0.75) +
    geom_text(aes(label = lab), hjust = -0.08, size = 3, family = "serif") +
    scale_fill_manual(values = c(`FALSE` = "#3B6A9C", `TRUE` = "grey65"),
                      guide = "none") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.22)),
                       labels = scales::label_comma()) +
    labs(x = x_title, y = NULL) +
    theme_classic(base_size = 11, base_family = "serif") +
    theme(axis.text = element_text(colour = "black"),
          axis.text.y = element_text(size = 9),
          axis.line.y = element_blank(), axis.ticks.y = element_blank())
  ggsave(file.path(FIG_DIR, paste0(fname, ".png")), p,
         width = width, height = height, dpi = 600)
  ggsave(file.path(FIG_DIR, paste0(fname, ".pdf")), p,
         width = width, height = height, device = cairo_pdf)
  p
}

p_endpoint  <- bar_plot("endpoint", "Number of observations",
                        "eda_supporting_bar_endpoint", height = 5)
p_pesticide <- bar_plot("pesticide", "Number of observations",
                        "eda_supporting_bar_pesticide", n_top = 25, height = 7)

# CSV of the underlying counts
comp_tab <- bind_rows(
  count(combo, endpoint,  name = "n_obs") |> mutate(variable = "endpoint"),
  count(combo, pesticide, name = "n_obs") |> mutate(variable = "pesticide")
) |>
  mutate(share = n_obs / sum(n_obs), .by = variable)
comp_csv <- file.path(TAB_DIR, sprintf("eda_supporting_composition_counts_%s.csv", STAMP))
write.csv(comp_tab, comp_csv, row.names = FALSE)

# ── 2. Effect-type x effect-class table (training set only) ──────────────────
eff_tab <- count(train_raw, effect_type, effect_class, name = "n_obs") |>
  mutate(
    effect_class = factor(effect_class, levels = names(CLASS_LAB),
                          labels = unname(CLASS_LAB))
  ) |>
  tidyr::pivot_wider(names_from = effect_class, values_from = n_obs,
                     values_fill = 0) |>
  mutate(Total = `No Effect` + `Slight Effect` + `Clear Effect`)

eff_tab <- bind_rows(eff_tab,
  summarise(eff_tab, effect_type = "Total", across(-effect_type, sum))) |>
  arrange(desc(effect_type == "Total"), desc(effect_type == "Direct"))

print(eff_tab)
eff_csv <- file.path(TAB_DIR, sprintf("eda_supporting_effect_class_table_%s.csv", STAMP))
write.csv(eff_tab, eff_csv, row.names = FALSE)

# ── 3. paf_acute density by class (training set only) ────────────────────────
paf_df <- train_raw |>
  mutate(paf_acute = paf_train,
         class = factor(effect_class, levels = names(CLASS_LAB),
                        labels = unname(CLASS_LAB))) |>
  filter(!is.na(paf_acute))

# bounds keeps each kernel density inside the support [0, 1]; every class
# density integrates to 1 by construction.
p_paf <- ggplot(paf_df, aes(paf_acute, fill = class, colour = class)) +
  geom_density(alpha = 0.35, linewidth = 0.7, bounds = c(0, 1)) +
  scale_fill_manual(values = c("No Effect" = "#4477AA", "Slight Effect" = "#DDAA33",
                               "Clear Effect" = "#BB5566")) +
  scale_colour_manual(values = c("No Effect" = "#4477AA", "Slight Effect" = "#DDAA33",
                                 "Clear Effect" = "#BB5566")) +
  scale_x_continuous(limits = c(0, 1), expand = expansion(mult = c(0.01, 0.01))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = expression(paf[acute]), y = "Density", fill = NULL, colour = NULL) +
  theme_classic(base_size = 12, base_family = "serif") +
  theme(axis.text = element_text(colour = "black"),
        legend.position = "inside", legend.position.inside = c(0.8, 0.8))
ggsave(file.path(FIG_DIR, "eda_supporting_paf_acute_density.png"), p_paf,
       width = 6.5, height = 4, dpi = 600)
ggsave(file.path(FIG_DIR, "eda_supporting_paf_acute_density.pdf"), p_paf,
       width = 6.5, height = 4, device = cairo_pdf)
# ── Word document for the supporting material ────────────────────────────────
# All paragraphs are built with fpar/ftext and Times New Roman 12 so that no
# style other than Normal is applied.
box::use(
  officer[read_docx, body_add_fpar, body_add_img, fp_text, fp_par, fpar, ftext],
  flextable[flextable, set_table_properties, font, fontsize, bold, align, padding,
            line_spacing, body_add_flextable]
)

TNR <- fp_text(font.family = "Times New Roman", font.size = 12)
par <- function(..., center = FALSE) {
  doc <<- body_add_fpar(doc,
    fpar(ftext(paste(..., collapse = ""), TNR),
         fp_p = if (center) fp_par(text.align = "center") else fp_par()))
}

doc <- read_docx()

# Title (Normal style, regular paragraph)
par("Dataset composition and class distribution")

n_all    <- nrow(combo)
n_train  <- nrow(train_raw)
n_test   <- nrow(test_raw)
n_end    <- n_distinct(combo$endpoint)
n_pest   <- n_distinct(combo$pesticide)
top_end  <- head(pie_df("endpoint"), 3)
top_pest <- head(pie_df("pesticide"), 3)

par("The full dataset combines the training and test partitions of the ",
    "reference\u2013pesticide\u2013endpoint cases (n = ", n_all,
    "; training set n = ", n_train, ", test set n = ", n_test, "). ",
    "It contains ", n_pest, " distinct pesticides evaluated against ", n_end,
    " experimental endpoints. Figures 1 and 2 summarise the composition of the ",
    "combined dataset in terms of the number of observations per endpoint and ",
    "per pesticide, respectively.")
par("The number of observations is unevenly distributed across endpoints. ",
    "The most represented endpoints are ", gsub("_", " ", top_end$endpoint[1]), " (",
    top_end$n_obs[1], " observations, ",
    percent(top_end$n_obs[1] / n_all, accuracy = 1), "), ",
    gsub("_", " ", top_end$endpoint[2]), " (", top_end$n_obs[2], ", ",
    percent(top_end$n_obs[2] / n_all, accuracy = 1), "), and ",
    gsub("_", " ", top_end$endpoint[3]), " (", top_end$n_obs[3], ", ",
    percent(top_end$n_obs[3] / n_all, accuracy = 1), "). Similarly, the ",
    "distribution over pesticides is uneven; the three most represented ",
    "pesticides are ", top_pest$pesticide[1], " (", top_pest$n_obs[1], "), ",
    top_pest$pesticide[2], " (", top_pest$n_obs[2], "), and ",
    top_pest$pesticide[3], " (", top_pest$n_obs[3], ").")

par("Figure 1. Number of observations per endpoint in the combined training ",
    "and test dataset (n = ", n_all, "). Labels report counts and percentages ",
    "of the total.", center = TRUE)
doc <- body_add_img(doc, src = file.path(FIG_DIR, "eda_supporting_bar_endpoint.png"),
                    width = 6.5, height = 5)
par("Figure 2. Number of observations per pesticide in the combined training ",
    "and test dataset (n = ", n_all, "). The 25 most represented pesticides ",
    "are shown; the remaining ", n_pest - 25, " are aggregated in \u201cOther\u201d. ",
    "Labels report counts and percentages of the total.", center = TRUE)
doc <- body_add_img(doc, src = file.path(FIG_DIR, "eda_supporting_bar_pesticide.png"),
                    width = 6.5, height = 7)

# Effect-type x effect-class table (training only)
par("Table 1 reports the number of training-set observations cross-classified ",
    "by effect type (direct versus indirect) and effect class (No Effect, ",
    "Slight Effect, Clear Effect). The Total row sums the direct and indirect ",
    "rows within each class.")
par("Table 1. Number of training-set observations by effect type and effect ",
    "class.", center = TRUE)

ft <- flextable(eff_tab) |>
  set_table_properties(layout = "autofit") |>
  font(fontname = "Times New Roman", part = "all") |>
  fontsize(size = 12, part = "all") |>
  bold(part = "header") |>
  bold(i = eff_tab$effect_type == "Total", part = "body") |>
  align(align = "center", j = 2:5, part = "all") |>
  padding(padding = 4, part = "all") |>
  line_spacing(space = 1, part = "all")
doc <- body_add_flextable(doc, ft)

par("The distribution of the acute Potentially Affected Fraction (paf_acute), ",
    "computed on the training set only, is shown in Figure 3 for the three ",
    "effect classes. The three class-specific distributions are shown as kernel ",
    "density estimates, each normalised separately so that the total area ",
    "equals one. Observations with missing acute toxicity ",
    "distribution parameters (", sum(is.na(paf_train)), " of ", n_train,
    " training rows) were excluded from this figure; all other analyses use ",
    "the complete training set.")

par("Figure 3. Kernel density estimates of paf_acute in the training set by ",
    "effect class (No Effect, Slight Effect, Clear Effect); each class is ",
    "normalised to unit area. Observations ",
    "with missing paf_acute (", sum(is.na(paf_train)), ") are excluded.",
    center = TRUE)
doc <- body_add_img(doc, src = file.path(FIG_DIR, "eda_supporting_paf_acute_density.png"),
                    width = 6.5, height = 4)

docx_path <- file.path(TAB_DIR, sprintf("eda_supporting_%s.docx", STAMP))
print(doc, docx_path)

cat("\nWritten:\n", comp_csv, "\n", eff_csv, "\n", docx_path, "\n",
    file.path(FIG_DIR, "eda_supporting_bar_endpoint.png"), "\n",
    file.path(FIG_DIR, "eda_supporting_bar_pesticide.png"), "\n",
    file.path(FIG_DIR, "eda_supporting_paf_acute_density.png"), "\n", sep = "")
