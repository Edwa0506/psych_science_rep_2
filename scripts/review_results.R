# Review the deposited outputs and the two completed MSI simulation runs.
# Run from the repository root: Rscript --vanilla scripts/review_results.R
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(dplyr, tidyr, readr, purrr, ggplot2)

# ==============================================================================
# Inputs and provenance
# ==============================================================================
# Use fixed run directories so a later submission cannot silently change this review.
original_run <- "output/computational_reproducibility/msi_20261115T223835Z_478357"
corrected_run <- "output/computational_reproducibility_harper_errors_fixed/msi_20261116T010151Z_670729"
input_dirs <- c(
  deposited = "harper_2025/zrv5h-osfstorage-archive",
  original_msi = file.path(original_run, "regenerated_data"),
  corrected_msi = file.path(corrected_run, "regenerated_data")
)
output_dir <- "output/results_review"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
stopifnot(file.exists(file.path(c(original_run, corrected_run), "complete.txt")))

files <- c(
  no_selection = "Combined_Assortative_Output_N300g0_M.01_diff-rep0.csv",
  selection = "Combined_Assortative_Output_N300g0_M.01_diff-rep1.csv",
  nonheritable = "Combined_Assortative_Output_N300g0_M.01_diff-rep0_0h2.csv",
  lekking = "Combined_Assortative_Output_N300g0_M.01_diff-rep1_lek.csv"
)
inputs <- crossing(source = names(input_dirs), model = names(files)) |>
  mutate(path = file.path(input_dirs[source], files[model]),
         md5 = unname(tools::md5sum(path)))
write_csv(inputs, file.path(output_dir, "input_files.csv"))

code_files <- list.files(file.path(original_run, "code"), pattern = "[.]R$")
code_check <- tibble(
  file = code_files,
  original_md5 = unname(tools::md5sum(file.path(original_run, "code", code_files))),
  reference_md5 = unname(tools::md5sum(file.path(corrected_run, "code/original", code_files)))
) |>
  mutate(identical = original_md5 == reference_md5)
stopifnot(all(code_check$identical))
write_csv(code_check, file.path(output_dir, "frozen_baseline_check.csv"))

# ==============================================================================
# Read the generation-level outputs and check the complete simulation grids
# ==============================================================================
# Keep the stored scalar outcomes and population means. The CSVs do not contain
# individual agents or within-population trait/preference variances.
data <- pmap(inputs, function(source, model, path, md5) {
  message("Reading ", source, ": ", model)
  raw <- read_csv(
    path, show_col_types = FALSE, progress = FALSE, name_repair = "minimal",
    col_select = c(sim, gen, num_prefs, N, genetic_tp_mean_corr,
                   assort_mean_corr, starts_with("trait"))
  )
  stopifnot(nrow(problems(raw)) == 0L)
  raw |>
    transmute(
      source = source, model = model, sim, gen, num_prefs,
      individual_r = genetic_tp_mean_corr, partner_r = assort_mean_corr,
      population = N,
      mean_trait = rowMeans(pick(all_of(paste0("trait", 1:10)))),
      mean_preference = rowMeans(pick(all_of(paste0("traitpref", 1:10))))
    )
}) |>
  bind_rows()

outcomes <- c("individual_r", "partner_r", "population", "mean_trait", "mean_preference")
checks <- data |>
  group_by(source, model) |>
  summarise(
    rows = n(), unique_rows = n_distinct(sim, gen, num_prefs),
    repetitions = n_distinct(sim),
    valid_generations = all(gen %in% 1:100),
    valid_preferences = all(num_prefs %in% 1:10),
    all_finite = all(is.finite(as.matrix(pick(all_of(outcomes))))),
    valid_correlations = all(abs(individual_r) <= 1 & abs(partner_r) <= 1),
    positive_population = all(population > 0), .groups = "drop"
  )
stopifnot(
  all(checks$rows == 100000L), all(checks$unique_rows == 100000L),
  all(checks$repetitions == 100L), all(checks$valid_generations),
  all(checks$valid_preferences), all(checks$all_finite),
  all(checks$valid_correlations), all(checks$positive_population)
)
write_csv(checks, file.path(output_dir, "grid_checks.csv"))

control_check <- inputs |>
  filter(source != "deposited") |>
  select(source, model, md5) |>
  pivot_wider(names_from = source, values_from = md5) |>
  mutate(identical_files = original_msi == corrected_msi)
stopifnot(all(control_check$identical_files[
  control_check$model %in% c("no_selection", "nonheritable")
]))
write_csv(control_check, file.path(output_dir, "msi_file_comparison.csv"))

# ==============================================================================
# Published headline statistics and trajectories
# ==============================================================================
# These are correlations BETWEEN the two correlation measures. They are not
# partner correlations, and their original Pearson P-values treat dependent
# generations as independent. Retain the point estimates for reproduction only.
published <- tibble(
  model = names(files), published_r = c(0.989, 0.975, 0.816, 0.978)
)
headline <- data |>
  group_by(source, model) |>
  summarise(r = cor(individual_r, partner_r), .groups = "drop") |>
  pivot_wider(names_from = source, values_from = r) |>
  left_join(published, by = "model") |>
  mutate(
    original_minus_deposited = original_msi - deposited,
    corrected_minus_original = corrected_msi - original_msi
  )
write_csv(headline, file.path(output_dir, "headline_correlations.csv"))

trajectories <- data |>
  group_by(source, model, num_prefs, gen) |>
  summarise(across(all_of(outcomes), mean), .groups = "drop") |>
  pivot_longer(all_of(outcomes), names_to = "outcome", values_to = "value")
write_csv(trajectories, file.path(output_dir, "mean_trajectories.csv"))

curve_comparison <- trajectories |>
  pivot_wider(names_from = source, values_from = value) |>
  group_by(model, outcome) |>
  summarise(
    original_deposited_rmse = sqrt(mean((original_msi - deposited)^2)),
    original_deposited_max_abs = max(abs(original_msi - deposited)),
    corrected_original_rmse = sqrt(mean((corrected_msi - original_msi)^2)),
    corrected_original_max_abs = max(abs(corrected_msi - original_msi)),
    .groups = "drop"
  )
write_csv(curve_comparison, file.path(output_dir, "curve_comparison.csv"))

# ==============================================================================
# Generations 50-100: average each trajectory before estimating uncertainty
# ==============================================================================
late_runs <- data |>
  filter(gen >= 50) |>
  group_by(source, model, num_prefs, sim) |>
  summarise(across(all_of(outcomes), mean), .groups = "drop") |>
  pivot_longer(all_of(outcomes), names_to = "outcome", values_to = "value")
late <- late_runs |>
  group_by(source, model, num_prefs, outcome) |>
  summarise(mean = mean(value), mcse = sd(value) / sqrt(n()),
            repetitions = n(), .groups = "drop") |>
  mutate(lower = mean - qt(0.975, repetitions - 1) * mcse,
         upper = mean + qt(0.975, repetitions - 1) * mcse)
write_csv(late, file.path(output_dir, "late_generation_summary.csv"))

# MSI runs use the same seed for each model/preference/repetition combination.
# Pair repetitions to estimate Monte Carlo uncertainty in the joint correction.
# Random-number consumption can diverge after the first changed birth or tie;
# this does not prevent pairing runs by their randomized starting seed.
# Do not pair the deposited data: their random seeds were not supplied.
changes <- late_runs |>
  filter(source != "deposited") |>
  pivot_wider(names_from = source, values_from = value) |>
  mutate(difference = corrected_msi - original_msi) |>
  group_by(model, num_prefs, outcome) |>
  summarise(
    original = mean(original_msi), corrected = mean(corrected_msi),
    mcse = sd(difference) / sqrt(n()), difference = mean(difference),
    repetitions = n(), .groups = "drop"
  ) |>
  mutate(lower = difference - qt(0.975, repetitions - 1) * mcse,
         upper = difference + qt(0.975, repetitions - 1) * mcse)
stopifnot(all(changes$repetitions == 100L),
          all(is.finite(changes$difference)), all(is.finite(changes$mcse)))
write_csv(changes, file.path(output_dir, "correction_effects.csv"))

ranges <- late |>
  group_by(source, model, outcome) |>
  summarise(minimum = min(mean), maximum = max(mean), .groups = "drop")
write_csv(ranges, file.path(output_dir, "late_generation_ranges.csv"))

# The paper reports the generation-50-to-100 ranges for the two main models
# together (p. 777), not separate numerical ranges for each model. Keep those
# published estimates on combined rows, rather than assigning them to one model.
table_ranges <- bind_rows(
  ranges |>
    filter(model %in% c("no_selection", "selection")) |>
    group_by(source, outcome) |>
    summarise(model = "main_models", minimum = min(minimum),
              maximum = max(maximum), .groups = "drop"),
  ranges
) |>
  filter(outcome %in% c("individual_r", "partner_r"))
write_csv(table_ranges, file.path(output_dir, "manuscript_table_ranges.csv"))

# Use two decimals, as requested by the report template; avoid negative zero.
format_range <- function(minimum, maximum) {
  lower <- sprintf("%.2f", minimum)
  upper <- sprintf("%.2f", maximum)
  lower[lower == "-0.00"] <- "0.00"
  upper[upper == "-0.00"] <- "0.00"
  paste0("$", sub("^(-?)0", "\\1", lower), "$--$",
         sub("^(-?)0", "\\1", upper), "$")
}
manuscript_table <- table_ranges |>
  mutate(value = format_range(minimum, maximum)) |>
  select(model, outcome, source, value) |>
  pivot_wider(names_from = source, values_from = value) |>
  mutate(
    published = case_when(
      model == "main_models" & outcome == "individual_r" ~ "$.46$--$.95$",
      model == "main_models" & outcome == "partner_r" ~ "$.38$--$.95$",
      TRUE ~ "Not reported"
    ),
    model = factor(model, levels = c("main_models", names(files))),
    outcome = factor(outcome, levels = c("individual_r", "partner_r"))
  ) |>
  arrange(model, outcome) |>
  mutate(
    model_text = recode(as.character(model),
                        main_models = "No-selection-pressure and selection-pressure models combined",
                        no_selection = "No-selection-pressure model",
                        selection = "Selection-pressure model",
                        nonheritable = "Nonheritable-preferences model",
                        lekking = "Lekking model"),
    model_text = if_else(outcome == "partner_r", "", model_text),
    outcome_text = if_else(outcome == "individual_r", "Trait--preference", "Partner traits"),
    row = paste(model_text, outcome_text, published, deposited,
                original_msi, corrected_msi, sep = " & "),
    row = paste0(row, " \\\\", if_else(outcome == "partner_r", "\n\\addlinespace", ""))
  )
dir.create("i4r_report/tables", recursive = TRUE, showWarnings = FALSE)
writeLines(c(
  "% Generated by scripts/review_results.R; caption intentionally pending.",
  "\\small",
  "\\setlength{\\tabcolsep}{4pt}",
  "\\renewcommand{\\arraystretch}{1.15}",
  "\\tagpdfsetup{table/header-rows={1}}",
  "\\begin{tabularx}{\\linewidth}{@{}L{1.1in}L{1.0in}*{4}{>{\\centering\\arraybackslash}X}@{}}",
  "\\toprule",
  paste0("\\textbf{Model} & \\textbf{Correlation} & \\textbf{Published estimates} & ",
         "\\textbf{Reproduced from analysis data} & ",
         "\\textbf{Reproduced from rerun simulations} & ",
         "\\textbf{Reproduced from simulations with coding errors fixed} \\\\"),
  "\\midrule", manuscript_table$row, "\\bottomrule", "\\end{tabularx}"
), "i4r_report/tables/reproduction_results.tex")

population <- data |>
  group_by(source, model) |>
  summarise(minimum = min(population), maximum = max(population),
            mean = mean(population), .groups = "drop")
write_csv(population, file.path(output_dir, "population_summary.csv"))

# ==============================================================================
# Figures: all preference counts and both correlation measures
# ==============================================================================
model_labels <- c(no_selection = "No selection", selection = "Selection",
                  nonheritable = "Nonheritable preferences", lekking = "Lekking")
outcome_labels <- c(individual_r = "Trait-preference correlation",
                    partner_r = "Partner-trait correlation")
source_labels <- c(deposited = "Deposited", original_msi = "Original MSI",
                   corrected_msi = "Corrected MSI")
source_colours <- c(deposited = "grey50", original_msi = "#0072B2",
                    corrected_msi = "#D55E00")
source_lines <- c(deposited = "dotted", original_msi = "dashed", corrected_msi = "solid")

late_plot <- late |>
  filter(outcome %in% names(outcome_labels)) |>
  mutate(model = factor(model, levels = names(model_labels))) |>
  ggplot(aes(num_prefs, mean, colour = source, linetype = source)) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.12, linewidth = 0.3) +
  geom_line(linewidth = 0.6) +
  facet_grid(model ~ outcome,
             labeller = labeller(model = model_labels, outcome = outcome_labels)) +
  scale_colour_manual(values = source_colours, breaks = names(source_labels), labels = source_labels) +
  scale_linetype_manual(values = source_lines, breaks = names(source_labels), labels = source_labels) +
  scale_x_continuous(breaks = c(1, 3, 5, 7, 10)) +
  labs(x = "Number of preferences", y = "Mean correlation, generations 50-100",
       colour = NULL, linetype = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())
ggsave(file.path(output_dir, "late_generation_correlations.pdf"), late_plot, width = 9, height = 10)
ggsave(file.path(output_dir, "late_generation_correlations.png"), late_plot, width = 9, height = 10, dpi = 180)

pdf(file.path(output_dir, "correlation_trajectories.pdf"), width = 11, height = 7)
for (model_name in names(model_labels)) {
  figure <- trajectories |>
    filter(model == model_name, outcome %in% names(outcome_labels)) |>
    ggplot(aes(gen, value, colour = source, linetype = source)) +
    geom_line(linewidth = 0.45) +
    facet_grid(outcome ~ num_prefs,
               labeller = labeller(outcome = outcome_labels, num_prefs = label_value)) +
    scale_colour_manual(values = source_colours, breaks = names(source_labels), labels = source_labels) +
    scale_linetype_manual(values = source_lines, breaks = names(source_labels), labels = source_labels) +
    scale_x_continuous(breaks = c(1, 50, 100)) +
    labs(x = "Generation", y = paste(model_labels[[model_name]], "correlation"),
         colour = NULL, linetype = NULL) +
    theme_bw(base_size = 9) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank())
  print(figure)
}
dev.off()

# ==============================================================================
# Manuscript figures from the original and corrected MSI runs
# ==============================================================================
figure_dir <- "i4r_report/figures"
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
manuscript_figures <- tribble(
  ~figure,                  ~source,         ~model,          ~outcome,
  "reproduction_figure_1",  "original_msi",  "no_selection",  "both",
  "reproduction_figure_2",  "original_msi",  "selection",     "both",
  "reproduction_figure_S1", "original_msi",  "nonheritable",  "individual_r",
  "reproduction_figure_S2", "original_msi",  "nonheritable",  "partner_r",
  "reproduction_figure_S3", "original_msi",  "lekking",       "individual_r",
  "reproduction_figure_S4", "original_msi",  "lekking",       "partner_r",
  "corrected_selection",    "corrected_msi", "selection",     "both",
  "corrected_lekking",      "corrected_msi", "lekking",       "both"
)
for (i in seq_len(nrow(manuscript_figures))) {
  model_name <- manuscript_figures$model[i]
  metrics <- if (manuscript_figures$outcome[i] == "both") {
    names(outcome_labels)
  } else {
    manuscript_figures$outcome[i]
  }
  # Match the original axes: a unit-wide range centred at zero for the
  # nonheritable model, and 0-1 for the other models. Zoom without dropping data.
  limits <- if (model_name == "nonheritable") c(-0.5, 0.5) else c(0, 1)
  figure <- trajectories |>
    filter(source == manuscript_figures$source[i], model == model_name, outcome %in% metrics) |>
    ggplot(aes(gen, value, colour = factor(num_prefs), group = num_prefs)) +
    geom_line(linewidth = 0.55) +
    scale_colour_manual(values = gray(seq(0.08, 0.75, length.out = 10))) +
    scale_x_continuous(breaks = seq(0, 100, 20), expand = expansion(mult = c(0, 0.02))) +
    scale_y_continuous(breaks = seq(limits[1], limits[2], 0.25)) +
    coord_cartesian(xlim = c(0, 100), ylim = limits) +
    labs(x = "Generation", y = if (length(metrics) == 2) "Correlation" else outcome_labels[[metrics]],
         colour = "Number of preferences") +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE)) +
    theme_classic(base_size = 12) +
    theme(legend.position = "bottom", legend.title = element_text(size = 10),
          legend.text = element_text(size = 10), legend.key.width = grid::unit(0.32, "in"),
          strip.background = element_blank(), strip.text = element_text(hjust = 0),
          panel.spacing = grid::unit(1, "lines"))
  if (length(metrics) == 2) {
    figure <- figure + facet_wrap(
      vars(outcome), nrow = 1,
      labeller = as_labeller(c(individual_r = "(a) Trait-preference correlation",
                              partner_r = "(b) Partner-trait correlation"))
    )
  }
  ggsave(file.path(figure_dir, paste0(manuscript_figures$figure[i], ".pdf")),
         figure, width = if (length(metrics) == 2) 7 else 5.5, height = 4)
}

writeLines(c(
  "Completed MSI results review",
  paste("Original run:", original_run),
  paste("Corrected run:", corrected_run),
  "All 12 datasets pass the complete 100 x 100 x 10 simulation-grid checks.",
  "The no-selection and nonheritable MSI CSVs are byte-for-byte identical across versions.",
  "Both coding fixes were applied together; their individual effects are not separated.",
  "Late-generation estimates average generations 50-100 within each repetition first.",
  "Intervals are pointwise 95% Monte Carlo intervals across 100 repetitions, not empirical population intervals.",
  "Correction differences pair MSI runs by their starting seed within each preference setting.",
  "Correlations retain the original mated-agent selection, weighting and symmetrization.",
  "Original headline Pearson P-values are not reused as valid inference.",
  "PDF trajectory pages: no selection, selection, nonheritable preferences, lekking.",
  "Trajectory panel columns correspond to preference counts 1-10.",
  "",
  "Headline correlations between the two correlation measures:",
  capture.output(print(headline, width = Inf)),
  "",
  "Late-generation correlation ranges across preference counts:",
  capture.output(print(filter(ranges, outcome %in% names(outcome_labels)), n = Inf)),
  "",
  "Largest absolute correction per model/outcome (selected descriptively):",
  capture.output(print(changes |>
    group_by(model, outcome) |>
    slice_max(abs(difference), n = 1, with_ties = FALSE) |>
    ungroup(), n = Inf, width = Inf))
), file.path(output_dir, "review.txt"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "session_info.txt"))
print(headline, width = Inf)
message("Review outputs: ", output_dir)
