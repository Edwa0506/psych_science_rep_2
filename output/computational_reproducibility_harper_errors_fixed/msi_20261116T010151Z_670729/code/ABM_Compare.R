# Compare corrected simulations with deposited results or an original MSI run.
# Usage: Rscript ABM_Compare.R corrected_data reference_data comparison_output
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(tidyr))
suppressPackageStartupMessages(library(ggplot2))

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
input_dirs <- c(reference = args[2], errors_fixed = args[1])
output_dir <- args[3]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# Load and check complete simulation grids
# ==============================================================================
files <- c(
  no_selection = "Combined_Assortative_Output_N300g0_M.01_diff-rep0.csv",
  selection = "Combined_Assortative_Output_N300g0_M.01_diff-rep1.csv",
  nonheritable = "Combined_Assortative_Output_N300g0_M.01_diff-rep0_0h2.csv",
  lekking = "Combined_Assortative_Output_N300g0_M.01_diff-rep1_lek.csv"
)
data <- list()
for (source in names(input_dirs)) {
  for (model in names(files)) {
    raw <- read.csv(file.path(input_dirs[[source]], files[[model]]), row.names = 1)
    stopifnot(
      nrow(raw) == 100000L,
      all(raw$num_prefs %in% 1:10), all(raw$gen %in% 1:100),
      length(unique(raw$sim)) == 100L,
      anyDuplicated(raw[c("sim", "gen", "num_prefs")]) == 0L,
      all(is.finite(raw$genetic_tp_mean_corr)), all(is.finite(raw$assort_mean_corr)),
      all(is.finite(raw$N)), all(raw$N > 0)
    )
    data[[paste(source, model)]] <- raw |>
      transmute(
        source = source, model = model, sim, gen, num_prefs,
        individual_r = genetic_tp_mean_corr, partner_r = assort_mean_corr,
        population = N,
        mean_trait = rowMeans(pick(all_of(paste0("trait", 1:10)))),
        mean_preference = rowMeans(pick(all_of(paste0("traitpref", 1:10))))
      )
  }
}
data <- bind_rows(data)
rm(raw)

# ==============================================================================
# Headline correlations and late-generation effects
# ==============================================================================
# Preserve the original pooled correlation for comparison. Do not treat its
# 100,000 dependent generation rows as independent observations for inference.
headline <- data |>
  group_by(source, model) |>
  summarise(r = cor(individual_r, partner_r), rows = n(), .groups = "drop")
write.csv(headline, file.path(output_dir, "headline_correlations.csv"), row.names = FALSE)

outcomes <- c("individual_r", "partner_r", "population", "mean_trait", "mean_preference")

# Average within each repetition first. Monte Carlo SEs use the 100 independent
# repetitions, rather than counting the 51 generations as independent draws.
late_runs <- data |>
  filter(gen >= 50) |>
  group_by(source, model, num_prefs, sim) |>
  summarise(across(all_of(outcomes), mean), .groups = "drop") |>
  pivot_longer(all_of(outcomes), names_to = "outcome", values_to = "value")
late <- late_runs |>
  group_by(source, model, num_prefs, outcome) |>
  summarise(mean = mean(value), mcse = sd(value) / sqrt(n()),
            repetitions = n(), .groups = "drop")
changes <- late |>
  select(source, model, num_prefs, outcome, mean) |>
  pivot_wider(names_from = source, values_from = mean) |>
  mutate(difference = errors_fixed - reference)
write.csv(late_runs, file.path(output_dir, "late_generation_runs.csv"), row.names = FALSE)
write.csv(late, file.path(output_dir, "late_generation_summary.csv"), row.names = FALSE)
write.csv(changes, file.path(output_dir, "late_generation_changes.csv"), row.names = FALSE)

population <- data |>
  group_by(source, model, num_prefs) |>
  summarise(minimum = min(population), maximum = max(population),
            mean = mean(population), .groups = "drop")
write.csv(population, file.path(output_dir, "population_summary.csv"), row.names = FALSE)

# ==============================================================================
# Overlay all ten preference settings for each model
# ==============================================================================
trajectories <- data |>
  group_by(source, model, num_prefs, gen) |>
  summarise(across(all_of(outcomes), mean), .groups = "drop") |>
  pivot_longer(all_of(outcomes), names_to = "outcome", values_to = "value")
write.csv(trajectories, file.path(output_dir, "mean_trajectories.csv"), row.names = FALSE)

axis_labels <- c(
  individual_r = "Trait-preference correlation", partner_r = "Partner-trait correlation",
  population = "Population size", mean_trait = "Mean trait value",
  mean_preference = "Mean preference value"
)
for (model_name in names(files)) {
  pdf(file.path(output_dir, paste0(model_name, "_comparison.pdf")), width = 10, height = 7)
  for (metric in outcomes) {
    figure <- trajectories |>
      filter(model == model_name, outcome == metric) |>
      ggplot(aes(gen, value, colour = source, linetype = source)) +
      geom_line(linewidth = 0.45) +
      facet_wrap(vars(num_prefs), ncol = 5, labeller = label_both) +
      scale_colour_manual(values = c(reference = "grey40", errors_fixed = "#0072B2"),
                          breaks = c("reference", "errors_fixed"),
                          labels = c("Reference", "Errors fixed")) +
      scale_linetype_manual(values = c(reference = "dashed", errors_fixed = "solid"),
                            breaks = c("reference", "errors_fixed"),
                            labels = c("Reference", "Errors fixed")) +
      labs(x = "Generation", y = axis_labels[[metric]], colour = NULL, linetype = NULL) +
      theme_bw(base_size = 11) +
      theme(legend.position = "bottom", panel.grid.minor = element_blank())
    print(figure)
  }
  dev.off()
}

writeLines(c(
  "Harper original versus errors-fixed comparison",
  paste("Reference data:", normalizePath(input_dirs[["reference"]])),
  paste("Corrected data:", normalizePath(input_dirs[["errors_fixed"]])),
  "Differences are corrected minus reference. Both coding fixes are applied together.",
  "The headline correlations retain the authors' pooling across settings and generations.",
  "Late-generation averages cover generations 50-100 inclusive.",
  "MCSEs use independent simulation repetitions after averaging within each trajectory.",
  "Trait and preference means average all ten traits/preferences; these are not within-population variances.",
  "Comparisons with deposited results include stochastic variation from different simulation seeds.",
  "Even with matching starting seeds, corrected and original trajectories can diverge after births or ties differ.",
  "A difference in rounded headline correlations alone does not establish a substantive effect.",
  "",
  capture.output(print(headline)),
  "",
  "Largest absolute late-generation difference across preference counts:",
  capture.output(print(changes |>
    group_by(model, outcome) |>
    summarise(max_abs_difference = max(abs(difference)), .groups = "drop"), n = 20))
), file.path(output_dir, "report.txt"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "session_info.txt"))
