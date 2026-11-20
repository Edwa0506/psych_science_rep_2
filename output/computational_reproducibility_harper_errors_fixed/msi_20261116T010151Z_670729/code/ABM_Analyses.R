#### GUIDE####

# Analysis: graphing correlation results
# Graphs genetic correlations and assortative correlations over generations
# Automatically adjusts Y axis and legend for negative correlations

# Analysis: correlation analysis
# Runs correlation between genetic correlations and assortative correlations

#### PACKAGES ####

library(dplyr) #data manipulaion
library(ggplot2) #plotting results
library(colorspace)
library(here) #for relative paths
here::i_am("scripts/harper_code_errors_fixed/ABM_Analyses.R")

# Reproduction: the shell runner supplies separate input and output directories.
args <- commandArgs(trailingOnly = TRUE)
input_dir <- if (length(args) >= 1) args[1] else here("output", "computational_reproducibility_harper_errors_fixed", "latest", "regenerated_data")
output_dir <- if (length(args) >= 2) args[2] else here("output", "computational_reproducibility_harper_errors_fixed", "latest", "regenerated_analysis")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(15112026)

#### PREPARING DATA FILES ####

output_files <- data.frame(files = 
                             c("Combined_Assortative_Output_N300g0_M.01_diff-rep0.csv", 
                               "Combined_Assortative_Output_N300g0_M.01_diff-rep1.csv", 
                               "Combined_Assortative_Output_N300g0_M.01_diff-rep0_0h2.csv", 
                               "Combined_Assortative_Output_N300g0_M.01_diff-rep1_lek.csv"),
                           correlations = c("no selection model (main results)",
                                      "selection model (main results)",
                                      "no heritability model (main results & supp results)",
                                      "lekking model (supp results)"),
                           figures = I(list(c("no selection model (Fig 1a)","no selection model (Fig 1b)"),
                                       c("selection model (Fig 2a)" ,"selection model (Fig 2b)"),
                                       c("no heritability model (Fig S1)", "no heritability model (FigS2)"),
                                       c("lekking model (FigS3)", "lekking model (FigS4)")))
)

  
#### ANALYSIS: GRAPHING CORRELATION RESULTS ####

# Reproduction: save all eight original plots in their original order.
pdf(file.path(output_dir, "figures.pdf"), width = 8, height = 6)
  
for(i in 1:4){
  
  # Read data file
  combined_data <- read.csv(file.path(input_dir, output_files$files[i]), row.names = 1)
  
  model_sim_gen <- combined_data
  #Extract means, and min/max for ranges, from each gen across all sims
  model_gen <- model_sim_gen %>%
    group_by(gen, num_prefs) %>%
    summarise(
  
      # Calculate mean, min, and max for columns starting with "trait"
      across(starts_with("trait"),
             list(mean = ~mean(., na.rm = TRUE),
                  min = ~min(., na.rm = TRUE),
                  max = ~max(., na.rm = TRUE)),
             .names = "{.fn}_{.col}"),
  
      # Calculate mean, min, and max for columns starting with "traitpref"
      across(starts_with("traitpref"),
             list(mean = ~mean(., na.rm = TRUE),
                  min = ~min(., na.rm = TRUE),
                  max = ~max(., na.rm = TRUE)),
             .names = "{.fn}_{.col}"),
  
      # Calculate mean, min, and max for "pair_mean_corr"
      pair_mean_corr_mean = mean(pair_mean_corr, na.rm = TRUE),
      pair_mean_corr_min = min(pair_mean_corr, na.rm = TRUE),
      pair_mean_corr_max = max(pair_mean_corr, na.rm = TRUE),
  
      #Calculate mean, min, and max for genetic correlations
      genetic_tp_mean_corr_mean = mean(genetic_tp_mean_corr, na.rm = TRUE),
      genetic_tp_mean_corr_min = min(genetic_tp_mean_corr, na.rm = TRUE),
      genetic_tp_mean_corr_max = max(genetic_tp_mean_corr, na.rm = TRUE),
      
      #Calculate mean, min, and max for pair trait assortative correlations
      assort_mean_corr_mean = mean(assort_mean_corr, na.rm = TRUE),
      assort_mean_corr_min = min(assort_mean_corr, na.rm = TRUE),
      assort_mean_corr_max = max(assort_mean_corr, na.rm = TRUE)
    )
  
  # Create a perceptually uniform gradient from black to light gray
  colours <- sequential_hcl(10, h = 260, c = c(0, 0), l = c(0, 92), power = 1.5)
  
  # Create the dataframe for the different correlation graph titles/data
  correlations <- data.frame(
    plot_name = c(paste0("Preferences and own traits\n", output_files$figures[[i]][1]),
                  paste0("Assortative\n", output_files$figures[[i]][2])),
    plot_data = c("genetic_tp_mean_corr_mean",
                  "assort_mean_corr_mean")
  )
  
  for(correlation_type in 1:nrow(correlations)){
  
    plot_name <- correlations$plot_name[correlation_type]
    plot_data <- correlations$plot_data[correlation_type]
  
    #Changing the y axis and labels for graphs with neg correlations
    if(mean(model_gen$assort_mean_corr_mean) < 0){
      lower_y <- -0.5
      upper_y <- 0.5
      legend_y <- seq(from = -0.41, to = -0.5, by = -0.01)
    }else{
      lower_y <- 0
      upper_y <- 1
      legend_y <- seq(from = 0.10, to = 0.01, by = -0.01)
    }
    
    # Start your ggplot2 object
    p <- ggplot(data = model_gen, aes(x = gen)) +
      ggtitle("") +
      ylim(lower_y, upper_y) +
      scale_x_continuous(expand = c(0, 0), limits = c(0, 105),
                         breaks = seq(0, 100, by = 10)) +
      geom_hline(yintercept = 60, color = "black", linetype = "dotdash") +
      xlab("Generation") + ylab("Correlation estimate") +
      theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
            panel.background = element_blank(), axis.line = element_line(colour = "black"),
            plot.title = element_text(hjust = 0.5)) +
      ggtitle(plot_name)
  
    # Custom legend
    p <- p +
      
      # Gradient bar showing colour scale
      annotate("segment", x = 65, xend = 70, y = legend_y[1], yend = legend_y[1], colour = colours[1], size = 2) +
      annotate("segment", x = 65, xend = 70, y = legend_y[2], yend = legend_y[2], colour = colours[2], size = 2) +
      annotate("segment", x = 65, xend = 70, y = legend_y[3], yend = legend_y[3], colour = colours[3], size = 2) +
      annotate("segment", x = 65, xend = 70, y = legend_y[4], yend = legend_y[4], colour = colours[4], size = 2) +
      annotate("segment", x = 65, xend = 70, y = legend_y[5], yend = legend_y[5], colour = colours[5], size = 2) +
      annotate("segment", x = 65, xend = 70, y = legend_y[6], yend = legend_y[6], colour = colours[6], size = 2) +
      annotate("segment", x = 65, xend = 70, y = legend_y[7], yend = legend_y[7], colour = colours[7], size = 2) +
      annotate("segment", x = 65, xend = 70, y = legend_y[8], yend = legend_y[8], colour = colours[8], size = 2) +
      annotate("segment", x = 65, xend = 70, y = legend_y[9], yend = legend_y[9], colour = colours[9], size = 2) +
      annotate("segment", x = 65, xend = 70, y = legend_y[10], yend = legend_y[10], colour = colours[10], size = 2) +
      # Text for "One preference" at the top and "Ten preferences" at the bottom of the gradient
      annotate("text", x = 73, y = legend_y[1], label = "One preference", hjust = 0, color = "black", size = 3) +
      annotate("text", x = 73, y = legend_y[10], label = "Ten preferences", hjust = 0, color = "black", size = 3)
  
  
    #Looping through num_prefs backwards (so 1 pref model is on top)
    for(i in seq(from = 10, to = 1, by = -1)) {
    #for(i in 1:1){
  
      #Set the colour
      colour <- colours[i]
  
      # Filter into current num_prefs
      model_gen_pref <- model_gen[model_gen$num_prefs == i, ]
  
      # Add mean line for trait and pref
      p <- p + geom_line(data = model_gen_pref, aes(x = gen, y = .data[[plot_data]], group = 1), color = colour, size = 0.7, linetype = "solid")
    }
  
    # Print the plot
    print(p)
  
  }
  
}

dev.off()

#### ANALYSIS: CORRELATION ANALYSES ####

# Reproduction: retain the full test output that was previously printed interactively.
sink(file.path(output_dir, "correlations.txt"), split = TRUE)
  
for(i in 1:4){
    
  # Read data file
  combined_data <- read.csv(file.path(input_dir, output_files$files[i]), row.names = 1)
    
    # Correlation between genetic and partner correlations
    correlation_correlation <- cor.test(combined_data$genetic_tp_mean_corr, combined_data$assort_mean_corr)
    print(output_files$correlations[i])
    print(correlation_correlation)
  }

sink()
