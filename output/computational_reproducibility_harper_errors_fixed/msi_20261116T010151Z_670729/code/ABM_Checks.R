# Targeted regression checks; no full simulation sweep is launched.
# Run from the project root, or pass corrected and original script directories.
args <- commandArgs(trailingOnly = TRUE)
corrected_dir <- if (length(args) >= 1) args[1] else "scripts/harper_code_errors_fixed"
original_dir <- if (length(args) >= 2) args[2] else "scripts/harper_code_minor_edits"

load_model <- function(directory, model) {
  lines <- readLines(file.path(directory, paste0("ABM_Assortative_", model, ".R")), warn = FALSE)
  last <- grep("^#### RUNNING SIMULATIONS", lines) - 1L
  env <- new.env(parent = globalenv())
  suppressPackageStartupMessages(eval(parse(text = lines[seq_len(last)]), env))
  env$N <- 40
  env$num_traits <- 1
  env$num_preferences <- 1
  env$num_loci <- 2
  env
}

setClass("locus", slots = c(allele1 = "numeric", allele2 = "numeric"))
setClass("agent", slots = c(
  ID = "numeric", gen = "numeric", parent1ID = "numeric", parent2ID = "numeric",
  sex = "numeric", status = "numeric", locus_slots = "list",
  trait_slots = "list", traitpref_slots = "list"
))

# ==============================================================================
# Exercise the actual reproduction loops with zero and positive family sizes
# ==============================================================================
for (model in c("selection", "lekking")) {
  for (version in c("original", "corrected")) {
    directory <- if (version == "original") original_dir else corrected_dir
    env <- load_model(directory, model)
    env$original_reproduce <- env$reproduce_agents_mut
    env$births <- 0L
    env$pair_count <- 0L
    env$assigned_children <- 0L
    env$offspring_determination <- eval(quote(function(exclusive_pairs, agent_list, selection_df) {
      pair_count <<- nrow(exclusive_pairs)
      exclusive_pairs$num_children <- assigned_children
      exclusive_pairs
    }), env)
    env$reproduce_agents_mut <- eval(quote(function(...) {
      births <<- births + 1L
      original_reproduce(...)
    }), env)
    for (children in 0:2) {
      env$births <- 0L
      env$assigned_children <- children
      set.seed(15112026)
      invisible(suppressWarnings(env$MC_model(
        sim = 1, N = 40, gens = 1, group_size = 0, mutation_rate = 0.01,
        num_loci_each = 1, num_traits = 1, num_loci = 2, num_preferences = 1,
        perception_precision = 0, selection_df = data.frame(trait1 = 60), diff_repro = 1
      )))
      expected <- if (version == "original" && children == 0L) 2L else children
      stopifnot(length(env$pair_count) == 1L, env$pair_count > 0L,
                env$births == expected * env$pair_count)
    }
  }
  cat("PASS:", model, "zero children produce zero births after correction; positive counts are unchanged.\n")
}

# ==============================================================================
# Fitness ties preserve the sampled counts; untied allocations preserve RNG state
# ==============================================================================
agents <- lapply(seq_len(8), function(i) {
  new("agent", ID = as.numeric(i), gen = 1, sex = i %% 2, status = 0,
      parent1ID = 0, parent2ID = 0, locus_slots = list(),
      trait_slots = list(trait1 = c(40, 40, 50, 60)[ceiling(i / 2)]),
      traitpref_slots = list(traitpref1 = 40))
})
names(agents) <- paste0("agent", seq_len(8))
pairs <- data.frame(male = paste0("agent", c(1, 3, 5, 7)),
                    female = paste0("agent", c(2, 4, 6, 8)))
for (model in c("no-selection", "selection", "lekking")) {
  original <- load_model(original_dir, model)
  corrected <- load_model(corrected_dir, model)
  original$rpois <- corrected$rpois <- function(n, lambda) c(0L, 1L, 3L, 5L)
  tied <- corrected$offspring_determination(pairs, agents, data.frame(trait1 = 60))
  stopifnot(identical(sort(tied$num_children), c(0L, 1L, 3L, 5L)),
            identical(sort(tied$num_children[1:2]), c(0L, 1L)),
            identical(tied$num_children[3:4], c(3L, 5L)))
  rm("rpois", envir = original)
  rm("rpois", envir = corrected)

  untied_agents <- agents
  untied_agents$agent3@trait_slots$trait1 <- 45
  untied_agents$agent4@trait_slots$trait1 <- 45
  set.seed(15112026)
  before <- original$offspring_determination(pairs, untied_agents, data.frame(trait1 = 60))
  before_seed <- .Random.seed
  set.seed(15112026)
  after <- corrected$offspring_determination(pairs, untied_agents, data.frame(trait1 = 60))
  stopifnot(identical(before, after), identical(before_seed, .Random.seed))
  cat("PASS:", model, "fitness ties preserve every draw; untied results and RNG state match.\n")
}

# ==============================================================================
# Small complete trajectories: unchanged controls and reproducible corrected runs
# ==============================================================================
for (model in c("no-selection", "non-heritable-preferences", "selection", "lekking")) {
  results <- list()
  for (version in c("original", "corrected", "corrected_repeat")) {
    directory <- if (version == "original") original_dir else corrected_dir
    env <- load_model(directory, model)
    env$num_loci <- 8
    model_args <- list(
      sim = 1, N = 40, gens = 3, group_size = 0, mutation_rate = 0.01,
      num_loci_each = 4, num_traits = 1, num_loci = 8, num_preferences = 1,
      perception_precision = 0, selection_df = data.frame(trait1 = 60)
    )
    if (model != "non-heritable-preferences") {
      model_args$diff_repro <- as.integer(model %in% c("selection", "lekking"))
    }
    set.seed(15112026)
    results[[version]] <- suppressWarnings(do.call(env$MC_model, model_args))
  }
  stopifnot(identical(results$corrected, results$corrected_repeat),
            identical(results$corrected$gen, as.numeric(1:3)), all(results$corrected$N > 0))
  if (model %in% c("no-selection", "non-heritable-preferences")) {
    stopifnot(identical(results$original, results$corrected))
    cat("PASS:", model, "control trajectory is identical before and after correction.\n")
  } else {
    cat("PASS:", model, "corrected trajectory completes and is reproducible.\n")
  }
}
cat("All correction checks passed.\n")
