#### README GUIDE ####

# Happy to help if you're interested in running different parameters etc
# Just email me at (corresponding author found on main document)

# The "functions" sections holds the bulk of the code
# The "establishing the model" section links all the functions together into a model loop
# The "running simulations" section is where you input parameters and run the model
  # there is a stop function at the end so you can run the remaining code manually
# The "combining results" compiles all simulation data (or loads full dataset as provided)
# The "analyses" sections graph and analyse the data

# Unused features (currently turned off):
# perception precision (i.e. genetically determined error in perceiving agent traits)
# reproductive groups (i.e. split agents into smaller random groups when choosing partners)

#### PACKAGES ####

library(dplyr) #data manipulaion
library(tidyr) #data manipulation
library(truncnorm) #truncated normal distribution
library(ggplot2) #plotting results
library(colorspace)
library(iterators) #HPC batch
library(parallel) #parallelization
library(foreach)
library(doParallel)

#Comment out if using cloud computing to run model- HPC didn't like some of these
# library(effectsize) #moderated regression analysis
# library(flextable)
# library(interactions)
# library(sandwich)
# library(rempsyc)
# library(officer) #save tables to word doc

#need to set this before running code to establish functions
perception_precision <- 0 #0 = none, 1 = agents have perception error genes

#### FUNCTION: CREATE NEW AGENT OBJECT ####
#allows loci and traits to be passed in as lists

if(perception_precision == 1){
  create_agent <- function(ID,
                           gen,
                           parent1ID,
                           parent2ID,
                           sex,
                           status,
                           locus_values,
                           trait_values,
                           traitpref_values,
                           traitpp_values) {
    # generate locus slots as a list
    locus_slots <- lapply(locus_values, function(x) x)
    # generate trait slots as a list
    trait_slots <- lapply(trait_values, function(x) x)
    # generate trait preference slots as a list
    traitpref_slots <- lapply(traitpref_values, function(x) x)
    # generate trait perception precision slots as a list
    traitpp_slots <- lapply(traitpp_values, function(x) x)
    # create new agent object
    new("agent",
        ID = ID,
        gen = gen,
        parent1ID = parent1ID,
        parent2ID = parent2ID,
        sex = sex,
        status = status,
        locus_slots = locus_slots,
        trait_slots = trait_slots,
        traitpref_slots = traitpref_slots,
        traitpp_slots = traitpp_slots
    )
  }
}

if(perception_precision == 0){
  create_agent <- function(ID,
                           gen,
                           parent1ID,
                           parent2ID,
                           sex,
                           status,
                           locus_values,
                           trait_values,
                           traitpref_values) {
    # generate locus slots as a list
    locus_slots <- lapply(locus_values, function(x) x)
    # generate trait slots as a list
    trait_slots <- lapply(trait_values, function(x) x)
    # generate trait preference slots as a list
    traitpref_slots <- lapply(traitpref_values, function(x) x)
    # create new agent object
    new("agent",
        ID = ID,
        gen = gen,
        parent1ID = parent1ID,
        parent2ID = parent2ID,
        sex = sex,
        status = status,
        locus_slots = locus_slots,
        trait_slots = trait_slots,
        traitpref_slots = traitpref_slots
    )
  }
}

#### FUNCTION: CREATE REPRODUCTIVE GROUPS ####
create_repro_groups <- function(agents, group_size) {

  # Calculate half of the group size for each sex
  half_group_size <- group_size / 2

  # Separate agents by sex and shuffle for randomness
  males <- sample(agents[sapply(agents, function(x) x@sex == 0)])
  females <- sample(agents[sapply(agents, function(x) x@sex == 1)])

  # Calculate the number of complete groups that can be formed for each gender
  min_complete_groups <- min(length(males), length(females)) %/% half_group_size

  # Allocate agents to groups
  groups <- list()
  for (group in 1:min_complete_groups) {
    start_idx <- (group - 1) * half_group_size + 1
    end_idx <- start_idx + half_group_size - 1
    groups[[paste("repro_group", group, sep = "_")]] <- c(
      males[start_idx:end_idx],
      females[start_idx:end_idx]
    )
  }

  return(groups)
}

#### FUNCTION: DETERMINE INTEREST SCORES - EUCLIDEAN DISTANCE ####
euclidean_interest <- function(agent_list){
  # Get list of female and male agent names
  female_names <- names(agent_list[sapply(agent_list, function(x) x@sex == 1)])
  male_names <- names(agent_list[sapply(agent_list, function(x) x@sex == 0)])
  # Create male_interest and female_interest dataframes
  male_interest <- data.frame(matrix(NA,
                                     nrow=length(female_names),
                                     ncol=length(male_names),
                                     #set row and column names as agent names
                                     dimnames=list(female_names, male_names)
  )
  )
  female_interest <- male_interest #duplicate for female_interest df
  # Now fill the dataframes with euclidean distance interest scores
  for(male in male_names){
    #grab male parents and gen
    male_parent1ID <- agent_list[[male]]@parent1ID #for checking incest later
    male_parent2ID <- agent_list[[male]]@parent2ID
    male_gen <- agent_list[[male]]@gen
    #grab male trait values
    male_traits <- vector()
    for(trait in 1:num_preferences){
      trait_name <- paste0("trait", trait)
      male_traits[[trait_name]] <- agent_list[[male]]@trait_slots[[trait_name]]
    }
    #grab male preference values
    male_traitprefs <- vector()
    for(traitpref in 1:num_preferences){
      traitpref_name <- paste0("traitpref", traitpref)
      male_traitprefs[[traitpref_name]] <- agent_list[[male]]@traitpref_slots[[traitpref_name]]
    }
    for(female in female_names){ #now we're looping through each male/female combo
      #grab same female info
      female_parent1ID <- agent_list[[female]]@parent1ID
      female_parent2ID <- agent_list[[female]]@parent2ID
      female_traits <- vector()
      for(trait in 1:num_preferences){
        trait_name <- paste0("trait", trait)
        female_traits[[trait_name]] <-
          agent_list[[female]]@trait_slots[[trait_name]]
      }
      female_traitprefs <- vector()
      for(traitpref in 1:num_preferences){
        traitpref_name <- paste0("traitpref", traitpref)
        female_traitprefs[[traitpref_name]] <-
          agent_list[[female]]@traitpref_slots[[traitpref_name]]
      }

      #Calculate Eucliden distance scores
      #identify cell in female_interest and fill it with euclidean distance
      female_interest[female, male] <-
        (sqrt(sum((female_traitprefs - male_traits)^2)))
      #identify cell in male_interest and fill it with euclidean distance
      male_interest[female, male] <-
        (sqrt(sum((male_traitprefs - female_traits)^2)))

      #Incest prevention
      if(male_gen != 1){ #for every generation except the first
        #If male and female share either parent, set both agent interest to NA
        if (male_parent1ID %in% c(female_parent1ID, female_parent2ID) |
            male_parent2ID %in% c(female_parent1ID, female_parent2ID)) {
          female_interest[female, male] <- NA
          male_interest[female, male] <- NA
        }
      }
    }
  }

  #Transform so that high scores = low scores, and vice versa by y = min(x) + max(x) - x
  male_interest <- male_interest %>%
    mutate_all(~ ifelse(is.na(.), NA, min(., na.rm = TRUE) + max(., na.rm = TRUE) - .))

  female_interest<- as.data.frame(t((as.data.frame(t(female_interest)) %>%
    mutate_all(~ ifelse(is.na(.), NA, min(., na.rm = TRUE) + max(., na.rm = TRUE) - .)))))

  return(list(male_interest = male_interest, female_interest = female_interest))
}

#### FUNCTION: DETERMINE PARTNERS - RESOURCE ALLOCATION MODEL ####
RAM_partners <- function(agent_list, male_interest, female_interest) {

  #Convert all interest data frames to matrices
  male_interest <- as.matrix(male_interest)
  female_interest <- as.matrix(female_interest)

  #Convert interest scores into proportional resource scores
  col_sums <- colSums(male_interest, na.rm = TRUE)
  male_interest <- sweep(male_interest, 2, col_sums, "/")
  row_sums <- rowSums(female_interest, na.rm = TRUE)
  female_interest <- t(sweep(t(female_interest), 2, row_sums, "/"))

  #create a mutual interest dataframe (copy male_interest and set to NA)
  mutual_interest <- male_interest
  mutual_interest[] <- NA

  #Loop through resource allocation model
  for(round in 1:20){

    #fill mutual intererst dataframe
    mutual_interest <- male_interest * female_interest

    #Convert interest scores into proportional scores
    col_sums <- colSums(mutual_interest, na.rm = TRUE)
    male_interest <- sweep(mutual_interest, 2, col_sums, "/")
    row_sums <- rowSums(mutual_interest, na.rm = TRUE)
    female_interest <- t(sweep(t(mutual_interest), 2, row_sums, "/"))

  }

  #Back to dataframe
  male_interest <- as.data.frame(male_interest)
  female_interest <- as.data.frame(female_interest)

  #Now gather exclusive pairs from the iterated interest values
  #Find the maximum value for each column i.e. 2 (male) and row i.e. 1 (female)
  max_male <- apply(male_interest, 2, max, na.rm = T)
  max_female <- apply(female_interest, 1, max, na.rm = T)

  #Create dataframe for exclusive pairs
  exclusive_pairs <- data.frame(male = character(), female = character(),
                                stringsAsFactors = FALSE
  )

  #grab male/female lists
  female_names <- names(agent_list[sapply(agent_list, function(x) x@sex == 1)])
  male_names <- names(agent_list[sapply(agent_list, function(x) x@sex == 0)])

  #Loop through males/females and find pairs where both are in the max lists
  for (f in female_names) {
    for (m in male_names) {
      if (!is.na(male_interest[f,m]) && male_interest[f,m] == max_male[m] &&
          !is.na(female_interest[f,m]) && female_interest[f,m] == max_female[f]) {
        #add them to the exclusive pairs list if they are eachother's max
        exclusive_pairs <- rbind(exclusive_pairs, data.frame(male = m,
                                                             female = f))
      }
    }
  }

  #Need to remove any duplicates so that agents only have one partner
  #Shuffle the exclusive_pairs dataset by rows to avoid any bias
  exclusive_pairs <-  exclusive_pairs[sample(1:nrow(exclusive_pairs)), ]
  # Remove duplicate rows based on male IDs then female IDs
  exclusive_pairs <- exclusive_pairs[!duplicated(exclusive_pairs$male), ]
  exclusive_pairs <- exclusive_pairs[!duplicated(exclusive_pairs$female), ]

  return(exclusive_pairs)
}

#### FUNCTION: DETERMINE PARTNERS - LEKKING FEMALE CHOICE ####
lekking_partners <- function(agent_list, male_interest, female_interest) {
  
  #Create dataframe for exclusive pairs
  exclusive_pairs <- data.frame(male = character(), female = character(),
                                stringsAsFactors = FALSE
  )
  
  # Find the maximum interest score for each row
  max_scores <- apply(female_interest, 1, function(x) max(x, na.rm = TRUE))
  
  #Extract pairs
  exclusive_pairs <- do.call(rbind, lapply(1:nrow(female_interest), function(i) {
    #Identify columns where the maximum score matches, ignoring NAs
    males <- colnames(female_interest)[which(female_interest[i, ] == max_scores[i])]
    data.frame(female = rownames(female_interest)[i], male = males, stringsAsFactors = FALSE)
  }))
  
  
  #Remove duplicates so that each female only chooses one male
  #Shuffle the exclusive_pairs dataset by rows to avoid any bias
  exclusive_pairs <-  exclusive_pairs[sample(1:nrow(exclusive_pairs)), ]
  #Remove duplicate rows based on female IDs only
  exclusive_pairs <- exclusive_pairs[!duplicated(exclusive_pairs$female), ]
  
  return(exclusive_pairs)
}

#### FUNCTION: DETERMINE NUMBER OF OFFSPRING PER REPRODUCTIVE PAIR ####

offspring_determination <- function(exclusive_pairs, agent_list, selection_df){
  
  #identify selection values as a vector
  ideal_traits <- selection_df[1,] %>% unlist()
  
  for(parent in 1:2){
    #grab fitness scores for each agent
    for(pair in 1:nrow(exclusive_pairs)){
      #grab first parent
      agent <- exclusive_pairs[pair,parent]
      #list agent trait values
      agent_traits <- vector()
      for(trait in 1:num_traits){
        trait_name <- paste0("trait", trait)
        agent_traits[[trait_name]] <- agent_list[[agent]]@trait_slots[[trait_name]]
      }
      new_column <- paste0("fitness_parent", parent)
      #calculate euclidean fitness and add to df
      exclusive_pairs[pair, new_column] <- sqrt(sum((agent_traits - ideal_traits)^2))
    }
  }
  
  #now create an average fitness for the couple
  exclusive_pairs$average_fitness <- rowMeans(
    exclusive_pairs[, c("fitness_parent1", "fitness_parent2")], na.rm = TRUE) 
  
  #determine average number of children to keep initial population consistent
  num_children <- round(N/(nrow(exclusive_pairs)))
  # Preserve every Poisson draw; average tied ranks otherwise duplicate/drop draws.
  offspring_counts <- sort(rpois(nrow(exclusive_pairs), lambda = num_children))
  fitness <- exclusive_pairs$average_fitness
  fitness_rank <- if (anyDuplicated(fitness) > 0L) {
    rank(-fitness, ties.method = "random")
  } else {
    rank(-fitness) # Do not consume extra random numbers when fitness is untied.
  }
  exclusive_pairs$num_children <- offspring_counts[fitness_rank]
  
  return(exclusive_pairs)
}

#### FUNCTION: TWO AGENTS REPRODUCE (+ MUTATION) TO CREATE AN OFFSPRING ####
reproduce_agents_mut <- function(agent_list, agent1, agent2, contribution_df, mutation_rate){

  parent1 <- agent_list[[agent1]] #grab parent/agent1 from the agent list
  parent2 <- agent_list[[agent2]] #grab parent/agent2 from the agent list

  #set the offspring ID and index as next on the list (current max + 1)
  offspring_ID <-  max(sapply(agent_list, function(x) slot(x, "ID"))) + 1
  offspring_index <- length(agent_list) + 1

  #generate locus_values for this agent
  locus_values <- vector("list", 0) #set up list of values
  for(i in 1:num_loci){ #for each locus
    locus <- paste0("locus", i) #set locusX name

  #inherit alleles through independent assortment
  allele1_inherited <- sample(c(parent1@locus_slots[[locus]]@allele1,
                                parent1@locus_slots[[locus]]@allele2),
                              1)
  allele2_inherited <- sample(c(parent2@locus_slots[[locus]]@allele1,
                                parent2@locus_slots[[locus]]@allele2),
                              1)

  # Mutation for allele1
  if(runif(1) <= mutation_rate) {
    allele1_inherited <- ifelse(allele1_inherited == 0, 1, 0)
  }
  # Mutation for allele2
  if(runif(1) <= mutation_rate) {
    allele2_inherited <- ifelse(allele2_inherited == 0, 1, 0)
  }

  # Assign final alleles to locus_values
  locus_values[[locus]] <- new("locus",
                               allele1 = allele1_inherited,
                               allele2 = allele2_inherited
  )
}

  #generate trait_values for this agent
  #use the contribution_df to add up loci into traits
  trait_values <- vector("list", 0) #set up list of values
  for (i in 1:num_traits) { #for each trait
    trait <- paste0("trait", i) #set traitX name
    #get loci contributing to this trait
    loci_contributing <- contribution_df[, paste0(trait, "_contribution")]
    #get locus values for each contributing locus
    contributing_locus_values <- lapply(which(loci_contributing==1),
                                        function(j) { #get locus values
                                          locus_values[[paste0("locus", j)]]
                                        })
    #set trait value as the addition of a1 and a2 of contributing loci
    trait_values[[trait]] <- sum(unlist(lapply(contributing_locus_values,
                                               function(x) x@allele1)),
                                 sum(unlist(lapply(contributing_locus_values,
                                                   function(x) x@allele2))))
  }

  #generate traitpref_values for this agent
  #use the contribution_df to add up loci into traits
  traitpref_values <- vector("list", 0) #set up list of values
  for (i in 1:num_traits) { #for each trait
    traitpref <- paste0("traitpref", i) #set traitX name
    #get loci contributing to this preference
    loci_contributing <- contribution_df[, paste0(traitpref, "_contribution")]
    #get locus values for each contributing locus
    contributing_locus_values <- lapply(which(loci_contributing==1),
                                        function(j) { #get locus values
                                          locus_values[[paste0("locus", j)]]
                                        })
    #set trait pref value as the addition of a1 and a2 of contributing loci
    traitpref_values[[traitpref]] <- sum(unlist(lapply(contributing_locus_values,
                                                       function(x) x@allele1)),
                                         sum(unlist(lapply(contributing_locus_values,
                                                           function(x) x@allele2))))
  }

  if(perception_precision == 1){
    #generate traitpp_values for this agent
    #use the contribution_df to add up loci into traits
    traitpp_values <- vector("list", 0) #set up list of values
    for (i in 1:num_traits) { #for each trait
      traitpp <- paste0("traitpp", i) #set traitX name
      #get loci contributing to this preference
      loci_contributing <- contribution_df[, paste0(traitpp, "_contribution")]
      #get locus values for each contributing locus
      contributing_locus_values <- lapply(which(loci_contributing==1),
                                          function(j) { #get locus values
                                            locus_values[[paste0("locus", j)]]
                                          })
      #set trait pref value as the addition of a1 and a2 of contributing loci
      traitpp_values[[traitpp]] <- sum(unlist(lapply(contributing_locus_values,
                                                     function(x) x@allele1)),
                                       sum(unlist(lapply(contributing_locus_values,
                                                         function(x) x@allele2))))
    }
  }

  if(perception_precision == 1){
    #add a new agent with that ID to the agent list
    agent_list[[offspring_index]] <- create_agent(
      ID = offspring_ID,
      gen = slot(parent1, "gen") + 1, #add 1 to gen of parent
      sex = rbinom(1, 1, 0.5), #randomly decide sex
      status = 0,
      parent1ID = parent1@ID,
      parent2ID = parent2@ID,
      locus_values = locus_values, #feed in locus list
      trait_values = trait_values, #feed in trait list
      traitpref_values = traitpref_values, #feed in trait preference list
      traitpp_values = traitpp_values #feed in trait perception precision list
    )
  }

  if(perception_precision == 0){
    #add a new agent with that ID to the agent list
    agent_list[[offspring_index]] <- create_agent(
      ID = offspring_ID,
      gen = slot(parent1, "gen") + 1, #add 1 to gen of parent
      sex = rbinom(1, 1, 0.5), #randomly decide sex
      status = 0,
      parent1ID = parent1@ID,
      parent2ID = parent2@ID,
      locus_values = locus_values, #feed in locus list
      trait_values = trait_values, #feed in trait list
      traitpref_values = traitpref_values #feed in trait preference list
    )
  }


  names(agent_list)[[offspring_index]] <- paste0("agent", offspring_ID) #set name
  return(agent_list) #return updated list (to save over current list)
}


#### FUNCTION: SAVE ALL DATA FROM LIST OF AGENTS TO DATAFRAME ####

save_agents <- function(agent_list){
  agent_props <- slotNames("agent") #get properties of class "agent"
  all_data <- data.frame(c(1:length(agent_list))) #create empty dataframe

  for(property in agent_props){ #iterate through properties

    # check if the current property is the locus list
    if(property == "locus_slots"){
      for(l in 1:num_loci){
        locus_name <- paste0("locus", l) #set locusX name
        prop_values <- sapply(
          agent_list, #for all agents
          function(x){
            #retrieve current locus values
            #return a vector of that loci's two alleles
            c(x@locus_slots[[locus_name]]@allele1,
              x@locus_slots[[locus_name]]@allele2)
          }
        )
        prop_values <- t(prop_values) #transpose so that rows are agents
        colnames(prop_values) <- c(paste0(locus_name, "allele1"),
                                   paste0(locus_name, "allele2"))
        all_data <- cbind(all_data, prop_values) #add new prop_values to all_data
      }
    }

    # check if the current property is the trait list
    else if(property == "trait_slots") {
      for(t in 1:num_traits){
        trait_name <- paste0("trait", t) #set traitX name
        prop_values <- as.data.frame(sapply(agent_list, #for all agents
                                            function(x) {
                                              #return the trait value
                                              prop_values <- x@trait_slots[[trait_name]]
                                            }))
        colnames(prop_values) <- trait_name
        all_data <- cbind(all_data, prop_values) #add new prop_values to all_data
      }
    }

    # check if the current property is the trait preferences list
    else if(property == "traitpref_slots") {
      for(t in 1:num_traits){
        traitpref_name <- paste0("traitpref", t) #set traitX name
        prop_values <- as.data.frame(sapply(agent_list, #for all agents
                                            function(x) {
                                              #return the pref value
                                              prop_values <- x@traitpref_slots[[traitpref_name]]
                                            }))
        colnames(prop_values) <- traitpref_name
        all_data <- cbind(all_data, prop_values) #add new prop_values to all_data
      }
    }

    # check if the current property is the trait perception precision list
    else if(property == "traitpp_slots") {
      for(t in 1:num_traits){
        traitpp_name <- paste0("traitpp", t) #set traitX name
        prop_values <- as.data.frame(sapply(agent_list, #for all agents
                                            function(x) {
                                              #return the precision value
                                              prop_values <- x@traitpp_slots[[traitpp_name]]
                                            }))
        colnames(prop_values) <- traitpp_name
        all_data <- cbind(all_data, prop_values) #add new prop_values to all_data
      }
    }

    #for all other types of properties just return the singular value
    else{
      prop_values <- as.data.frame(sapply(agent_list,
                                          function(x) eval(parse(text=paste("x@", property)))))
      colnames(prop_values) <- property
      all_data <- cbind(all_data, prop_values) #add new prop_values to all_data
    }
  }
  #Drop the first placeholder column
  all_data <- all_data[, -1]
  return(all_data) #return the data to save as a dataframe
}

#### FUNCTION: COMPUTE AND SAVE TRAIT/PREF CORRELATIONS ####

corr_tests <- function(exclusive_pairs, agent_list, num_preferences){

  # uses save agent function to get dataframe of all agent values
  agent_data <- save_agents(agent_list)

  #change IDs to integers and remove "agent"
  exclusive_pairs$male <- as.integer(gsub("agent", "", exclusive_pairs$male))
  exclusive_pairs$female <- as.integer(gsub("agent", "", exclusive_pairs$female))

  #Join partner data from both male/female perspectives
  focal_male <- exclusive_pairs %>%
    left_join(agent_data, by = c("male" = "ID"), suffix = c("", "_male")) %>%
    left_join(agent_data, by = c("female" = "ID"), suffix = c("", "_partner"))

  focal_female <- exclusive_pairs %>%
    left_join(agent_data, by = c("female" = "ID"), suffix = c("", "_female")) %>%
    left_join(agent_data, by = c("male" = "ID"), suffix = c("", "_partner"))

  #And then rbind to get full set
  combined_pair_data <- rbind(focal_male, focal_female)

  # PAIR CORRELATIONS (TRAIT-PREF)
  # Initialize an empty vector to store correlation results
  pair_correlation_results <- numeric(num_preferences)
  # Loop through each pair of trait and traitpref and calculate correlation
  for (i in 1:num_preferences) {
    trait_partner_column <- paste("trait", i, "_partner", sep = "")
    traitpref_column <- paste("traitpref", i, sep = "")
    pair_correlation_results[i] <- cor(combined_pair_data[[trait_partner_column]],
                                  combined_pair_data[[traitpref_column]],
                                  use = "complete.obs")
  }
  # Average the Correlations
  pair_mean_correlation <- mean(pair_correlation_results, na.rm = TRUE)
  #Convert vector into string for storing individual values in final data file
  pair_correlation_results <- paste(pair_correlation_results, collapse = ", ")
  
  # PAIR ASSORTATIVE CORRELATIONS (TRAIT-TRAIT)
  # Initialize an empty vector to store correlation results
  assort_correlation_results <- numeric(num_preferences)
  # Loop through each pair of trait and trait and calculate correlation
  for (i in 1:num_preferences) {
    trait_partner_column <- paste("trait", i, "_partner", sep = "")
    trait_column <- paste("trait", i, sep = "")
    assort_correlation_results[i] <- cor(combined_pair_data[[trait_partner_column]],
                                       combined_pair_data[[trait_column]],
                                       use = "complete.obs")
  }
  # Average the Correlations
  assort_mean_correlation <- mean(assort_correlation_results, na.rm = TRUE)
  #Convert vector into string for storing individual values in final data file
  assort_correlation_results <- paste(assort_correlation_results, collapse = ", ")

  # INDIVIDUAL CORRELATIONS
  # Initialize an empty vector to store correlation results
  correlation_results <- numeric(num_preferences)
  # Loop through each pair of trait and traitpref and calculate correlation
  for (i in 1:num_preferences) {
    trait_column <- paste("trait", i, sep = "")
    traitpref_column <- paste("traitpref", i, sep = "")
    correlation_results[i] <- cor(combined_pair_data[[trait_column]],
                                       combined_pair_data[[traitpref_column]],
                                       use = "complete.obs")
  }
  # Average the Correlations
  mean_correlation <- mean(correlation_results, na.rm = TRUE)
  #Convert vector into string for storing individual values in final data file
  correlation_results <- paste(correlation_results, collapse = ", ")

  #Compile into final dataframe
  corr_results <- data.frame(
    meancorr_pair = pair_mean_correlation,
    allcorr_pair = pair_correlation_results,
    meancorr_ind = mean_correlation,
    allcorr_ind = correlation_results,
    meancorr_assort = assort_mean_correlation,
    allcorr_assort = assort_correlation_results
  )

  return(corr_results)
}

#### ESTABLISHING THE MODEL ####
MC_model <- function(sim, N, gens, group_size, mutation_rate,
                     num_loci_each, num_traits, num_loci, num_preferences,
                     perception_precision, selection_df, diff_repro){

  #### Generate loci to trait contributions based on model arguments ####

  #Set up a dataframe of which loci contribute to white traits/prefs
  #Depending on specified number of loci per trait/pref
  #Each trait and pref are a column, each loci is a row
  # 1 indicates the loci contributes to the trait/pref, 0 it doesn't
  if(perception_precision == 1){
    contribution_df <- data.frame(locus_ID = 1:num_loci)
    trait_columns <- c("trait", "traitpref", "traitpp")
    loci_start <- 1
    for (i in 1:num_traits) {
      for (j in 1:length(trait_columns)) {
        column_name <- paste0(trait_columns[j], i, "_contribution")
        loci_end <- loci_start + num_loci_each - 1
        loci <- loci_start:loci_end
        contribution_df[, column_name] <- ifelse(contribution_df$locus_ID %in% loci, 1, 0)
        loci_start <- loci_end + 1
      }
    }
  }else{
    contribution_df <- data.frame(locus_ID = 1:num_loci)
    trait_columns <- c("trait", "traitpref")
    loci_start <- 1
    for (i in 1:num_traits) {
      for (j in 1:length(trait_columns)) {
        column_name <- paste0(trait_columns[j], i, "_contribution")
        loci_end <- loci_start + num_loci_each - 1
        loci <- loci_start:loci_end
        contribution_df[, column_name] <- ifelse(contribution_df$locus_ID %in% loci, 1, 0)
        loci_start <- loci_end + 1
      }
    }
  }

  #### Generate N amount of initial agents into a list ####

  agents <- vector("list", N) #set up list of agents
  for(agent_number in 1:N){ #for each new agent
    #generate locus_values for this agent
    locus_values <- vector("list", 0) #set up list of values
    for(i in 1:num_loci){ #for each locus
      locus <- paste0("locus", i) #set locusX name
      locus_values[[locus]] <- new("locus", #create new locus with 0.5 probability 0/1
                                   allele1 = rbinom(1, 1, 0.5),
                                   allele2 = rbinom(1, 1, 0.5))

    }

    #generate trait_values for this agent
    #use the contribution_df to add up loci into traits
    trait_values <- vector("list", 0) #set up list of values
    for (i in 1:num_traits) { #for each trait
      trait <- paste0("trait", i) #set traitX name
      #get loci contributing to this trait
      loci_contributing <- contribution_df[, paste0(trait, "_contribution")]
      #grab values for each contributing locus
      contributing_locus_values <- lapply(which(loci_contributing==1),
                                          function(j) {
                                            locus_values[[paste0("locus", j)]]
                                          })
      #set trait value as the addition of a1 and a2 of contributing loci
      trait_values[[trait]] <- sum(unlist(lapply(contributing_locus_values,
                                                 function(x) x@allele1)),
                                   sum(unlist(lapply(contributing_locus_values,
                                                     function(x) x@allele2))))
    }


    #generate traitpref_values for this agent
    #use the contribution_df to add up loci into traits
    traitpref_values <- vector("list", 0) #set up list of values
    for (i in 1:num_traits) { #for each trait
      traitpref <- paste0("traitpref", i) #set traitX name
      #get loci contributing to this preference
      loci_contributing <- contribution_df[, paste0(traitpref, "_contribution")]
      #grab values for each contributing locus
      contributing_locus_values <- lapply(which(loci_contributing==1),
                                          function(j) {
                                            locus_values[[paste0("locus", j)]]
                                          })
      #set trait pref value as the addition of a1 and a2 of contributing loci
      traitpref_values[[traitpref]] <- sum(unlist(lapply(contributing_locus_values,
                                                         function(x) x@allele1)),
                                           sum(unlist(lapply(contributing_locus_values,
                                                             function(x) x@allele2))))
    }

    if(perception_precision == 1){
      #generate traitpp_values for this agent
      #use the contribution_df to add up loci into traits
      traitpp_values <- vector("list", 0) #set up list of values
      for (i in 1:num_traits) { #for each trait
        traitpp <- paste0("traitpp", i) #set traitX name
        #get loci contributing to this preference
        loci_contributing <- contribution_df[, paste0(traitpp, "_contribution")]
        #grab values for each contributing locus
        contributing_locus_values <- lapply(which(loci_contributing==1),
                                            function(j) {
                                              locus_values[[paste0("locus", j)]]
                                            })
        #set trait pref value as the addition of a1 and a2 of contributing loci
        traitpp_values[[traitpp]] <- sum(unlist(lapply(contributing_locus_values,
                                                           function(x) x@allele1)),
                                             sum(unlist(lapply(contributing_locus_values,
                                                               function(x) x@allele2))))
      }
    }

    if(perception_precision == 1){
      #feed them in to create a new agent
      agents[[agent_number]] <- create_agent(
        ID = agent_number, #set their agent number ID
        gen = 1, #starting at gen 1
        sex = rbinom(1, 1, 0.5), #random sex
        parent1ID = 0, #no parent ID first gen
        parent2ID = 0, #no parent ID first gen
        status = 0, #base status (can reproduce)
        locus_values = locus_values, #feed in locus list
        trait_values = trait_values, #feed in trait list
        traitpref_values = traitpref_values, #feed in trait preference list
        traitpp_values = traitpp_values #feed in trait perception precision list
      )
    }else{
      #feed them in to create a new agent
      agents[[agent_number]] <- create_agent(
        ID = agent_number, #set their agent number ID
        gen = 1, #starting at gen 1
        sex = rbinom(1, 1, 0.5), #random sex
        parent1ID = 0, #no parent ID first gen
        parent2ID = 0, #no parent ID first gen
        status = 0, #base status (can reproduce)
        locus_values = locus_values, #feed in locus list
        trait_values = trait_values, #feed in trait list
        traitpref_values = traitpref_values #feed in trait preference list
      )
    }

    #Set the index name as "agentX"
    names(agents)[agent_number] <- paste0("agent", agent_number)
  }

  #### Run generation loop (main functions happen here) ####
  for(gen in 1:gens){

    #Select current generation who can reproduce (should be all agents)
    agents_genX_repro <- agents[which(sapply(agents, function(x) x@status == 0))]

    #Form groups for partner choice and reproduction
    if(group_size > 0){
    agents_genX_repro_groups <- create_repro_groups(agents_genX_repro, group_size)
    }else{ #if set to 0 then the entire population is one group
      agents_genX_repro_groups <- list(agents_listname = agents_genX_repro)
    }

    for(currentgroup in names(agents_genX_repro_groups)){

      #Pick current group of agents
      agents_currentgroup <- agents_genX_repro_groups[[currentgroup]]

      #Determine interest: Euclidean interest
      if(perception_precision == 1){
        interest <- euclidean_interest_pp(agents_currentgroup, num_loci_each)
      }else{
        interest <- euclidean_interest(agents_currentgroup)
      }
      female_interest <- interest$female_interest
      male_interest <- interest$male_interest

      #Determine partners: Resource Allocation Model
      exclusive_pairs <- RAM_partners(agents_currentgroup,
                                      male_interest, female_interest)
      
      #Determine partners: Lekking female choice
      # exclusive_pairs <- lekking_partners(agents_currentgroup,
      #                                     male_interest, female_interest)

      if(diff_repro == 0){
      #Calculate num_children to keep population N stable
      num_children <- round(N/(length(agents_genX_repro_groups)*(nrow(exclusive_pairs))))
      #Reproduce according to exclusive_pairs
      for(pair in 1:nrow(exclusive_pairs)){
        male_parent <- exclusive_pairs[pair, "male"]
        female_parent <- exclusive_pairs[pair, "female"]
        agents[[male_parent]]@status <- 9 #update parents to status = 9
        agents[[female_parent]]@status <- 9
          for(child in seq_len(num_children)){
            agents <- reproduce_agents_mut(agents, male_parent,
                                       female_parent, contribution_df, mutation_rate)
          }
        }
      }
      
      if(diff_repro == 1){
        #Calculate number of offspring for each pair
        exclusive_pairs <- offspring_determination(exclusive_pairs, 
                                                   agents_genX_repro, 
                                                   selection_df)
        #Reproduce according to exclusive_pairs
        for(pair in 1:nrow(exclusive_pairs)){
          male_parent <- exclusive_pairs[pair, "male"]
          female_parent <- exclusive_pairs[pair, "female"]
          agents[[male_parent]]@status <- 9 #update parents to status = 9
          agents[[female_parent]]@status <- 9
            for(child in seq_len(exclusive_pairs[pair, "num_children"])){ 
              agents <- reproduce_agents_mut(agents, male_parent,
                                             female_parent, contribution_df, mutation_rate)
            }
          }
      }
      
    }

    #### SAVING RESULTS ####

    if(gen == 1){# if gen 1 then create empty dataframe
      agents_df_save <- data.frame()
    }

    #Separate current parent generation for saving
    agents_gen_save <- agents[which(sapply(agents, function(x) x@gen == gen))]
    #Separate reproducing agents for correlation tests
    agents_parents <- agents[which(sapply(agents, function(x) x@status == 9))]
    #Separate next generation for looping
    agents <- agents[which(sapply(agents, function(x) x@gen == gen + 1))]

    #Extract agent data
    agents_df <- save_agents(agents_gen_save)
    #Add sim and population size
    agents_df$sim <- sim
    agents_df$N <- nrow(agents_df)

    #Average by gen, collapse data (comment out if you want individual data)
    agents_df <- agents_df %>%
      group_by(gen) %>%
      summarise(across(starts_with("trait"), ~mean(., na.rm = TRUE)),
                across(starts_with("traitpref"), ~mean(., na.rm = TRUE)),
                across(starts_with("traitpp"), ~mean(., na.rm = TRUE)),
                sim = mean(sim, na.rm = TRUE),
                N = mean(N, na.rm = TRUE)
      )

      #run pair and genetic correlations
      corr_results <- corr_tests(exclusive_pairs, agents_parents, num_preferences)
      #save to results df
      agents_df$pair_mean_corr <- corr_results$meancorr_pair
      agents_df$pair_all_corr <- corr_results$allcorr_pair
      agents_df$genetic_tp_mean_corr <- corr_results$meancorr_ind
      agents_df$genetic_tp_all_corr <- corr_results$allcorr_ind
      agents_df$assort_mean_corr <- corr_results$meancorr_assort
      agents_df$assort_all_corr <- corr_results$allcorr_assort

    #Add to overall save file
    agents_df_save <- rbind(agents_df_save, agents_df)

    #Update progress on console
    if(gen %% 10 == 0){
    print(paste("Sim", sim, "generation", gen, "prefs", num_preferences, "complete"))
    }

  }
  return(agents_df_save)
}

#### RUNNING SIMULATIONS ####

# Reproduction: no argument runs all settings; 1:10 selects one; "combine" merges files.
args <- commandArgs(trailingOnly = TRUE)
preferences <- if (length(args) == 0) 1:10 else if (args[1] == "combine") integer(0) else as.integer(args[1])
stopifnot(all(preferences %in% 1:10))

# Reproduction: derive one seed per preference setting from the requested master seed.
set.seed(15112026)
preference_seeds <- sample.int(.Machine$integer.max, 10)

# Sweep through number of preferences parameter
for(num_preferences in preferences){
  array_start <- 1 #start of simulation numbering
  array_end <-  100 #end of simulation numbering (how many total simulations per num_prefs)
  
  #Parameters (fixed across reported model)
  num_traits <- 10 # number of traits
  num_loci_each <- 40 # number of loci contributing to each trait/preference
  gens <- 100 # total generations
  mutation_rate <- 0.01 # chance of each allele flipping between 0 and 1
  N <- 300 # total population N
  group_size <- 0 #0 = no portioning into smaller reproductive groups
  selection_value <- 60 # ideal value all traits will be selected towards
  diff_repro <- 0 #0 = no differential reproduction, 1 = differential reproduction
  
  # #The parameters can also be swept through an external computing loop (args[i]) like so:
  # #Where num_preferences = num preferences, and array_num is for running batches
  # #E.g. "array_num = 0" will run simulations numbered 0-9
  # args <- commandArgs(trailingOnly = TRUE)
  # num_preferences <- as.numeric(args[2])
  # array_num <- as.numeric(args[1])
  # array_start <- array_num * 10
  # array_end <- array_start + 9
  
  #Calculate total number of loci
  if(perception_precision == 1){
    num_loci <- num_traits * num_loci_each * 3 #this requires computing before foreach
  }else{
    num_loci <- num_traits * num_loci_each * 2 #this requires computing before foreach
  }
  
  # Reproduction: assign a seed to each simulation so scheduling cannot change it.
  set.seed(preference_seeds[num_preferences])
  simulation_seeds <- sample.int(.Machine$integer.max, array_end - array_start + 1L)

  #Running parallel simulations
  # Will run on as many cores as you have (maxed at number of simulations)
  packages <- c("parallel", "foreach", "doParallel", "dplyr", "truncnorm", "ggplot2")
  # Reproduction: respect the CPUs allocated by Slurm; keep the original backend.
  cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = as.character(detectCores())))
  cl <- makeCluster(min(cores, (array_end - array_start + 1L)), outfile = "")
  registerDoParallel(cl)
  
  results <- foreach(sim = array_start:array_end, .packages = packages) %dopar% {
    set.seed(simulation_seeds[sim - array_start + 1L])
    
    # # Use this alternative to debug a single sim
    # results <- for(sim in 1:1){
    
    #### Set locus and trait classes ####
    setClass("locus", slots = c(allele1 = "numeric",
                                allele2 = "numeric"))
    
    if(perception_precision == 0){
      setClass("agent", slots = c(ID = "numeric",
                                  gen = "numeric",
                                  parent1ID = "numeric",
                                  parent2ID = "numeric",
                                  sex = "numeric",
                                  status = "numeric",
                                  locus_slots = "list",
                                  trait_slots = "list",
                                  traitpref_slots = "list"))
    }
    
    if(perception_precision == 1){
      setClass("agent", slots = c(ID = "numeric",
                                  gen = "numeric",
                                  parent1ID = "numeric",
                                  parent2ID = "numeric",
                                  sex = "numeric",
                                  status = "numeric",
                                  locus_slots = "list",
                                  trait_slots = "list",
                                  traitpref_slots = "list",
                                  traitpp_slots = "list"))
    }
    
    #### Running the model ####
    #Run model
    model <- MC_model(
      sim <- sim,
      N <- N,
      gens <- gens,
      group_size <- group_size,
      mutation_rate <- mutation_rate,
      num_loci_each <- num_loci_each,
      num_traits <- num_traits,
      num_loci <- num_loci,
      num_preferences <- num_preferences, #number of preferences used to evaluate partners
      perception_precision <- perception_precision, #0 = off, 1 = on (extra genes for precision)
      selection_df <- setNames(data.frame(matrix(selection_value, nrow = 1, ncol = num_traits)),
                               paste0("trait", 1:num_traits)),
      diff_repro <- diff_repro
      # OR specify manual selection values per trait
      # selection_df <- data.frame(
      #   trait1 = 60,
      #   trait2 = 60,
      #   trait3 = 60,
      #   trait4 = 60,
      #   trait5 = 60,
      #   trait6 = 60,
      #   trait7 = 60,
      #   trait8 = 60,
      #   trait9 = 60,
      #   trait10 = 60
      # )
    )
    return(model)
  }
  
  stopCluster(cl)
  registerDoSEQ()

  #Combine and save output
  combined_results <- bind_rows(results)
  filename <- paste0("Assortative_output_prefs", num_preferences, "_diff-rep", diff_repro, "_N", N, "g", group_size, "_M", mutation_rate, "_sims", array_start, "-", array_end, ".csv")
  write.csv(combined_results, file = filename, row.names = FALSE)
  
}

#### COMBINING RESULTS INTO OUTPUT FILE   ####

# Array tasks write separate batches; the final Slurm job combines them.
if (length(args) == 0 || args[1] == "combine") {

#COMBINE ALL FILES INTO MASTER OUTPUT
# Get a list of files matching the pattern, ? means optional, * means 0+ digits
file_list <- list.files(pattern = "Assortative_output_prefs\\d+\\_diff-rep0_N\\d+\\g\\d+\\_M0\\.?\\d*\\_sims\\d+\\-\\d+\\.csv")
# Initialize an empty data frame to store the combined data
combined_data <- data.frame()
# Loop through each file in the file list
for (file_name in file_list) {
  temp_data <- read.csv(file_name) # Read the CSV file
  # Extract the number of prefs from the file name using regular expression
  num_prefs <- as.numeric(sub("Assortative_output_prefs(\\d+)\\_diff-rep0_N\\d+\\g\\d+\\_M0\\.?\\d*\\_sims\\d+\\-\\d+\\.csv", "\\1", file_name))
  temp_data$num_prefs <- num_prefs # Add the num_prefs column
  combined_data <- rbind(combined_data, temp_data)  # Combine the data
}

# Save combined file
write.csv(combined_data, "Combined_Assortative_Output_N300g0_M.01_diff-rep0.csv")
}
