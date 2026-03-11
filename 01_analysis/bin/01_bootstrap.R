#Script to calculate reproductive barrier strength for female phentorypes
#Ph.D Thesis - Ordaz Morales Jesúss Ernesto - Laboratorio de Ecología Evolutiva y Conductual de Odonatos
#Red de Biología Evolutiva - Instituto de Ecología, A.C.
#August 28th, 2024

# ---- clean workspace ----
rm(list = ls()); gc()
while (dev.cur() > 1) dev.off()

# ---- libraries ----

library(tidyr)
library(dplyr)
library(stringr)
library(purrr)
library(broom)
library(rsample)
library(progress)

# ---- read data ----
raw <- read.csv("../raw.csv",
                header = TRUE, encoding = "UTF-8", stringsAsFactors = FALSE)

dplyr::glimpse(raw)

# ---- Create directories ----

#dir.create("../data", showWarnings = F)
#dir.create("../results/", showWarnings = F)
#dir.create("../results/tables/", showWarnings = F)

# ---- check for possible mirror pairs ----

raw <- raw %>%
  mutate(MaleXFemale = str_trim(MaleXFemale)) %>%        #
  mutate(MaleXFemale = str_squish(MaleXFemale)) 

mirrored_pairs <- raw %>%
  separate(MaleXFemale, into = c("id1", "id2"), sep = "X", remove = FALSE) %>%
  rowwise() %>%
  mutate(Pair_std = paste(sort(c(id1, id2)), collapse = "X")) %>%
  ungroup() %>%
  distinct(Groups, Year, MaleXFemale, Pair_std) %>%
  separate(Groups, into = c("Type", "Cross", "Morph", "Ecology"), sep = "-") %>%
  filter(Morph != "M") %>%
  unite("Groups", Type, Cross, Morph, Ecology, sep = "-") %>%
  add_count(Groups, Year, Pair_std, name = "n_orientations") %>%
  filter(n_orientations > 1) %>%
  arrange(Groups, Year, Pair_std)

# ---- summarizing the data ----

mates <- raw %>%
  distinct(MaleXFemale, Year) %>%
  rename(Pair = MaleXFemale) %>%
  # Join for Group
  left_join(raw %>% select(MaleXFemale, Groups) %>% distinct(), 
            by = c("Pair" = "MaleXFemale")) %>%
  rename(Group = Groups) %>%
  # Calculate Mechanical.Success while preserving NAs
  rowwise() %>%
  mutate(
    Tandem_attempt = sum(raw %>% filter(MaleXFemale == Pair) %>% 
                           pull(int.Tandem), na.rm = TRUE),
    Tandem = sum(raw %>% filter(MaleXFemale == Pair) %>% pull(Tandem), na.rm = TRUE),
    Mating = sum(raw %>% filter(MaleXFemale == Pair) %>% pull(mating), na.rm = TRUE)) %>%
  # Join for ClutchesWEggs and rename immediately
  left_join(raw %>% select(MaleXFemale, clutches.with.eggs) %>% 
              distinct(), by = c("Pair" = "MaleXFemale")) %>%
  rename(ClutchesWEggs = clutches.with.eggs) %>%
  # Join for EggsPerClutch and rename immediately
  left_join(raw %>% select(MaleXFemale, Eggs.clutch) %>% 
              distinct(), by = c("Pair" = "MaleXFemale")) %>%
  rename(EggsPerClutch = Eggs.clutch) %>%
  # Join for Fertility while preserving NAs
  left_join(raw %>% select(MaleXFemale, Fertility) %>% 
              distinct(), by = c("Pair" = "MaleXFemale")) %>%
  # Join for Fertility_N while preserving NAs
  left_join(raw %>% select(MaleXFemale, TotalEggs) %>% 
              distinct(), by = c("Pair" = "MaleXFemale")) %>%
  rename(Fertility_N = TotalEggs) %>%
  ungroup()

# Flitering, splitting and mutating data for summary

mates <- mates %>%
  filter(Group != "" & Group != 0) %>%
  separate(Group, into = c("Type", "Cross", "Morph", "Ecology"), sep = "-") %>%
  filter(Ecology %in% c("AllopatryXAllopatry", "NWXNW", "NCXNC")) %>%
  filter(Morph %in% c("A", "G", "M")) %>%
  mutate(Ecology = case_when(
    Ecology == "AllopatryXAllopatry" ~ "Allopatry",
    Ecology == "NWXNW" ~ "NW",
    Ecology == "NCXNC" ~ "NC",
    TRUE ~ Ecology )) %>%
  mutate(Fertility_N = as.numeric(ifelse(Fertility_N == "", NA, Fertility_N))) %>%
  unite("Group", Type, Cross, Morph, Ecology, sep = "-")

dplyr::glimpse(mates)

# Generate a sample size table

sample <- mates %>%
  group_by(Group) %>%
  summarise(
    Mechanical = sum(!is.na(Tandem_attempt) & Tandem_attempt != 0),
    Mechanical_Tactile = sum(!is.na(Tandem_attempt) & Tandem_attempt != 0 &
                               !is.na(Tandem) & Tandem != 0),
    Oviposition = sum(!is.na(ClutchesWEggs)),
    Fecundity   = sum(!is.na(EggsPerClutch)),
    Fertility   = sum(!is.na(Fertility)),
    .groups = "drop") %>%
  separate(Group, into = c("Type", "Cross", "Morph", "Ecology"), sep = "-") %>%
  arrange(Type, Morph, Cross, Ecology)

print(sample)

# Generate conspecifics dataframe and remove males from the main dataframe
conspecifics <- mates %>%
  #filter(Year == c("2024", "2025")) %>%
  filter(str_detect(Group, "Conspecifics")) %>%
  select(Pair, Group, Tandem_attempt, Tandem) %>%
  arrange(Group)

mates <- mates %>%
  separate(Group, into = c("Type", "Cross", "Morph", "Ecology"), sep = "-") %>%
  filter(Morph != "M") %>%
  select(-Year) %>%
  unite("Group", Type, Cross, Morph, Ecology, sep = "-") %>%
  arrange(Group)

print(conspecifics)
print(mates)

# ---- save dataframes ---- 

write.csv(sample, "../data/sample_size.csv", row.names = FALSE)
write.csv(conspecifics, "../data/conspecifics_mates.csv", row.names = FALSE)
write.csv(mates, "../data/mates.csv", row.names = FALSE)

# ---- create summary for RI estimation ----

# Define two functions to compute each metric 
compute_metric <- function(df, metric_name, filter_col, condition, sum_col = NULL) {
  if (is.null(sum_col)) {
    # Count where condition is met
    result <- df %>%
      filter(!!sym(filter_col) > condition) %>%
      group_by(Group) %>%
      summarise(!!metric_name := n())
  } else {
    # Sum where condition is met
    result <- df %>%
      filter(!!sym(filter_col) > condition) %>%
      group_by(Group) %>%
      summarise(!!metric_name := sum(!!sym(sum_col), na.rm = TRUE))
  }
  return(result)
} #(Mechanical, Mechanical-tactile, Oviposition)

compute_avg_metric <- function(df, metric_name, filter_col, condition, mean_col) {
  result <- df %>%
    filter(!!sym(filter_col) > condition) %>%
    group_by(Group) %>%
    summarise(!!metric_name := mean(!!sym(mean_col), na.rm = TRUE))
  return(result)
} #(Fecundity and fertility)

# Create the initial summary table with the counts of tandem attempts
summary <- mates %>%
  group_by(Group) %>%
  summarise(
    Tandem_attempt = sum(Tandem_attempt, na.rm = TRUE),
    Tandem = sum(Tandem, na.rm = TRUE),
    Mating_attempt = sum(Tandem, na.rm = TRUE),  # Set Mating_attempt equal to Tandem
    Mating = sum(Mating, na.rm = TRUE)) %>%
  filter(Tandem_attempt >= 2) %>%
  arrange(Group)

dplyr::glimpse(summary)

# Define the metrics list
metrics <- list(
  list(name = "Oviposition_attempt", filter_col = "ClutchesWEggs", condition = -1),
  list(name = "Oviposition", filter_col = "ClutchesWEggs", condition = 0),
  list(name = "Clutches_Fec", filter_col = "ClutchesWEggs", condition = 0),
  list(name = "Clutches_Fer", filter_col = "ClutchesWEggs", condition = 0)) 

# Calculate metrics using compute_metric function
for (metric in metrics) {
  result <- compute_metric(mates, metric$name, metric$filter_col, 
                           metric$condition, metric$sum_col)
  summary <- summary %>%
    left_join(result, by = "Group")
}

# Calculate averages using compute_avg_metric function
list(
  list(name = "Avg_Fecundity", filter_col = "ClutchesWEggs", 
       condition = 0, mean_col = "EggsPerClutch"),
  list(name = "Avg_Fertility", filter_col = "ClutchesWEggs", 
       condition = 0, mean_col = "Fertility")) -> avg_metrics

for (avg_metric in avg_metrics) {
  avg_result <- compute_avg_metric(mates, avg_metric$name,
                                   avg_metric$filter_col, avg_metric$condition,
                                   avg_metric$mean_col)
  summary <- summary %>%
    left_join(avg_result, by = "Group")
}

# ---- estimating controls for absolute isolation ----

#Estimation of isolation to extract the controls
summary <- summary %>%
  mutate(
    Mechanical.isolation = Tandem / Tandem_attempt,
    Mechanical.Tactile.isolation = Mating / Mating_attempt,
    Oviposition.isolation = Oviposition / Oviposition_attempt,
    Fecundity.isolation = Avg_Fecundity,
    Fertility.isolation = Avg_Fertility) 

dplyr::glimpse(summary)

# Extract the controls in a different table 

# Define the groups for each species and their conditions
groups <- c(
  "Conspecifics-elegansXelegans-A-Allopatry", "Conspecifics-elegansXelegans-G-Allopatry",
  "Conspecifics-graellsiiXgraellsii-A-Allopatry", "Conspecifics-graellsiiXgraellsii-G-Allopatry",
  
  "Conspecifics-elegansXelegans-A-NW", "Conspecifics-elegansXelegans-G-NW",
  "Conspecifics-graellsiiXgraellsii-A-NW", "Conspecifics-graellsiiXgraellsii-G-NW",
  
  "Conspecifics-elegansXelegans-A-NC", "Conspecifics-elegansXelegans-G-NC",
  "Conspecifics-graellsiiXgraellsii-A-NC","Conspecifics-graellsiiXgraellsii-G-NC")

# Define barriers
barriers <- c("Mechanical.isolation", "Mechanical.Tactile.isolation", "Oviposition.isolation", "Fecundity.isolation", "Fertility.isolation")

# Initialize the conspecific controls dataframe
Conspecific_Controls <- data.frame(Barriers = barriers, 
                                   A.elegans.Allo = NA_real_, G.elegans.Allo = NA_real_,
                                   A.graellsii.Allo = NA_real_, G.graellsii.Allo = NA_real_,
                                   A.elegans.NW = NA_real_, G.elegans.NW = NA_real_,
                                   A.graellsii.NW = NA_real_, G.graellsii.NW = NA_real_,
                                   A.elegans.NC = NA_real_, G.elegans.NC = NA_real_,
                                   A.graellsii.NC = NA_real_, G.graellsii.NC = NA_real_)

# Populate the Conspecific_Controls table
for (barrier in barriers) {
  Conspecific_Controls[Conspecific_Controls$Barriers == barrier, "A.elegans.Allo"] <- summary %>%
    filter(Group == "Conspecifics-elegansXelegans-A-Allopatry") %>%
    pull(!!sym(barrier))
  
  Conspecific_Controls[Conspecific_Controls$Barriers == barrier, "G.elegans.Allo"] <- summary %>%
    filter(Group == "Conspecifics-elegansXelegans-G-Allopatry") %>%
    pull(!!sym(barrier))
  
  Conspecific_Controls[Conspecific_Controls$Barriers == barrier, "A.graellsii.Allo"] <- summary %>%
    filter(Group == "Conspecifics-graellsiiXgraellsii-A-Allopatry") %>%
    pull(!!sym(barrier))
  
  Conspecific_Controls[Conspecific_Controls$Barriers == barrier, "G.graellsii.Allo"] <- summary %>%
    filter(Group == "Conspecifics-graellsiiXgraellsii-G-Allopatry") %>%
    pull(!!sym(barrier))
  
  Conspecific_Controls[Conspecific_Controls$Barriers == barrier, "A.elegans.NW"] <- summary %>%
    filter(Group == "Conspecifics-elegansXelegans-A-NW") %>%
    pull(!!sym(barrier))
  
  Conspecific_Controls[Conspecific_Controls$Barriers == barrier, "G.elegans.NW"] <- summary %>%
    filter(Group == "Conspecifics-elegansXelegans-G-NW") %>%
    pull(!!sym(barrier))
  
  Conspecific_Controls[Conspecific_Controls$Barriers == barrier, "A.graellsii.NW"] <- summary %>%
    filter(Group == "Conspecifics-graellsiiXgraellsii-A-NW") %>%
    pull(!!sym(barrier))
  
  Conspecific_Controls[Conspecific_Controls$Barriers == barrier, "G.graellsii.NW"] <- summary %>%
    filter(Group == "Conspecifics-graellsiiXgraellsii-G-NW") %>%
    pull(!!sym(barrier))
  
  Conspecific_Controls[Conspecific_Controls$Barriers == barrier, "A.elegans.NC"] <- summary %>%
    filter(Group == "Conspecifics-elegansXelegans-A-NC") %>%
    pull(!!sym(barrier))
  
  Conspecific_Controls[Conspecific_Controls$Barriers == barrier, "G.elegans.NC"] <- summary %>%
    filter(Group == "Conspecifics-elegansXelegans-G-NC") %>%
    pull(!!sym(barrier))
  
  Conspecific_Controls[Conspecific_Controls$Barriers == barrier, "A.graellsii.NC"] <- summary %>%
    filter(Group == "Conspecifics-graellsiiXgraellsii-A-NC") %>%
    pull(!!sym(barrier))
  
  Conspecific_Controls[Conspecific_Controls$Barriers == barrier, "G.graellsii.NC"] <- summary %>%
    filter(Group == "Conspecifics-graellsiiXgraellsii-G-NC") %>%
    pull(!!sym(barrier))
}

# Calculate the averages and add them to the table
Conspecific_Controls$Avg.A.Allo <- rowMeans(Conspecific_Controls[, c("A.elegans.Allo", "A.graellsii.Allo")], na.rm = TRUE)
Conspecific_Controls$Avg.G.Allo <- rowMeans(Conspecific_Controls[, c("G.elegans.Allo", "G.graellsii.Allo")], na.rm = TRUE)
Conspecific_Controls$Avg.A.NW <- rowMeans(Conspecific_Controls[, c("A.elegans.NW", "A.graellsii.NW")], na.rm = TRUE)
Conspecific_Controls$Avg.G.NW <- rowMeans(Conspecific_Controls[, c("G.elegans.NW", "G.graellsii.NW")], na.rm = TRUE)
Conspecific_Controls$Avg.A.NC <- rowMeans(Conspecific_Controls[, c("A.elegans.NC", "A.graellsii.NC")], na.rm = TRUE)
Conspecific_Controls$Avg.G.NC <- rowMeans(Conspecific_Controls[, c("G.elegans.NC", "G.graellsii.NC")], na.rm = TRUE)

# ---- recalculate RI with controls corrections ----

# Function to get control values based on Group and Barrier
control <- function(group, barrier) {
  control_column <- case_when(
    str_detect(group, "A-Allo") ~ "Avg.A.Allo",
    str_detect(group, "G-Allo") ~ "Avg.G.Allo",
    str_detect(group, "A-NW")  ~ "Avg.A.NW",
    str_detect(group, "G-NW")  ~ "Avg.G.NW",
    str_detect(group, "A-NC")  ~ "Avg.A.NC",
    str_detect(group, "G-NC")  ~ "Avg.G.NC",
    TRUE ~ NA_character_)
  
  if (is.na(control_column)) return(NA_real_)
  
  Conspecific_Controls[[control_column]][Conspecific_Controls$Barriers == barrier]
}

# Create Control Columns
summary <- summary %>%
  mutate(
    Control_Mechanical = map_dbl(Group, ~ control(.x, "Mechanical.isolation")),
    Control_Tactile = map_dbl(Group, ~ control(.x, "Mechanical.Tactile.isolation")),
    Control_Oviposition = map_dbl(Group, ~ control(.x, "Oviposition.isolation")),
    Control_Fecundity = case_when(
      ##I. elegans
      str_detect(Group, "elegansXelegans-A-Allopatry|graellsiiXelegans-A-Allopatry") 
      ~ Conspecific_Controls$A.elegans.Allo[Conspecific_Controls$Barriers == "Fecundity.isolation"],
      str_detect(Group, "elegansXelegans-G-Allopatry|graellsiiXelegans-G-Allopatry") 
      ~ Conspecific_Controls$G.elegans.Allo[Conspecific_Controls$Barriers == "Fecundity.isolation"],
      str_detect(Group, "elegansXelegans-A-NW|graellsiiXelegans-A-NW") 
      ~ Conspecific_Controls$A.elegans.NW[Conspecific_Controls$Barriers == "Fecundity.isolation"],
      str_detect(Group, "elegansXelegans-G-NW|graellsiiXelegans-G-NW") 
      ~ Conspecific_Controls$G.elegans.NW[Conspecific_Controls$Barriers == "Fecundity.isolation"],
      str_detect(Group, "elegansXelegans-A-NC|graellsiiXelegans-A-NC") 
      ~ Conspecific_Controls$A.elegans.NC[Conspecific_Controls$Barriers == "Fecundity.isolation"],
      str_detect(Group, "elegansXelegans-G-NC|graellsiiXelegans-G-NC") 
      ~ Conspecific_Controls$G.elegans.NC[Conspecific_Controls$Barriers == "Fecundity.isolation"],
      
      ##I. graellsii
      str_detect(Group, "graellsiiXgraellsii-A-Allopatry|elegansXgraellsii-A-Allopatry") 
      ~ Conspecific_Controls$A.graellsii.Allo[Conspecific_Controls$Barriers == "Fecundity.isolation"],
      str_detect(Group, "graellsiiXgraellsii-G-Allopatry|elegansXgraellsii-G-Allopatry") 
      ~ Conspecific_Controls$G.graellsii.Allo[Conspecific_Controls$Barriers == "Fecundity.isolation"],
      str_detect(Group, "graellsiiXgraellsii-A-NW|elegansXgraellsii-A-NW") 
      ~ Conspecific_Controls$A.graellsii.NW[Conspecific_Controls$Barriers == "Fecundity.isolation"],
      str_detect(Group, "graellsiiXgraellsii-G-NW|elegansXgraellsii-G-NW") 
      ~ Conspecific_Controls$G.graellsii.NW[Conspecific_Controls$Barriers == "Fecundity.isolation"],
      str_detect(Group, "graellsiiXgraellsii-A-NC|elegansXgraellsii-A-NC") 
      ~ Conspecific_Controls$A.graellsii.NC[Conspecific_Controls$Barriers == "Fecundity.isolation"],
      str_detect(Group, "graellsiiXgraellsii-G-NC|elegansXgraellsii-G-NC") 
      ~ Conspecific_Controls$G.graellsii.NC[Conspecific_Controls$Barriers == "Fecundity.isolation"],
      
      TRUE ~ NA_real_),
    Control_Fertility = map_dbl(Group, ~ control(.x, "Fertility.isolation")))

# Recalculate isolation metrics and remove temporary columns
summary <- summary %>%
  mutate(
    Mechanical.isolation = 1 - (Mechanical.isolation / Control_Mechanical),
    Mechanical.Tactile.isolation = 1 - (Mechanical.Tactile.isolation / Control_Tactile),
    Oviposition.isolation = 1 - (Oviposition.isolation / Control_Oviposition),
    Fecundity.isolation = 1 - (Fecundity.isolation / Control_Fecundity),
    Fertility.isolation = 1 - (Fertility.isolation / Control_Fertility)) %>%
  select(-starts_with("Control"))

dplyr::glimpse(summary)

# ---- save dataframe ---- 

#write.csv(summary, "../data/summary.csv", row.names = FALSE)

# ---- save controls ---- 

Conspecific_Controls <- Conspecific_Controls %>%
  pivot_longer(cols = -Barriers, names_to = c("Group", "Region"),
               names_pattern = "(.*)\\.(Allo|NW|NC)$", values_to = "Value") %>%
  mutate(Group = str_replace(Group, "\\.$", "")) %>%
  pivot_wider(names_from = Group,
              values_from = Value) %>%
  mutate(Region = recode(Region,
                         "Allo" = "Allopatry", "NC" = "NC", "NW" = "NW")) %>%
  select(Region, Barriers, A.elegans, A.graellsii, Avg.A, G.elegans, G.graellsii, Avg.G) %>%
  mutate(
    Fitness.baseline.A = if_else(str_detect(Barriers, "Fecundity"), Avg.A, 1 - Avg.A),
    Fitness.baseline.G = if_else(str_detect(Barriers, "Fecundity"), Avg.G, 1 - Avg.G)) %>% 
  mutate(Barriers = str_remove(Barriers, "\\.isolation$")) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))) %>% 
  arrange(Region)

# Reshape sample to long 
sample <- sample %>%
  #separate(Group, into = c("Type", "Cross", "Morph", "Ecology"), sep = "-") %>%
  filter(Type == "Conspecifics") %>%
  unite("Group", Type, Cross, Morph, Ecology, sep = "-") %>%
  pivot_longer(cols = Mechanical:Fertility,
               names_to = "Barriers", values_to = "N") %>%
  mutate(Barriers = str_replace_all(Barriers, "_", "."),
         Morph = str_extract(Group, "-[AG]-") %>% str_remove_all("-"),
         Species = case_when(str_detect(Group, "elegans") ~ "elegans",
                             str_detect(Group, "graellsii") ~ "graellsii"),
         Region = str_extract(Group, "Allopatry|NC|NW")) %>%
  filter(!is.na(Morph))

# Reshape controls to include sample size
Conspecific_Controls <- Conspecific_Controls %>%
  pivot_longer(cols = c(A.elegans, A.graellsii, G.elegans, G.graellsii),
               names_to = "Species_Morph", values_to = "Value") %>%
  separate(Species_Morph, into = c("Morph", "Species"), sep = "\\.") %>%
  left_join(sample, 
            by = c("Region", "Barriers", "Species", "Morph")) %>%
  mutate(Value_withN = paste0(Value, " (", N, ")")) %>%
  select(Region, Barriers, Morph, Species, Value_withN) %>%
  unite("Species_Morph", Morph, Species, sep = ".") %>%
  pivot_wider(names_from = Species_Morph,
              values_from = Value_withN) %>%
  left_join(Conspecific_Controls %>%
              select(Region, Barriers, Avg.A, Avg.G, Fitness.baseline.A, Fitness.baseline.G),
            by = c("Region", "Barriers")) %>%
  select(Region, Barriers, A.elegans, A.graellsii, Avg.A, Fitness.baseline.A, 
         G.elegans, G.graellsii, Avg.G, Fitness.baseline.G)

dplyr::glimpse(Conspecific_Controls)

# save dataframe
#write.table(Conspecific_Controls, "../results/tables/controls.txt", 
#            sep = ",", quote = FALSE, row.names = FALSE)

# ---- bootstrap ---- 

# Initialize progress bar 
pb <- progress_bar$new(
  format = "Resampling [:bar] :percent in :elapsed",
  total = 10000, clear = FALSE, width = 60)

# Function to get control values based on Group and Barrier for resampled_CC
control_resampled <- function(group, barrier) {
  control_column <- case_when(
    str_detect(group, "A-Allo") ~ "Avg.A.Allo",
    str_detect(group, "G-Allo") ~ "Avg.G.Allo",
    str_detect(group, "A-NW")  ~ "Avg.A.NW",
    str_detect(group, "G-NW")  ~ "Avg.G.NW",
    str_detect(group, "A-NC")  ~ "Avg.A.NC",
    str_detect(group, "G-NC")  ~ "Avg.G.NC",
    TRUE ~ NA_character_)
  
  if (is.na(control_column) || !(control_column %in% names(resampled_CC))) {
    warning(paste("Control column not found for group:", group))
    return(NA_real_)
  }
  
  control_value <- resampled_CC[[control_column]][resampled_CC$Barriers == barrier]
  
  if (length(control_value) == 0) {
    warning(paste("No control values found for group:", group, "and barrier:", barrier))
    return(NA_real_)
  } else if (length(control_value) > 1) {
    warning(paste("Multiple control values found for group:", group, "and barrier:", barrier))
    control_value <- mean(control_value, na.rm = TRUE)  
  }
  
  return(control_value)
}

# Setting a seed for reproducibility
set.seed(123) 

# Initialize the final dataframe to store all bootstrap samples
Bootstrapped_summary <- data.frame()

# Initialize an empty dataframe to accumulate resampled_Mated_pairs
Accumulated_mates <- data.frame()

# Loop to run the bootstrap sampling 100 times
for (i in 1:10000) {
  
  # Resample the selected columns
  resampled_mates <- mates %>%
    group_by(Group) %>%
    # Resample the specified columns with replacement
    mutate(Tandem_attempt = sample(Tandem_attempt, replace = TRUE),
           Tandem = sample(Tandem, replace = TRUE),
           Mating = sample(Mating, replace = TRUE),
           ClutchesWEggs = sample(ClutchesWEggs, replace = TRUE),
           EggsPerClutch = sample(EggsPerClutch, replace = TRUE), 
           Fertility = sample(Fertility, replace = TRUE),
           Fertility_N = sample(Fertility_N, replace = TRUE)) %>%
    ungroup() %>%
    # Select the columns to keep in the new dataframe
    select(Pair, Group, Tandem_attempt, Tandem, Mating, ClutchesWEggs, 
           EggsPerClutch, Fertility, Fertility_N) 
  
  # Accumulate the resampled data into the new dataframe
  Accumulated_mates <- rbind(Accumulated_mates, resampled_mates)
  
  # Create the initial resampled summary table with the counts of tandem attempts
  resampled_summary <- resampled_mates %>%
    group_by(Group) %>%
    summarise(Tandem_attempt = sum(Tandem_attempt, na.rm = TRUE),
              Tandem = sum(Tandem, na.rm = TRUE),
              Mating_attempt = sum(Tandem, na.rm = TRUE), 
              Mating = sum(Mating, na.rm = TRUE)) %>%
    filter(Tandem_attempt >= 2) %>%
    arrange(desc(Tandem_attempt))
  
  # Calculate metrics using compute_metric function
  for (metric in metrics) {
    result <- compute_metric(resampled_mates, metric$name, metric$filter_col, metric$condition, metric$sum_col)
    resampled_summary <- resampled_summary %>%
      left_join(result, by = "Group")
  }
  
  # Calculate averages using compute_avg_metric function
  for (avg_metric in avg_metrics) {
    avg_result <- compute_avg_metric(resampled_mates, avg_metric$name, avg_metric$filter_col, avg_metric$condition, avg_metric$mean_col)
    resampled_summary <- resampled_summary %>%
      left_join(avg_result, by = "Group")
  }
  
  # Estimating controls for absolute isolation in resampled_summary
  # Calculate isolation metrics in resampled_summary
  resampled_summary <- resampled_summary %>%
    mutate(Mechanical.isolation = Tandem / Tandem_attempt,
           Mechanical.Tactile.isolation = Mating / Mating_attempt,
           Oviposition.isolation = Oviposition / Oviposition_attempt,
           Fecundity.isolation = Avg_Fecundity,
           Fertility.isolation = Avg_Fertility)
  
  # Initialize the resampled_CC dataframe
  resampled_CC <- data.frame(Barriers = barriers,
                             A.elegans.Allo = NA_real_, G.elegans.Allo = NA_real_,
                             A.graellsii.Allo = NA_real_, G.graellsii.Allo = NA_real_,
                             A.elegans.NW = NA_real_, G.elegans.NW = NA_real_,
                             A.graellsii.NW = NA_real_, G.graellsii.NW = NA_real_,
                             A.elegans.NC = NA_real_, G.elegans.NC = NA_real_,
                             A.graellsii.NC = NA_real_, G.graellsii.NC = NA_real_)
  
  # Populate the resampled_CC table
  for (barrier in barriers) {
    for (group_type in c("A.elegans.Allo", "G.elegans.Allo", "A.graellsii.Allo", "G.graellsii.Allo", 
                         "A.elegans.NW", "G.elegans.NW", "A.graellsii.NW", "G.graellsii.NW",
                         "A.elegans.NC", "G.elegans.NC", "A.graellsii.NC", "G.graellsii.NC")) {
      group_label <- switch(group_type,
                            "A.elegans.Allo" = "Conspecifics-elegansXelegans-A-Allopatry",
                            "G.elegans.Allo" = "Conspecifics-elegansXelegans-G-Allopatry",
                            "A.graellsii.Allo" = "Conspecifics-graellsiiXgraellsii-A-Allopatry",
                            "G.graellsii.Allo" = "Conspecifics-graellsiiXgraellsii-G-Allopatry",
                            "A.elegans.NW" = "Conspecifics-elegansXelegans-A-NW",
                            "G.elegans.NW" = "Conspecifics-elegansXelegans-G-NW",
                            "A.graellsii.NW" = "Conspecifics-graellsiiXgraellsii-A-NW",
                            "G.graellsii.NW" = "Conspecifics-graellsiiXgraellsii-G-NW",
                            "A.elegans.NC" = "Conspecifics-elegansXelegans-A-NC",
                            "G.elegans.NC" = "Conspecifics-elegansXelegans-G-NC",
                            "A.graellsii.NC" = "Conspecifics-graellsiiXgraellsii-A-NC",
                            "G.graellsii.NC" = "Conspecifics-graellsiiXgraellsii-G-NC")
      
      value <- resampled_summary %>%
        filter(Group == group_label) %>%
        pull(!!sym(barrier))
      
      if (length(value) > 0) {
        resampled_CC[resampled_CC$Barriers == barrier, group_type] <- value[1]  # Take the first value if there are multiple
      } else {
        warning(paste("No values found for group:", group_label, "and barrier:", barrier))
      }
    }
  }
  
  # Calculate the averages and add them to the resampled_CC table
  resampled_CC$Avg.A.Allo <- rowMeans(resampled_CC[, c("A.elegans.Allo", "A.graellsii.Allo")], na.rm = TRUE)
  resampled_CC$Avg.G.Allo <- rowMeans(resampled_CC[, c("G.elegans.Allo", "G.graellsii.Allo")], na.rm = TRUE)
  resampled_CC$Avg.A.NW <- rowMeans(resampled_CC[, c("A.elegans.NW", "A.graellsii.NW")], na.rm = TRUE)
  resampled_CC$Avg.G.NW <- rowMeans(resampled_CC[, c("G.elegans.NW", "G.graellsii.NW")], na.rm = TRUE)
  resampled_CC$Avg.A.NC <- rowMeans(resampled_CC[, c("A.elegans.NC", "A.graellsii.NC")], na.rm = TRUE)
  resampled_CC$Avg.G.NC <- rowMeans(resampled_CC[, c("G.elegans.NC", "G.graellsii.NC")], na.rm = TRUE)
  
  # Create Control Columns for resampled summary
  resampled_summary <- resampled_summary %>%
    mutate(Control_Mechanical = map_dbl(Group, ~ control_resampled(.x, "Mechanical.isolation")),
           Control_Tactile = map_dbl(Group, ~ control_resampled(.x, "Mechanical.Tactile.isolation")),
           Control_Oviposition = map_dbl(Group, ~ control_resampled(.x, "Oviposition.isolation")),
           Control_Fecundity = case_when(
             ##I. elegans
             str_detect(Group, "elegansXelegans-A-Allopatry|graellsiiXelegans-A-Allopatry") 
             ~ resampled_CC$A.elegans.Allo[resampled_CC$Barriers == "Fecundity.isolation"],
             str_detect(Group, "elegansXelegans-G-Allopatry|graellsiiXelegans-G-Allopatry") 
             ~ resampled_CC$G.elegans.Allo[resampled_CC$Barriers == "Fecundity.isolation"],
             str_detect(Group, "elegansXelegans-A-NW|graellsiiXelegans-A-NW") 
             ~ resampled_CC$A.elegans.NW[resampled_CC$Barriers == "Fecundity.isolation"],
             str_detect(Group, "elegansXelegans-G-NW|graellsiiXelegans-G-NW") 
             ~ resampled_CC$G.elegans.NW[resampled_CC$Barriers == "Fecundity.isolation"],
             str_detect(Group, "elegansXelegans-A-NC|graellsiiXelegans-A-NC") 
             ~ resampled_CC$A.elegans.NC[resampled_CC$Barriers == "Fecundity.isolation"],
             str_detect(Group, "elegansXelegans-G-NC|graellsiiXelegans-G-NC") 
             ~ resampled_CC$G.elegans.NC[resampled_CC$Barriers == "Fecundity.isolation"],
             ##I. graellsii
             str_detect(Group, "graellsiiXgraellsii-A-Allopatry|elegansXgraellsii-A-Allopatry") 
             ~ resampled_CC$A.graellsii.Allo[resampled_CC$Barriers == "Fecundity.isolation"],
             str_detect(Group, "graellsiiXgraellsii-G-Allopatry|elegansXgraellsii-G-Allopatry") 
             ~ resampled_CC$G.graellsii.Allo[resampled_CC$Barriers == "Fecundity.isolation"],
             str_detect(Group, "graellsiiXgraellsii-A-NW|elegansXgraellsii-A-NW") 
             ~ resampled_CC$A.graellsii.NW[resampled_CC$Barriers == "Fecundity.isolation"],
             str_detect(Group, "graellsiiXgraellsii-G-NW|elegansXgraellsii-G-NW") 
             ~ resampled_CC$G.graellsii.NW[resampled_CC$Barriers == "Fecundity.isolation"],
             str_detect(Group, "graellsiiXgraellsii-A-NC|elegansXgraellsii-A-NC") 
             ~ resampled_CC$A.graellsii.NC[resampled_CC$Barriers == "Fecundity.isolation"],
             str_detect(Group, "graellsiiXgraellsii-G-NC|elegansXgraellsii-G-NC") 
             ~ resampled_CC$G.graellsii.NC[resampled_CC$Barriers == "Fecundity.isolation"],
             
             TRUE ~ NA_real_),
           Control_Fertility = map_dbl(Group, ~ control_resampled(.x, "Fertility.isolation")))
  
  #  Recalculate isolation metrics and remove temporary columns for resampled summary
  resampled_summary <- resampled_summary %>%
    mutate(Mechanical.isolation = 1 - (Mechanical.isolation / Control_Mechanical),
           Mechanical.Tactile.isolation = 1 - (Mechanical.Tactile.isolation / Control_Tactile),
           Oviposition.isolation = 1 - (Oviposition.isolation / Control_Oviposition),
           Fecundity.isolation = 1 - (Fecundity.isolation / Control_Fecundity),
           Fertility.isolation = 1 - (Fertility.isolation / Control_Fertility)) %>%
    select(-starts_with("Control"))
  
  # Append the resampled summary to the final dataframe
  Bootstrapped_summary <- rbind(Bootstrapped_summary, resampled_summary)
  
  # Update the progress bar
  pb$tick()
}

# Replace -Inf values with NA since replacing with zero or the minimum non-infinite value is prone to inflate the data

Bootstrapped_summary[Bootstrapped_summary == -Inf] <- NA

# save dataframe
#write.csv(Bootstrapped_summary, "../data/bootstrapped_summary.csv", 
#          row.names = FALSE)

# ---- estimating 95%CI ----

# Calculate 95% Confidence Intervals function:
ci <- function(boot_values) {
  clean_values <- na.omit(boot_values) # Remove NA values
  if(length(clean_values) > 0) {
    quantile(clean_values, probs = c(0.025, 0.975))
  } else {
    # Return NA if no valid values
    return(c(NA, NA))
  }
}

# Apply the function to each group and column:
group_cis <- function(df, columns) {
  df %>%
    group_by(Group) %>%
    summarise(across(all_of(columns), ~ list(ci(.))))
}

# Check for groups with NA values in the columns
columns <- c("Mechanical.isolation", "Mechanical.Tactile.isolation", 
             "Oviposition.isolation", "Fecundity.isolation", "Fertility.isolation")

problematic_groups <- Bootstrapped_summary %>%
  group_by(Group) %>%
  summarise(across(all_of(columns), ~ any(is.na(.))))

# Perform the calculations and merge

ci_results <- group_cis(Bootstrapped_summary, columns)

# Convert list columns into separate columns for Lower and Upper CI
ci_results <- ci_results %>%
  mutate(across(all_of(columns),
                ~ map(., ~ setNames(as.data.frame(t(.)), c("Lower", "Upper"))))) %>%
  unnest_wider(all_of(columns), names_sep = "_")

dplyr::glimpse(ci_results)

# ---- absolute isolation table 95%CI ----

# Merge with summary dataframe
summary <- summary %>%
  left_join(ci_results, by = "Group")

dplyr::glimpse(summary)

# built absolute isolation table
absolute_isolation <- summary %>%
  pivot_longer(cols = ends_with(".isolation"), 
               names_to = "Barrier", values_to = "Isolation") %>%
  left_join(summary %>%
              pivot_longer(cols = ends_with(".isolation_Lower"),
                           names_to = "Barrier", values_to = "Lower") %>%
              mutate(Barrier = str_remove(Barrier, "_Lower$")), by = c("Group", "Barrier")) %>%
  left_join(summary %>%
              pivot_longer(cols = ends_with(".isolation_Upper"),
                           names_to = "Barrier", values_to = "Upper") %>%
              mutate(Barrier = str_remove(Barrier, "_Upper$")), by = c("Group", "Barrier")) %>%
  mutate(SampleSize = case_when(
    Barrier == "Mechanical.isolation" ~ Tandem_attempt,
    Barrier == "Mechanical.Tactile.isolation" ~ Mating_attempt,
    Barrier == "Oviposition.isolation" ~ Oviposition_attempt,
    Barrier == "Fecundity.isolation" ~ Clutches_Fec,
    Barrier == "Fertility.isolation" ~ Clutches_Fer,
    TRUE ~ NA_real_)) %>%
  mutate(Isolation = round(Isolation, 3), Lower = round(Lower, 3), Upper = round(Upper, 3),
         Isolation_SampleSize = paste0(Isolation, " (", SampleSize, ")"), 
         CI_Bounds = paste0("[CI = ", Lower, " to ", Upper, "]")) %>%
  select(Group, Barrier, Isolation_SampleSize, CI_Bounds) %>%
  pivot_wider(names_from = Barrier, values_from = c(Isolation_SampleSize, CI_Bounds)) %>%
  rename(
    Mechanical = Isolation_SampleSize_Mechanical.isolation,
    Mechanical_CI = CI_Bounds_Mechanical.isolation,
    `Mechanical tactile` = Isolation_SampleSize_Mechanical.Tactile.isolation,
    `Mechanical tactile_CI` = CI_Bounds_Mechanical.Tactile.isolation,
    Oviposition = Isolation_SampleSize_Oviposition.isolation,
    Oviposition_CI = CI_Bounds_Oviposition.isolation,
    Fecundity = Isolation_SampleSize_Fecundity.isolation,
    Fecundity_CI = CI_Bounds_Fecundity.isolation,
    Fertility = Isolation_SampleSize_Fertility.isolation,
    Fertility_CI = CI_Bounds_Fertility.isolation) %>%
  select(Group, Mechanical, Mechanical_CI, `Mechanical tactile`, `Mechanical tactile_CI`,
         Oviposition, Oviposition_CI, Fecundity, Fecundity_CI, Fertility, Fertility_CI) %>%
  separate(Group, into = c("Type", "Cross", "Morph", "Ecology"), sep = "-") %>%
  mutate(Morph = recode(Morph, "A" = "Androchrome", "G" = "Gynochrome"),
         Cross = recode(as.character(Cross),
                        "elegansXgraellsii" = "I. elegans x I. graellsii",
                        "graellsiiXelegans" = "I. graellsii x I. elegans")) %>%
  filter(Type == "Heterospecifics") %>%
  select(-Type) %>%
  arrange(Ecology, Cross, Morph)

dplyr::glimpse(absolute_isolation)

# Save table
#write.table(absolute_isolation, "../results/tables/absolute_isolation.txt", 
#            sep = ",", quote = FALSE, row.names = FALSE)

# ---- save R data ----
#save.image(file = "../results/Rdata/01_bootstrap.RData")
