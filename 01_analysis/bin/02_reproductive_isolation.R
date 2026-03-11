#Script to test statistically the difference in absolute isolation between the morphs of I. elegans and I. graellsii (prezygotic isolation)
#Ph.D Thesis - Ordaz Morales Jesús Ernesto - Laboratorio de Ecología Evolutiva y Conductual de Odonatos
#Red de Biología Evolutiva - Instituto de Ecología, A.C.
#October 31st, 2024

# ---- clean workspace ----
rm(list = ls()); gc()
while (dev.cur() > 1) dev.off()

# ---- libraries ----

library(dplyr)
library(tidyr)
library(ggplot2)
library(emmeans)

# ---- read data ----
mates <- read.csv("../data/mates.csv",
                  header = TRUE, encoding = "UTF-8", stringsAsFactors = FALSE)

# ---- Create directories ----

#dir.create("../figures", showWarnings = F)
#dir.create("../results/Post_hocs/", showWarnings = F)

# ---- Prepare prezygotic data ----

# Filter for pre- isolation
mates  <- mates %>%
  separate(Group, into = c("Type", "Cross", "Morph", "Ecology"), sep = "-") %>%
  filter(Type == "Heterospecifics") %>%
  dplyr::select(-Type) %>%
  mutate(ClutchesWEggs = factor(ifelse(ClutchesWEggs > 0, 1, ClutchesWEggs), 
                                levels = c(0, 1))) %>%
  mutate(EggsPerClutch = as.integer(round(EggsPerClutch, digits = 0))) %>%
  mutate(across(c(Cross, Morph, Ecology), as.factor))

dplyr::glimpse(mates)

# Barriers

# ---- premating and mating (no species split)
premating <- mates %>% 
  filter(Tandem_attempt != 0) %>%  
  filter(!(Tandem_attempt < Tandem)) %>%
  mutate(Fat = Tandem_attempt - Tandem) %>%
  dplyr::select(-Mating, -ClutchesWEggs, -EggsPerClutch, 
                -Fertility, -Fertility_N)

mating <- mates %>% 
  filter(Tandem != 0) %>%  
  filter(!(Tandem < Mating)) %>%
  mutate(Fat = Tandem - Mating) %>%
  dplyr::select(-Tandem_attempt, -ClutchesWEggs, -EggsPerClutch, 
                -Fertility, -Fertility_N)

# clutches 
clutches <- list(
  elegans = mates %>% 
    filter(Cross != "elegansXgraellsii", Morph != "A") %>%
    filter(Morph != "A") %>%
    filter(!is.na(ClutchesWEggs)) %>%
    dplyr::select(-Tandem_attempt, -Tandem, -Mating, 
                  -EggsPerClutch, -Fertility, -Fertility_N),
  
  graellsii = mates %>% 
    filter(Cross != "graellsiiXelegans") %>%
    filter(!is.na(ClutchesWEggs)) %>%
    dplyr::select(-Tandem_attempt, -Tandem, -Mating, 
                  -EggsPerClutch, -Fertility, -Fertility_N))

#  postmating 
postmating <- list(
  elegans = mates %>% 
    filter(Cross != "elegansXgraellsii", Morph != "A") %>%
    filter(Morph != "A") %>%
    filter(!is.na(EggsPerClutch)) %>%
    dplyr::select(-Tandem_attempt, -Tandem, -Mating, 
                  -ClutchesWEggs, -Fertility, -Fertility_N),
  
  graellsii = mates %>% 
    filter(Cross != "graellsiiXelegans") %>%
    filter(!is.na(EggsPerClutch)) %>%
    dplyr::select(-Tandem_attempt, -Tandem, -Mating, 
                  -ClutchesWEggs, -Fertility, -Fertility_N))

# gametic 
gametic <- list(
  elegans = mates %>% 
    filter(Cross != "elegansXgraellsii", Morph != "A") %>%
    filter(Morph != "A") %>%
    dplyr::select(- Tandem_attempt, -Tandem, -Mating, 
                  -ClutchesWEggs, -EggsPerClutch) %>%
    # Remove rows where Fertility or Fertility_N is NA
    filter(!is.na(Fertility)) %>% 
    filter(!is.na(Fertility_N)) %>% 
    # Remove rows where Fertility_N is less than Fertility
    filter(!(Fertility_N < Fertility)) %>%
    # Rounding success values to avoid decimals
    mutate(Success = round(Fertility * Fertility_N, digits = 0)) %>%
    # Handling zero success cases when Fertility_N is greater than 50
    mutate(Success = ifelse(Success == 0 & Fertility_N > 50, 1, Success)) %>%
    # Estimating unsuccessful events (unfertile eggs)
    mutate(Unsuccess = Fertility_N - Success) %>%
    # Adding a female identifier
    mutate(female = paste0("Female_", row_number())) %>%
    # Tidying data: reshaping from wide to long format for 'Success' and 'Unsuccess'
    gather(key = "Outcome", value = "Count", Success, Unsuccess) %>%
    # Row repetition based on the number of successful and unsuccessful events
    uncount(Count) %>%
    # Converting 'Outcome' into binary success/failure
    mutate(Success = ifelse(Outcome == "Success", 1, 0)) %>%
    mutate(across(c(Success), as.factor)) %>%
    dplyr::select(-Outcome),
  
  graellsii = mates %>% 
    filter(Cross != "graellsiiXelegans") %>%
    dplyr::select(- Tandem_attempt, -Tandem, -Mating, 
                  -ClutchesWEggs, -EggsPerClutch) %>%
    filter(!is.na(Fertility)) %>% 
    filter(!is.na(Fertility_N)) %>% 
    filter(!(Fertility_N < Fertility)) %>%
    mutate(Success = round(Fertility * Fertility_N, digits = 0)) %>%
    mutate(Success = ifelse(Success == 0 & Fertility_N > 50, 1, Success)) %>%
    mutate(Unsuccess = Fertility_N - Success) %>%
    mutate(female = paste0("Female_", row_number())) %>%
    gather(key = "Outcome", value = "Count", Success, Unsuccess) %>%
    uncount(Count) %>%
    mutate(Success = ifelse(Outcome == "Success", 1, 0)) %>%
    mutate(across(c(Success), as.factor)) %>%
    dplyr::select(-Outcome))

# ---- set models ----

# Generate binomial variables for mechanical barrier 
Mechanical.Isolation <- cbind(premating$Tandem, premating$Fat) 

Mechanical.tactile.Isolation <- cbind(mating$Mating, mating$Fat) 

# Premating / Mating (no species split) 
info <- list(Mechanical = list(response = "Mechanical.Isolation", 
                               dataset = premating, family = binomial),
             Mechanical.tactile = list(response = "Mechanical.tactile.Isolation", 
                                       dataset = mating, family = binomial))

# Species-specific datasets
species_list <- list(elegans = list(clutches = clutches$elegans, 
                                    postmating = postmating$elegans, 
                                    gametic = gametic$elegans),
                     graellsii = list(clutches = clutches$graellsii, 
                                      postmating = postmating$graellsii, 
                                      gametic = gametic$graellsii))

# Function to generate species info with flattened names
make_species <- function(species_name, datasets) {
  setNames(
    list(
      list(response = "ClutchesWEggs", dataset = datasets$clutches, family = binomial),
      list(response = "EggsPerClutch", dataset = datasets$postmating, family = gaussian),
      list(response = "Success", dataset = datasets$gametic, family = binomial)),
    paste0(c("Oviposition_", "Fecundity_", "Fertility_"), species_name))
}

# Create flattened species info
species_info <- unlist(
  lapply(names(species_list), \(sp) make_species(sp, species_list[[sp]])),
  recursive = FALSE)

# Combine everything into a single-level list
model_info <- c(info, species_info)

glimpse(model_info)

# ---- run models ----

# Make sure to set contrasts BEFORE fitting
options(contrasts = c("contr.sum", "contr.poly"))

# Build models with custom formulas
models <- lapply(names(model_info), function(name) {
  x <- model_info[[name]]
  
  # Determine formula based on barrier
  formula <- case_when(name %in% c("Mechanical", "Mechanical.tactile") ~ 
                         paste0(x$response, " ~ Cross * Morph * Ecology"),
                       name %in% c("Oviposition_elegans", "Fecundity_elegans", "Fertility_elegans") ~ 
                         paste0(x$response, " ~ Ecology"), 
                       name %in% c("Oviposition_graellsii", "Fecundity_graellsii", "Fertility_graellsii") ~ 
                         paste0(x$response, " ~ Morph * Ecology"))
  
  glm(as.formula(formula),
      family = x$family, data = x$dataset,na.action = na.fail)
})

# name the list of models
names(models) <- names(model_info)

# ---- Models saves ----

# Get model names
model_names <- names(models)

# ANOVA Type II for elegans (oviposition, fecundity, fertility), Type III for others

anova <- purrr::map2_dfr(models, model_names, ~{
  
  # Pick ANOVA type depending on model name
  anova_type <- if (.y %in% c("Oviposition_elegans", 
                              "Fecundity_elegans", 
                              "Fertility_elegans")) {
    "II"
  } else {
    "III"
  }
  
  # Run the test
  anova_res <- car::Anova(.x, type = anova_type, test = "LR")
  
  # Save results into tibble
  tibble::as_tibble(anova_res) %>%
    mutate(Term = rownames(anova_res),
           Model = .y,
           Anova_type = anova_type) %>%
    select(Model, Term, everything()) %>%
    mutate(across(where(is.numeric), ~round(., 3)))
})

# Summary 
fits <- purrr::map2_dfr(models, model_names, ~{
  coef_res <- broom::tidy(.x)
  
  coef_res %>%
    mutate(Model = .y) %>%
    select(Model, term, estimate, std.error, statistic, p.value) %>%
    mutate(across(where(is.numeric), ~round(., 3)))
})

# Save
#write.table(anova, "../results/tables/anova.txt", 
#            sep = ",", quote = FALSE, row.names = FALSE)

#write.table(fits, "../results/tables/models.txt", 
#            sep = ",", quote = FALSE, row.names = FALSE)

# ---- Post-hoc pairwise test ----

# Initialize empty lists to store results
all_emmeans   <- list()
all_contrasts <- list()

# Loop over each model
for (model_name in names(models)) {
  # Retrieve the model
  model <- models[[model_name]]
  
  # Choose emmeans formula based on model type 
  if (model_name %in% c("Mechanical", "Mechanical.tactile")) {
    em_formula <- ~ Cross * Morph * Ecology
  } else if (model_name %in% c("Oviposition_elegans", "Fecundity_elegans", "Fertility_elegans")) {
    em_formula <- ~ Ecology
  } else if (model_name %in% c("Oviposition_graellsii", "Fecundity_graellsii", "Fertility_graellsii")) {
    em_formula <- ~ Morph * Ecology
  } else {
    stop(paste("Unknown model name:", model_name))
  }
  
  # --- Calculate emmeans ---
  emmeans_results <- emmeans(model, em_formula, type = "response")
  emmeans_df <- as.data.frame(emmeans_results)
  
  # For non-Fecundity models, copy 'prob' -> 'emmean' and asymp.LCL/UCL -> lower/upper.CL
  if (!grepl("Fecundity", model_name)) {
    emmeans_df <- emmeans_df %>%
      rename(prob_orig = prob, LCL_orig = asymp.LCL, UCL_orig = asymp.UCL) %>%
      mutate(emmean    = prob_orig,
             lower.CL  = LCL_orig,
             upper.CL  = UCL_orig) %>%
      dplyr::select(-prob_orig, -LCL_orig, -UCL_orig)
  }
  
  all_emmeans[[model_name]] <- emmeans_df
  
  # --- Choose contrast structure based on model type ---
  if (model_name %in% c("Mechanical", "Mechanical.tactile")) {
    contrast_results <- pairs(emmeans_results, by = c("Morph", "Cross"), 
                              type = "response", adjust = "holm")
  } else if (model_name %in% c("Oviposition_graellsii", "Fecundity_graellsii", "Fertility_graellsii")) {
    contrast_results <- pairs(emmeans_results, by = "Morph", 
                              type = "response", adjust = "holm")
  } else if (model_name %in% c("Oviposition_elegans", "Fecundity_elegans", "Fertility_elegans")) {
    contrast_results <- pairs(emmeans_results, 
                              type = "response", adjust = "holm")
  } else {
    stop(paste("Unknown model name for contrasts:", model_name))
  }
  
  # --- Convert to a data frame and process ---
  contrast_df <- as.data.frame(contrast_results)
  contrast_df <- contrast_df[order(contrast_df$p.value), ]
  
  if (grepl("Fecundity", model_name)) {
    contrast_df <- contrast_df %>%
      mutate(across(where(is.numeric), ~ round(., 4))) %>%
      rename(odds.ratio = estimate, z.ratio = t.ratio) %>%
      mutate(Isolation_Type = model_name)
  } else {
    contrast_df <- contrast_df %>%
      mutate(across(where(is.numeric), ~ round(., 4))) %>%
      mutate(Isolation_Type = model_name)
  }
  
  all_contrasts[[model_name]] <- contrast_df
}

# Combine all the results into a single dataframe
contrasts <- bind_rows(all_contrasts)

contrasts <- contrasts %>%
  dplyr::select(-null) %>%
  rename(Barrier = Isolation_Type) %>%
  mutate(across(c(odds.ratio, SE, z.ratio, p.value), ~ round(., 4))) %>%
  mutate(SE = format(SE, scientific = FALSE, digits = 4)) %>%
  mutate(Morph = case_match(Morph, 
                            "A" ~ "Androchrome", "G" ~ "Gynochrome"),
         Cross = case_match(Cross,
                            "elegansXgraellsii" ~ "I. elegans x I. graellsii", 
                            "graellsiiXelegans" ~ "I. graellsii x I. elegans")) %>%
  mutate(Barrier_clean = case_when(
    grepl("_elegans$", Barrier) ~ sub("_elegans$", "", Barrier),
    grepl("_graellsii$", Barrier) ~ sub("_graellsii$", "", Barrier),
    TRUE ~ Barrier),
    Cross = case_when(grepl("_graellsii$", Barrier) ~ "I. elegans x I. graellsii",
                      grepl("_elegans$", Barrier) ~ "I. graellsii x I. elegans",
                      TRUE ~ Cross),
    Morph = case_when(
      grepl("_elegans$", Barrier) ~ "Gynochrome",
      TRUE ~ Morph)) %>%
  mutate(Barrier = factor(Barrier_clean,
                          levels = c("Mechanical", "Mechanical.tactile",
                                     "Oviposition", "Fecundity", "Fertility")),
         Morph = factor(Morph),
         Cross = factor(Cross, levels = c("I. graellsii x I. elegans", 
                                          "I. elegans x I. graellsii"))) %>%
  select(Barrier, Cross, contrast, Morph, odds.ratio, SE, df, z.ratio, p.value) %>%
  arrange(Barrier, Cross, contrast, Morph)

# Save contrast 
#write.table(contrasts, "../results/Post_hocs/contrasts.txt", 
#            sep = ",", quote = FALSE, row.names = FALSE)

# ---- Plot ----

# Combine all emmeans into a single data frame 
means <- bind_rows(all_emmeans, .id = "Isolation_Type")

means <- means %>%
  rename(Barrier = Isolation_Type) %>%  
  mutate(across(where(is.numeric), ~ round(., 4))) %>%
  mutate(across(where(is.numeric), ~ format(., scientific = FALSE, digits = 4))) %>%
  mutate(Morph = case_match(Morph, 
                            "A" ~ "Androchrome", "G" ~ "Gynochrome"),
         Cross = case_match(Cross,
                            "elegansXgraellsii" ~ "I. graellsii", 
                            "graellsiiXelegans" ~ "I. elegans")) %>%
  mutate(Barrier_clean = case_when(
    grepl("_elegans$", Barrier) ~ sub("_elegans$", "", Barrier),
    grepl("_graellsii$", Barrier) ~ sub("_graellsii$", "", Barrier),
    TRUE ~ Barrier),
    Cross = case_when(grepl("_graellsii$", Barrier) ~ "I. graellsii",
                      grepl("_elegans$", Barrier) ~ "I. elegans",
                      TRUE ~ Cross),
    Morph = case_when(
      grepl("_elegans$", Barrier) ~ "Gynochrome",
      TRUE ~ Morph)) %>%
  mutate(Barrier = factor(Barrier_clean,
                          levels = c("Mechanical", "Mechanical.tactile",
                                     "Oviposition", "Fecundity", "Fertility")),
         Morph = factor(Morph),
         Cross = factor(Cross, levels = c("I. elegans", "I. graellsii"))) %>%
  mutate(emmean = as.numeric(emmean),
         lower.CL = as.numeric(lower.CL),
         upper.CL = as.numeric(upper.CL)) %>%
  select(Barrier, Ecology, Cross, Morph, emmean, lower.CL, upper.CL) %>%
  arrange(Barrier, Ecology, Cross)

dplyr::glimpse(means)

# define strict y-limits per barrier
ylim_df <- tibble(
  Barrier = factor(c("Mechanical", "Mechanical.tactile",
                     "Oviposition", "Fecundity", "Fertility"),
                   levels = c("Mechanical", "Mechanical.tactile",
                              "Oviposition", "Fecundity", "Fertility")),
  y_min = c(0, 0, 0, 0, 0),
  y_max = c(1, 1, 1, 650, 1))

# join limits to the main df
means <- left_join(means, ylim_df, by = "Barrier")

# prepare small dataframe with positions for the per-row Y "subtitle" 

left_cross <- levels(means$Cross)[1]  # usually elegans

y_label_df <- means %>%
  distinct(Barrier, y_min, y_max) %>%
  mutate(
    mid = (y_min + y_max) / 2,
    Cross = left_cross)

# cross labels for facet column header
cross_labels <- c(
  "I. graellsii" = "\u2640 I. graellsii",  # ♀
  "I. elegans"   = "\u2640 I. elegans")

iso_labels <- c(
  "Pre"  = "Pre-mating isolation",
  "Post" = "Post-mating isolation")

# Define colors
eco_colors <- c("Allopatry" = "#3E3E3E", 
                "NC" = "#419488",
                "NW" = "#CF597E")

# Create separate scaling variable so fecundity can be rescaled
means <- means %>%
  mutate(y_scaled = ifelse(Barrier == "Fecundity", emmean / 650, emmean),
         ymin_scaled = ifelse(Barrier == "Fecundity", lower.CL / 650, lower.CL),
         ymax_scaled = ifelse(Barrier == "Fecundity", upper.CL / 650, upper.CL))

# Plot all barriers together
p <- ggplot(means, aes(x = Barrier, y = y_scaled, 
                       color = Ecology, group = Ecology)) +
  geom_point(position = position_dodge(width = 0.5), size = 2.5) +
  geom_errorbar(aes(ymin = ymin_scaled, ymax = ymax_scaled),
                position = position_dodge(width = 0.5), width = 0.2) +
  facet_grid(Cross ~ Morph, labeller = labeller(Cross = cross_labels)) +
  scale_color_manual(values = eco_colors) +
  scale_y_continuous(name = "Estimated success (0–1)", 
                     sec.axis = sec_axis(~ . * 650, 
                                         name = "Fecundity (0–650)")) +
  labs(x = "Barrier", color = "Ecology") +
  theme_minimal(base_size = 13) +
  theme(
    strip.text = element_text(face = "bold"),
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    panel.background   = element_rect(fill = "white", color = NA),
    plot.background    = element_rect(fill = "white", color = NA),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    axis.ticks.y = element_line(linewidth = 1, color = "black"),
    axis.ticks.length = unit(0.25, "cm"),
    axis.text.y = element_text(size = 13, color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1))

print(p)

# ----Save plot ----
#ggsave(filename = "../figures/01_contrast.svg", 
#       plot = p, device = "svg", 
#       width = 24, height = 20,units = "cm")

# ---- save R data ----
#save.image(file = "../results/Rdata/02_reproductive_isolation.RData")
