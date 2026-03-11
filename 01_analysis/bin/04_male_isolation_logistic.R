#Script to test statistically the difference in mechanical isolation between conspecifcs morphs and males
#Ph.D Thesis - Ordaz Morales Jesús Ernesto - Laboratorio de Ecología Evolutiva y Conductual de Odonatos
#Red de Biología Evolutiva - Instituto de Ecología, A.C.
#September 9th, 2025

# ---- clean workspace ----
rm(list = ls()); gc()
while (dev.cur() > 1) dev.off()

# ---- libraries ----

library(dplyr)
library(tidyr)
library(ggplot2)
library(emmeans)
library(logistf)

# ---- read data ----
mates <- read.csv("../data/conspecifics_mates.csv",
                  header = TRUE, encoding = "UTF-8", stringsAsFactors = FALSE)

# ---- Prepare data ----

# Filter for mechanical isolation
mates <- mates %>%
  separate(Group, into = c("Type", "Cross", "Morph", "Ecology"), sep = "-") %>%
  dplyr::select(-Type) %>%
  mutate(across(c(Cross, Morph, Ecology), as.factor)) %>% 
  filter(!Ecology == "NC") %>% 
  filter(Tandem_attempt != 0) %>%
  mutate(Fat = Tandem_attempt - Tandem)%>%
  mutate(Prop = Tandem / Tandem_attempt)

# ---- Models ----

# Fit the Firth logistic regression
isolation  <- logistf(formula = Prop ~ Cross * Morph * Ecology,
                      data = mates, firth = TRUE, 
                      pl = TRUE, na.action = na.fail)

# ---- Post-hoc pairwise test ----

# Calculate emmeans without pairwise contrasts and convert to df
emmeans_results <- emmeans(isolation, ~ Cross * Morph * Ecology, type = "response")
emmeans <- as.data.frame(emmeans_results)

# Apply pair contrast and convert to df
contrast_results <- pairs(emmeans_results, by = c("Cross", "Ecology"), 
                          type = "response", adjust = "holm")
contrasts <- as.data.frame(contrast_results)

# Prepare dataframes

contrasts <- contrasts %>%
  mutate(across(c(odds.ratio, SE, t.ratio, p.value), ~ round(., 4)))  %>%
  mutate(SE = format(SE, scientific = FALSE, digits = 4))  %>%
  mutate(Cross = case_match(Cross,
                            "graellsiiXgraellsii" ~ "I. graellsii", 
                            "elegansXelegans" ~ "I. elegans")) %>%
  mutate(Cross = factor(Cross, levels = c("I. elegans", "I. graellsii"))) %>%
  select(Ecology, Cross, contrast, odds.ratio, SE, df, t.ratio, p.value) %>%
  arrange(Ecology, Cross, contrast)

emmeans <- emmeans %>%
  mutate(across(c(prob, SE, lower.CL, upper.CL), ~ round(., 3)))  %>%
  mutate(SE = format(SE, scientific = FALSE, digits = 3))

# Save contrast and marginal means table
#write.table(contrasts, "../results/Post_hocs/male_and_females_contrasts.txt", 
#          sep = ",", quote = FALSE, row.names = FALSE)

# ---- Plot marginal means ----

emmeans <- emmeans %>%
  mutate(Morph = case_match(Morph, "A" ~ "Androchrome", 
                            "G" ~ "Gynochrome", 
                            "M" ~ "Male"),
         Cross = case_match(Cross,
                            "graellsiiXgraellsii" ~ "graellsii",
                            "elegansXelegans" ~ "elegans")) %>%
  mutate(Morph = factor(Morph),
         Cross = factor(Cross, levels = c("elegans", "graellsii")),
         Ecology = as.factor(Ecology))

# pretty cross labels for facet column header (your original mapping) 
cross_labels <- c(
  "graellsii" = "I. graellsii",  # ♀
  "elegans"   = "I. elegans")

# Plot 

p <- ggplot(emmeans, aes(x = Morph, y = prob, color = Morph, group = Morph)) +
  geom_point(position = position_dodge(width = 0.3), size = 4) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL),
                width = 0.2,
                position = position_dodge(width = 0.2),
                linewidth = 1) + 
  facet_grid( Cross ~ Ecology,
              labeller = labeller(Cross = cross_labels)) +
  scale_color_manual(values = c("Androchrome" = "#006FAB", 
                                "Gynochrome" = "#68C183",
                                "Male" = "purple")) +
  ylim(0,1) +
  labs(x = "Phenotype", y = "Estimated tandem success", color = "Morph") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title      = element_text(hjust = 0.5, face = "bold", size = 16),
    strip.text.y    = element_text(face = "italic", size = 10),
    strip.text.x    = element_text(face = "bold", size = 13),
    axis.title.x    = element_text(face = "bold", size = 13),  
    axis.title.y    = element_text(face = "bold", size = 13),
    axis.title.y.right = element_blank(),
    axis.text.y.right  = element_blank(),
    axis.ticks.y.right = element_blank(),
    axis.text.x    = element_blank(),    
    axis.ticks.x   = element_blank(),    
    panel.grid.major   = element_blank(),
    panel.grid.minor   = element_blank(),
    #legend.position = "none",
    panel.border       = element_rect(color = "black", fill = NA, linewidth = 0.5),
    axis.ticks.y = element_line(linewidth = 1, color = "black"),
    axis.ticks.length = unit(0.25, "cm"),
    axis.text.y = element_text(size = 13, color = "black"),
    plot.margin        = margin(t = 5.5, r = 5.5, b = 5.5, l = 5.5),
    panel.background   = element_rect(fill = "white", color = NA),
    plot.background    = element_rect(fill = "white", color = NA),
    panel.grid         = element_blank())

p

# ----Save plot ----

#ggsave(filename = "../figures/03_males_and_females_contrast.svg", 
#       plot = p, device = "svg", 
#       width = 24, height = 20,units = "cm")

# ---- save R data ----
#save.image(file = "../results/Rdata/04_male_isolation.RData")
