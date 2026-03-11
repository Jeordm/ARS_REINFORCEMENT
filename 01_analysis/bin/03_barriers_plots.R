#Script to plot the absolute isolation between I. elegans and I. graellsii (prezygotic isolation)
#Ph.D Thesis - Ordaz Morales Jesús Ernesto - Laboratorio de Ecología Evolutiva y Conductual de Odonatos
#Red de Biología Evolutiva - Instituto de Ecología, A.C.
#September 9th, 2024

# ---- clean workspace ----
rm(list = ls()); gc()
while (dev.cur() > 1) dev.off()

# ---- libraries ----

library(ggplot2)
library(tidyr)
library(dplyr)
library(patchwork)

# ---- read data ----
globaldata <- read.csv("../data/bootstrapped_summary.csv",
                                     header = TRUE, encoding = "UTF-8", stringsAsFactors = FALSE)

# ---- prepare dataframe for plots ----
set.seed(123) # Set a random seed for reproductibility

Isolation <- globaldata %>%
  filter(grepl("Heterospecifics", Group)) %>%
    #group_by(Group) %>%
    #sample_n(size = 5000, replace = FALSE) %>%
    #ungroup() %>%
  select(Group, Mechanical.isolation, 
         Mechanical.Tactile.isolation, 
         Oviposition.isolation, 
         Fecundity.isolation, 
         Fertility.isolation) 

# Rename columns by removing '.isolation'
colnames(Isolation) <- gsub(".isolation", "", colnames(Isolation))

# Function to remove outliers based on IQR

remove_outliers <- function(x) {
  Q1 <- quantile(x, 0.25, na.rm = TRUE)
  Q3 <- quantile(x, 0.75, na.rm = TRUE)
  IQR <- Q3 - Q1
  lower_bound <- Q1 - 1.5 * IQR
  upper_bound <- Q3 + 1.5 * IQR
  ifelse(x >= lower_bound & x <= upper_bound, x, NA)
}

# Apply the function to each group in the Isolation dataframe
Isolation <- Isolation %>%
  group_by(Group) %>% 
  mutate(across(c(Mechanical, Mechanical.Tactile, Oviposition, Fecundity, Fertility), 
                ~ remove_outliers(.))) %>%
  ungroup() %>% 
  separate(Group, into = c("Type", "Cross", "Morph", "Ecology"), sep = "-") %>%
  pivot_longer(
    cols = c(Mechanical, Mechanical.Tactile, Oviposition, Fecundity, Fertility),
    names_to = "Barrier",
    values_to = "Value") %>%
  filter(!is.na(Value)) %>%
  mutate(Morph = recode(Morph, "A" = "Androchrome", "G" = "Gynochrome", 
                        .default = Morph),
         Cross = recode(Cross,
                        "elegansXgraellsii" = "graellsii",
                        "graellsiiXelegans" = "elegans",
                        .default = Cross)) %>%
  mutate(Barrier = as.factor(Barrier),
         Morph = as.factor(Morph),
         Cross = as.factor(Cross),
         Ecology = as.factor(Ecology))

# cross labels for facet column header 
cross_labels <- c(
  "graellsii" = "\u2640 I. graellsii",  # ♀
  "elegans"   = "\u2640 I. elegans")

Isolation$Barrier <- factor(Isolation$Barrier,
                            levels = c("Mechanical", 
                                       "Mechanical.Tactile", 
                                       "Oviposition", 
                                       "Fecundity", 
                                       "Fertility"))

# Create the plot
p <- ggplot(Isolation, aes(x = Morph, y = Value, fill = Ecology)) +
  geom_boxplot(aes(group = interaction(Morph, Ecology)),
               width = 0.2, alpha = 0.7,
               position = position_dodge(width = 0.9),
               outlier.shape = NA) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  ggh4x::facet_grid2(Barrier ~ Cross, scales = "free", 
                     independent = "all",
                     labeller = labeller(Cross = as_labeller(cross_labels))) +
  scale_fill_manual(
    values = c("Allopatry" = "white", "NC" = "#419488","NW" = "#CF597E")) +
  labs(x = "Morph", y = "Absolute isolation", fill = "Ecology") +
  theme_minimal(base_size = 14) +
  theme(
    strip.text = element_text(face = "bold"),
    legend.position = "right",
    axis.title.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    axis.ticks.y = element_line(linewidth = 1, color = "black"),
    axis.ticks.length = unit(0.25, "cm"),
    axis.text.y = element_text(size = 13, color = "black"))

print(p)

# ----Save plot ----

#ggsave(filename = "../figures/02_absolute_isolation.svg", 
 #      plot = p, device = "svg", 
 #      width = 24, height = 20,units = "cm")

# ---- save R data ----
#save.image(file = "../results/Rdata/03_barrier_plots.RData")
