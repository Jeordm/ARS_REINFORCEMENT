#Script to Calculate the cumulative isolation between I. elegans and I. graellsii 
#using raw and bootstrapped data
#Ph.D Thesis - Ordaz Morales Jesús Ernesto - Laboratorio de Ecología Evolutiva y Conductual de Odonatos
#Red de Biología Evolutiva - Instituto de Ecología, A.C.
#August 5th, 2024

# ---- clean workspace ----
rm(list = ls()); gc()
while (dev.cur() > 1) dev.off()

# ---- libraries ----
library(dplyr)
library(tidyr)

# ---- read data ----
summary <- read.csv("../data/summary.csv", header = TRUE, encoding = "UTF-8")
bootstrapped_summary <- read.csv("../data/bootstrapped_summary.csv",
                                 header = TRUE, encoding = "UTF-8")

# ---- prepare base dataframe ----
prepare_data <- function(df) {
  df %>%
    filter(grepl("Heterospecifics", Group)) %>%
    select(Group, Tandem_attempt, contains(".isolation")) %>%
    rename(sample_size = Tandem_attempt) %>%
    select(Group, sample_size,
           Mechanical.isolation,
           Mechanical.Tactile.isolation,
           Oviposition.isolation,
           Fecundity.isolation,
           Fertility.isolation)
}

cumulative <- prepare_data(summary)
boots <- prepare_data(bootstrapped_summary)

# ---- cumulative isolation calculation ----
# General function to calculate isolation
process_isolation <- function(df) {
  
  cols <- c("Mechanical.isolation",
            "Mechanical.Tactile.isolation",
            "Oviposition.isolation",
            "Fecundity.isolation",
            "Fertility.isolation")
  
  for (i in seq_along(cols)) {
    
    if (i == 1) next  # directly copy Mechanical.isolation
    
    # Extract columns
    prev_col <- cols[i - 1]
    current_col <- cols[i]
    
    # Apply formula
    df[[current_col]] <- ifelse(df[[current_col]] == 1, NA,
                                df[[prev_col]] * (1 - df[[current_col]]) + df[[current_col]])
  }
  
  return(df)
}

cumulative <- process_isolation(cumulative)
boots <- process_isolation(boots)

# ---- reshape bootstrapped ----
boots <- boots %>%
  separate(Group, into = c("Type", "Cross", "Morph", "Ecology"), sep = "-") %>%
  pivot_longer(cols = 6:10,
               names_to = "Barrier",
               values_to = "Isolation") %>%
  select(-sample_size)

# ---- reshape cumulative ----
cumulative <- cumulative %>%
  separate(Group, into = c("Type", "Cross", "Morph", "Ecology"), sep = "-") %>%
  pivot_longer(cols = 6:10,
               names_to = "Barrier",
               values_to = "Isolation") %>%
  mutate(Isolation = replace_na(Isolation, 1))

# ---- CI estimation ----
CI <- boots %>%
  group_by(Cross, Morph, Ecology, Barrier) %>%
  summarise(Isolation_lower = quantile(Isolation, 0.025, na.rm = TRUE),
            Isolation_upper = quantile(Isolation, 0.975, na.rm = TRUE),
            .groups = "drop")

# ---- merge CI ----
cumulative <- cumulative %>%
  left_join(CI, by = c("Cross", "Morph", "Ecology", "Barrier")) %>%
  mutate(Morph = recode(Morph,
                        "A" = "Androchrome",
                        "G" = "Gynochrome"),
         Cross = recode(Cross,
                        "elegansXgraellsii" = "I. graellsii",
                        "graellsiiXelegans" = "I. elegans"),
         Barrier = recode(Barrier,
                          "Mechanical.isolation" = "M",
                          "Mechanical.Tactile.isolation" = "MT",
                          "Oviposition.isolation" = "O",
                          "Fecundity.isolation" = "Fec",
                          "Fertility.isolation" = "Fer"))

# ---- diagnostic check ----
problematics <- cumulative %>%
  filter(!(Isolation >= Isolation_lower & Isolation <= Isolation_upper))

print(problematics)

# ---- reshape for export ----
cumulative <- cumulative %>%
  pivot_wider(id_cols = c(Type, Cross, Morph, Ecology, sample_size),
              names_from = Barrier,
              values_from = c(Isolation, Isolation_lower, Isolation_upper),
              names_glue = "{Barrier}_{.value}") %>%
  mutate(Mechanical = sprintf("%.3f  (%.2f to %.2f)",
                              M_Isolation, M_Isolation_lower, M_Isolation_upper),
         `Mechanical-Tactile` = sprintf("%.3f  (%.2f to %.2f)",
                                        MT_Isolation, MT_Isolation_lower, MT_Isolation_upper),
         Oviposition = sprintf("%.3f  (%.2f to %.2f)",
                               O_Isolation, O_Isolation_lower, O_Isolation_upper),
         Fecundity = sprintf("%.3f  (%.2f to %.2f)",
                             Fec_Isolation, Fec_Isolation_lower, Fec_Isolation_upper),
         Fertility = sprintf("%.3f  (%.2f to %.2f)",
                             Fer_Isolation, Fer_Isolation_lower, Fer_Isolation_upper)) %>%
  select(Ecology, Cross, Morph, sample_size, Mechanical, `Mechanical-Tactile`,
         Oviposition, Fecundity, Fertility) %>%
  arrange(Ecology, Cross, Morph)

glimpse(cumulative)

# Save table 
#write.table(cumulative, "../results/tables/cumulative.txt", 
#            sep = ",", quote = FALSE, row.names = FALSE)

# ---- save R data ----
#save(cumulative, file = "../results/Rdata/05_cumulative.RData")
