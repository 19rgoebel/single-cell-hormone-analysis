library(dplyr)
library(ggplot2)
library(readr)

age_df <- combined_data %>%
  mutate(
    age_num = parse_number(age)
  ) %>%
  filter(!is.na(age_num), age_num >= 0)

patient_age_neurons <- age_df %>%
  filter(cell_type_broad == "Neurons") %>%
  group_by(sample_id, gender) %>%
  summarize(age_patient = first(age_num), .groups="drop")

ggplot(patient_age_neurons, aes(x = age_patient, fill = gender)) +
  geom_density(alpha = 0.5, color = NA) +
  facet_wrap(~ gender, ncol = 2) +
  scale_fill_manual(values = c(male = "#1f78b4", female = "#e31a1c")) +
  labs(
    title = "Age Distribution of Neuron Donors by Sex",
    x     = "Age (years)",
    y     = "Density"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    strip.text       = element_text(face = "bold"),
    panel.spacing    = unit(1, "lines"),
    plot.title       = element_text(hjust = 0.5)
  )

