combined_data <- left_join(all_expr, all_patient_data, by = c("sample_id", "tissue_id"))
View(combined_data)

combined_data <- combined_data %>%
  mutate(gender = case_when(
    is.na(gender) ~ "UNKNOWN",
    gender %in% c("M", "m") ~ "male",
    gender %in% c("F", "f", FALSE) ~ "female",
    TRUE ~ as.character(gender)
  ))

unique(combined_data$gender)


combined_data <- combined_data %>%
  mutate(age = if_else(is.na(age), "UNKNOWN", age))

library(dplyr)

combined_data <- combined_data %>%
  mutate(disease = case_when(
    disease %in% c("Alzheimer's disease", "Alzheimer’s disease") ~ "Alzheimer's disease",
    disease %in% c("renal clear cell carcinoma", "clear renal cell carcinoma") ~ "renal clear cell carcinoma",
    TRUE ~ disease
  ))


unique(combined_data$disease)


library(dplyr)

combined_data <- combined_data %>%
  mutate(disease_id = case_when(


    disease %in% c("idiopathic Parkinson's disease", "Parkinson’s disease") ~ "Parkinson's disease",

    disease %in% c("lung carcinoma", "lung cancer", "lung adenocarcinoma", "non-small cell lung cancer") ~ "lung cancer",


    disease %in% c("renal clear cell carcinoma", "clear renal cell carcinoma", "renal adenocarcinoma") ~ "kidney cancer",


    disease %in% c("gastric cancer", "gastric metaplasia", "chronic atrophic gastritis") ~ "gastric disease",

    disease %in% c("Crohn's disease", "ulcerative colitis") ~ "IBD",


    str_detect(disease, regex("diabetes", ignore_case = TRUE)) ~ "diabetes",


    disease %in% c(
      "basal cell carcinoma", "squamous cell carcinoma", "cutaneous squamous cell carcinoma",
      "melanoma"
    ) ~ "skin cancer",


    disease == "neuroendocrine tumor" ~ "neuroendocrine tumor",


    str_detect(disease, regex("COVID", ignore_case = TRUE)) ~ "COVID-19",


    TRUE ~ disease
  ))

unique(combined_data$disease_id)
t


library(dplyr)


library(dplyr)

library(dplyr)


expected_tissue_ids <- list(
  "lung cancer" = c("lung"),
  "kidney cancer" = c("kidney"),
  "gastric disease" = c("intestine", "gut"),
  "IBD" = c("intestine", "colon", "gut"),
  "skin disease" = c("skin"),
  "neuroendocrine tumor" = c("pancreas", "gut"),
  "COVID-19" = c("lung", "pbmcs", "blood"),
  "Parkinson's disease" = c("brain"),
  "diabetes" = c("pancreas"),
  "Alzheimer's disease" = c("brain")
)

mismatched_disease_tissue <- combined_data %>%
  rowwise() %>%
  filter(
    disease_id %in% names(expected_tissue_ids) &&
      !(tissue_id %in% expected_tissue_ids[[disease_id]])
  ) %>%
  ungroup() %>%
  select(sample_id, disease_id, tissue_id, disease) %>%
  distinct()

View(mismatched_disease_tissue)


sample_type_none <- combined_data %>%
  filter(sample_type == "none")


View(sample_type_none)


combined_data <- combined_data %>%
  mutate(broad_cell_type = cell_type_broad)


library(dplyr)
library(stringr)



df_plot <- left_join(all_expr, all_patient_data, by = c("sample_id", "tissue_id"))
View(df_plot)

df_plot <- df_plot %>%
  mutate(gender = case_when(
    is.na(gender) ~ "UNKNOWN",
    gender %in% c("M", "m") ~ "male",
    gender %in% c("F", "f", FALSE) ~ "female",
    TRUE ~ as.character(gender)
  ))

unique(df_plot$gender)


df_plot <- df_plot %>%
  mutate(age = if_else(is.na(age), "UNKNOWN", age))

df_plot <- df_plot %>%
  mutate(disease = case_when(
    disease %in% c("Alzheimer's disease", "Alzheimer’s disease") ~ "Alzheimer's disease",
    disease %in% c("renal clear cell carcinoma", "clear renal cell carcinoma") ~ "renal clear cell carcinoma",
    TRUE ~ disease
  ))

unique(df_plot$disease)

df_plot <- df_plot %>%
  mutate(disease_id = case_when(


    disease %in% c("idiopathic Parkinson's disease", "Parkinson’s disease") ~ "Parkinson's disease",


    disease %in% c("lung carcinoma", "lung cancer", "lung adenocarcinoma", "non-small cell lung cancer") ~ "lung cancer",

    disease %in% c("renal clear cell carcinoma", "clear renal cell carcinoma", "renal adenocarcinoma") ~ "kidney cancer",


    disease %in% c("gastric cancer", "gastric metaplasia", "chronic atrophic gastritis") ~ "gastric disease",

    disease %in% c("Crohn's disease", "ulcerative colitis") ~ "IBD",

    str_detect(disease, regex("diabetes", ignore_case = TRUE)) ~ "diabetes",


    disease %in% c(
      "basal cell carcinoma", "squamous cell carcinoma", "cutaneous squamous cell carcinoma",
      "melanoma"
    ) ~ "skin cancer",


    disease == "neuroendocrine tumor" ~ "neuroendocrine tumor",

    str_detect(disease, regex("COVID", ignore_case = TRUE)) ~ "COVID-19",

    TRUE ~ disease
  ))

unique(df_plot$disease_id)

expected_tissue_ids <- list(
  "lung cancer" = c("lung"),
  "kidney cancer" = c("kidney"),
  "gastric disease" = c("intestine", "gut"),
  "IBD" = c("intestine", "colon", "gut"),
  "skin disease" = c("skin"),
  "neuroendocrine tumor" = c("pancreas", "gut"),
  "COVID-19" = c("lung", "pbmcs", "blood"),
  "Parkinson's disease" = c("brain"),
  "diabetes" = c("pancreas"),
  "Alzheimer's disease" = c("brain")
)
df_plot_mismatched_disease_tissue <- df_plot %>%
  rowwise() %>%
  filter(
    disease_id %in% names(expected_tissue_ids) &&
      !(tissue_id %in% expected_tissue_ids[[disease_id]])
  ) %>%
  ungroup() %>%
  select(sample_id, disease_id, tissue_id, disease) %>%
  distinct()

View(df_plot_mismatched_disease_tissue)

df_plot_sample_type_none <- df_plot %>%
  filter(sample_type == "none")

View(df_plot_sample_type_none)

df_plot <- df_plot %>%
  mutate(broad_cell_type = cell_type_broad)

