

gene_data <- weighted_data %>%
  filter(gene == "ESR2",
         gender %in% c("male", "female"),
         !is.na(weighted_expression),
         !is.na(tissue_id),
         !is.na(gender))


gene_data$tissue_id <- as.factor(gene_data$tissue_id)
gene_data$gender <- as.factor(gene_data$gender)


anova_two_way <- aov(weighted_expression ~ tissue_id * gender, data = gene_data)
summary(anova_two_way)

# ANOVA 2 WAY START OF IT
library(dplyr)

target_gene <- "CXCL14"


gene_data <- combined_data %>%
  filter(
    gene == target_gene,
    disease %in% c("none", "Normal"),
    gender %in% c("male", "female", "Male", "Female")
  ) %>%
  mutate(
    gender = tolower(trimws(gender)),
    mean_expression = as.numeric(mean_expression),
    cell_count = as.numeric(cell_count)
  ) %>%
  group_by(sample_id, tissue_id, gender) %>%
  summarise(weighted_expression = weighted.mean(mean_expression, cell_count), .groups = "drop") %>%
  filter(!is.na(weighted_expression), !is.na(tissue_id), !is.na(gender))
anova_two_way <- aov(weighted_expression ~ tissue_id * gender, data = gene_data)
summary(anova_two_way)






library(dplyr)
library(tidyr)
if (!requireNamespace("car", quietly = TRUE)) install.packages("car")
library(car)

wc <- combined_data %>%
  filter(
    cell_type_broad == "Mast_Cells",
    gene            == "AVP",
    disease         == "none",
    tolower(trimws(gender)) %in% c("male", "female"),
    !is.na(tissue_id)
  ) %>%
  mutate(
    gender = tolower(trimws(gender))
  ) %>%
  group_by(sample_id, tissue_id, gender) %>%
  summarise(
    wexpr = weighted.mean(as.numeric(mean_expression), w = cell_count, na.rm = TRUE),
    .groups = "drop"
  )

tc <- wc %>%
  group_by(tissue_id, gender) %>%
  summarise(n = n(), .groups = "drop") %>%
  pivot_wider(names_from = gender, values_from = n, values_fill = 0)

valid_tissues <- tc %>%
  filter(male > 0, female > 0) %>%
  pull(tissue_id)

wc <- wc %>%
  filter(tissue_id %in% valid_tissues)

wc <- wc %>%
  group_by(tissue_id, gender) %>%
  filter(n() >= 2) %>%
  ungroup()


wc %>%
  group_by(tissue_id, gender) %>%
  summarise(n = n(), .groups = "drop") %>%
  print(n = Inf)


wc <- wc %>%
  mutate(
    tissue_id = factor(tissue_id),
    gender    = factor(gender)
  )
contrasts(wc$tissue_id) <- contr.sum(nlevels(wc$tissue_id))
contrasts(wc$gender)    <- contr.sum(nlevels(wc$gender))


mod <- lm(
  wexpr ~ tissue_id * gender,
  data      = wc,
  contrasts = list(
    tissue_id = contr.sum,
    gender    = contr.sum
  )
)


anova_res <- car::Anova(mod, type = 3)
print(anova_res)




