library(dplyr)
library(ggplot2)


memory_b_labels <- c(
  "Memory B", "Memory B cell", "Class switch memory B", "FCRL4 memory B",
  "Memory B precursor", "Non-class switch memory B"
)

genes_in_memory_b <- combined_data %>%
  filter(cell_type %in% memory_b_labels) %>%
  distinct(gene) %>%
  pull(gene)

pdf("MemoryB_Gene_Expression_Boxplots_Weighted.pdf", width = 10, height = 6)

for (target_gene in genes_in_memory_b) {

  plot_data <- combined_data %>%
    filter(
      cell_type %in% memory_b_labels,
      gene == target_gene,
      disease %in% c("none", "Normal"),
      gender %in% c("male", "female", "Male", "Female"),
      !is.na(cell_count),
      cell_count > 0
    ) %>%
    mutate(
      gender = tolower(trimws(gender)),
      mean_expression = as.numeric(mean_expression),
      cell_count = as.numeric(cell_count)
    ) %>%
    group_by(sample_id, gene, gender, tissue_id) %>%
    summarise(
      mean_expression = weighted.mean(mean_expression, w = cell_count, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    filter(!is.na(mean_expression), gender %in% c("male", "female")) %>%
    mutate(tissue_id = factor(tissue_id))

  if (nrow(plot_data) < 5) next

  p <- ggplot(plot_data, aes(x = tissue_id, y = mean_expression, fill = gender)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.85, position = position_dodge(width = 0.75)) +
    geom_jitter(
      aes(color = gender),
      shape = 21, size = 1.7, alpha = 0.6,
      position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.75)
    ) +
    labs(
      title = paste("Weighted Expression of", target_gene, "in Memory B Cells"),
      subtitle = "Weighted by cell count | Non-diseased tissue only (male vs female)",
      x = "Tissue",
      y = "Weighted Mean Expression"
    ) +
    scale_fill_manual(values = c("male" = "#1f78b4", "female" = "#e31a1c")) +
    scale_color_manual(values = c("male" = "#1f78b4", "female" = "#e31a1c")) +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 60, hjust = 1, size = 8),
      legend.title = element_blank()
    )

  print(p)
}

dev.off()
