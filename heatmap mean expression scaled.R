
while (!is.null(dev.list())) dev.off()


library(dplyr)
library(tidyr)
library(ggplot2)
library(viridis)


weighted_bc <- combined_data %>%
  filter(
    cell_type_broad == "B Cells",
    disease     %in% c("none","Normal"),
    tolower(trimws(gender)) %in% c("male","female")
  ) %>%
  mutate(
    gender          = tolower(trimws(gender)),
    mean_expression = as.numeric(mean_expression),
    cell_count      = as.numeric(cell_count)
  ) %>%
  group_by(sample_id, tissue_id, gender, gene) %>%
  summarise(
    weighted_expression = weighted.mean(mean_expression, w = cell_count, na.rm = TRUE),
    .groups = "drop"
  )


all_tissues <- sort(unique(weighted_bc$tissue_id))
heat_long <- weighted_bc %>%
  group_by(gender, tissue_id, gene) %>%
  summarise(avg_expr = mean(weighted_expression, na.rm = TRUE), .groups = "drop") %>%
  mutate(tg = paste(tissue_id, gender, sep = "_")) %>%
  complete(
    gene,
    tg = paste(
      rep(all_tissues, each = 2),
      rep(c("male","female"), times = length(all_tissues)),
      sep = "_"
    ),
    fill = list(avg_expr = NA)
  )


ggplot(heat_long, aes(x = tg, y = gene, fill = avg_expr)) +
  geom_tile() +
  scale_fill_viridis(na.value = "grey90", option = "magma", name = "Avg expr") +
  labs(
    x     = "Tissue_gender",
    y     = "B-cell gene",
    title = "Weighted mean expression of B-cell genes across tissues and gender"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7),
    axis.text.y = element_text(size = 6),
    panel.grid = element_blank()
  )


library(dplyr)
library(tidyr)
library(pheatmap)
library(RColorBrewer)
library(matrixStats)

wd    <- getwd()
out_dir <- file.path(wd, "heatmaps")
if (!dir.exists(out_dir)) dir.create(out_dir)

cell_types <- na.omit(unique(combined_data$cell_type_broad))

for (ct in cell_types) {
  sub_df <- combined_data %>%
    filter(
      cell_type_broad == ct,
      gender    %in% c("male","female"),
      !is.na(tissue_id),
      disease   == "none"
    )
  message("Cell type: ", ct, " — rows: ", nrow(sub_df))
  if (nrow(sub_df) == 0) next

  sub_df <- sub_df %>%
    mutate(tiss_sex = paste0(tissue_id, "_", gender))

  expr_wide <- sub_df %>%
    select(gene, tiss_sex, mean_expression) %>%
    pivot_wider(
      names_from  = tiss_sex,
      values_from = mean_expression,
      values_fill = NA,
      values_fn   = mean
    )

  message(" After pivot: genes=", nrow(expr_wide),
          ", columns=", ncol(expr_wide)-1)
  if (ncol(expr_wide) < 2) next

  expr_mat <- as.matrix(expr_wide[,-1])
  rownames(expr_mat) <- expr_wide$gene
  rm <- rowMeans(expr_mat, na.rm=TRUE)
  na_idx <- which(is.na(expr_mat), arr.ind=TRUE)
  expr_mat[na_idx] <- rm[na_idx[,1]]

  keep_genes  <- rowVars(expr_mat) > 0
  expr_scaled <- t(scale(t(expr_mat[keep_genes, ])))

  pal   <- colorRampPalette(rev(brewer.pal(7,"RdYlBu")))(100)
  brks  <- seq(-2.5,2.5,length.out=101)
  safe_ct <- gsub("[[:space:]/()]", "_", ct)
  pdf_fn  <- file.path(out_dir, paste0("heatmap_", safe_ct, ".pdf"))

  pdf(pdf_fn, width=7, height=9)
  pheatmap(
    mat           = expr_scaled,
    color         = pal,
    breaks        = brks,
    cluster_rows  = FALSE,
    cluster_cols  = FALSE,
    show_rownames = TRUE,
    show_colnames = TRUE,
    fontsize_col  = 7,
    fontsize_row  = 5,
    legend        = TRUE,
    main          = paste0(ct, "\nGene Expression by Tissue & Sex (healthy)")
  )
  dev.off()
  message(" Saved to: ", pdf_fn)
}


