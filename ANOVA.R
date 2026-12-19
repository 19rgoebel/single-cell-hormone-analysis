
library(dplyr)
library(car)
library(emmeans)
library(broom)
library(purrr)


df_bc <- combined_data %>%
  filter(
    cell_type_broad == "Adipocytes",
    disease         == "none",
    gender          %in% c("male", "female"),
    !is.na(tissue_id)
  ) %>%
  select(-X) %>%
  as_tibble()


out <- list()

for (g in unique(df_bc$gene)) {
  dat <- df_bc %>% filter(gene == g)

  keep_t <- dat %>%
    group_by(tissue_id) %>%
    summarise(v = var(mean_expression, na.rm = TRUE), .groups = "drop") %>%
    filter(v > 0) %>%
    pull(tissue_id)
  dat <- dat %>% filter(tissue_id %in% keep_t)


  if (!all(c("male","female") %in% dat$gender)) next


  mod <- try(
    lm(
      mean_expression ~ tissue_id * gender,
      data      = dat,
      contrasts = list(tissue_id = contr.sum,
                       gender    = contr.sum)
    ),
    silent = TRUE
  )
  if (inherits(mod, "try-error")) next


  a3 <- try(Anova(mod, type = 3), silent = TRUE)
  if (inherits(a3, "try-error")) next
  a3_df <- as.data.frame(a3)
  pvals <- set_names(a3_df$`Pr(>F)`, rownames(a3_df))


  pw <- emmeans(mod, ~ gender | tissue_id) %>%
    contrast(method = "pairwise") %>%
    summary(infer = TRUE) %>%





    as_tibble() %>%
    select(tissue_id, estimate, p.value)

  out[[g]] <- list(
    gene     = g,
    p_tissue = pvals["tissue_id"],
    p_gender = pvals["gender"],
    p_inter  = pvals["tissue_id:gender"],
    pairwise = pw
  )
}

results_bc <- tibble(
  gene     = map_chr(out, "gene"),
  p_tissue = map_dbl(out, "p_tissue"),
  p_gender = map_dbl(out, "p_gender"),
  p_inter  = map_dbl(out, "p_inter"),
  pairwise = map(out,    "pairwise")
)


results_bc <- results_bc %>%
  mutate(
    p_tissue_fdr = p.adjust(p_tissue, method = "fdr"),
    p_gender_fdr = p.adjust(p_gender, method = "fdr"),
    p_inter_fdr  = p.adjust(p_inter,  method = "fdr")
  )

print(results_bc)


flat_pw <- results_bc %>%
  select(gene, pairwise) %>%
  unnest(pairwise)

print(flat_pw)

sig_pw <- flat_pw %>%
  filter(p.value < 0.05)

print(sig_pw)



