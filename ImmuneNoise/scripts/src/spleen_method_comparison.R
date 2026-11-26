
library(tidyverse)
library(readxl)


# add TMS spleen 


# get cell type annotation
cell_anno_raw <- read_xlsx("/home/hkaufm49/analyses/NoiseControlCenter/immune_department/switching_prediction/data/droplet/droplet_manual_cell_type_annotation.xlsx")
cell_anno <- cell_anno_raw |>
     dplyr::filter(tissue == 'Spleen') |>
      mutate(tissue_cluster = cluster_id,
            cell_type = manual_final) |>
      dplyr::select(tissue_cluster, cell_type) 

#selected_cell_types <- c("lymphocyte_B", 'lymphocyte_NK', 'lymphocyte_T', 'lymphocyte_NKT', 'lymphocyte_plasma')
selected_cell_types <- c("leukocyte_macrophage", 'leukocyte_monocyte', 'myeloid', 'leukocyte_dc')
droplet_result_df <- read_tsv("/home/stephan/RegulatedNoise/by_tissue/full_results_10_22.tsv") 

# add cell type info
df <- droplet_result_df |> 
    mutate(tissue_cluster = paste0(tissue, "_", age, "_", cluster)) |>
    left_join(cell_anno, by = 'tissue_cluster')

# filter for cell types and age
df_selected <- df |>
    dplyr::filter(cell_type %in% selected_cell_types)  |>
    mutate(age_sex = age,
            age = sub("_.*", "", age_sex)) |>
    dplyr::filter(age == '3m') 


# select only hvg and lvgs
expreme_tms_df <- df_selected |>
    mutate(lvg = res_var < 0.7) |>
    dplyr::filter(gmean > 0.0001 ) |>
    dplyr::mutate( variability_class = dplyr::case_when( lvg ~ "LVG", hvg ~ "HVG", TRUE ~ "Intermediate" ) ) |>
    mutate(cluster_id = paste0(age_sex, "_", cluster)) |>
    select( "gene", "gmean", "cluster_id", "cell_type", "tissue", "res_var", "variability_class")

table(expreme_tms_df$variability_class, useNA = "ifany")




# add other 10X spleen

other_spleen <- read_csv('/home/hkaufm49/analyses/working_repo/ImmuneNoise/spleen_10X/data/combined_data.csv')


# select only hvg and lvgs
expreme_other_df <- other_spleen |>
    mutate(lvg = res_var < 0.7) |>
    dplyr::filter(gmean > 0.0001 ) |>
    dplyr::mutate( variability_class = dplyr::case_when( lvg ~ "LVG", hvg ~ "HVG", TRUE ~ "Intermediate" ) ) |>
    mutate(age = as.character(age)) |>
    select( "gene", "gmean" , "cluster_id","cell_type","tissue" ,"res_var", "variability_class")
table(expreme_other_df$variability_class, useNA = "ifany")
colnames(expreme_other_df)


merged_methods_df <- bind_rows(
  "10X TMS"   = expreme_tms_df,
  "Other 10X" = expreme_other_df,
  .id = "dataset")

table(merged_methods_df$variability_class, useNA = "ifany")



var_colors <- c(LVG = "#2c7bb6", Intermediate = "grey70", HVG = "#8b0000")

plot_all_vars <- ggplot(merged_methods_df, aes(x = gmean, y = res_var)) +
  geom_point(aes(color = variability_class), alpha = 0.5, size = 1) +
  scale_x_log10() +
  scale_color_manual(values = var_colors) +
  facet_wrap(~ dataset, ncol = 1, scales = "fixed") +
  theme_classic() +
  labs(x = "gmean", y = "Residual variance", color = "Variability class")

ggsave('ImmuneNoise/comparison/plots/spleen_10X/mean_vs_resvar.png', plot_all_vars, width = 6, height = 8, dpi = 300)



# compare per gene resvar

# gene x cluster matrix of res_var
mat <- merged_methods_df |>
  mutate(sample = paste(dataset, cluster_id, sep = " | ")) |>
  select(sample, gene, res_var) |>
  pivot_wider(names_from = sample, values_from = res_var) |>
  select(-gene) |>
  as.matrix()

# order: dataset first, then numeric cluster number
sample_order <- tibble(sample = colnames(mat)) |>
  mutate(ds  = sub(" \\|.*", "", sample),
         num = as.numeric(sub(".*_", "", sample))) |>
  arrange(ds, num) |>
  pull(sample)


# Spearman 
cor_spearman <- cor(mat, method = "spearman", use = "pairwise.complete.obs")

cor_spearman_df <- as.data.frame(as.table(cor_spearman)) |>
  rename(sample1 = Var1, sample2 = Var2, cor = Freq) |>
  mutate(sample1 = factor(as.character(sample1), levels = sample_order),
         sample2 = factor(as.character(sample2), levels = sample_order))

plot_spearman <- ggplot(cor_spearman_df, aes(sample1, sample2, fill = cor)) +
  geom_tile() +
  scale_fill_viridis_c(limits = c(NA, 1)) +
  labs(x = NULL, y = NULL, fill = "Spearman rho") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))

ggsave("ImmuneNoise/comparison/plots/spleen_10X/resvar_cor_spearman.png",
       plot_spearman, width = 10, height = 9, dpi = 300)


# Pearson (on log res_var, since res_var is right-skewed) 
cor_pearson <- cor(log(mat), method = "pearson", use = "pairwise.complete.obs")

cor_pearson_df <- as.data.frame(as.table(cor_pearson)) |>
  rename(sample1 = Var1, sample2 = Var2, cor = Freq) |>
  mutate(sample1 = factor(as.character(sample1), levels = sample_order),
         sample2 = factor(as.character(sample2), levels = sample_order))

plot_pearson <- ggplot(cor_pearson_df, aes(sample1, sample2, fill = cor)) +
  geom_tile() +
  scale_fill_viridis_c(limits = c(NA, 1)) +
  labs(x = NULL, y = NULL, fill = "Pearson r (log res_var)") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))

ggsave("ImmuneNoise/comparison/plots/spleen_10X/resvar_cor_pearson.png",
       plot_pearson, width = 10, height = 9, dpi = 300)