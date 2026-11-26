# This is a script for evaluating possible changes that occur when changing the pipeline

library(tidyverse)
library(Seurat)
library(patchwork)
library(scales)


source('/home/hkaufm49/analyses/NoiseControlCenter/RegulatedNoiseJoint/src/FunctionLibHel.R')
source('/home/hkaufm49/analyses/NoiseControlCenter/RegulatedNoiseJoint/src/FunctionLib_fast.R')

out_path <- "/home/hkaufm49/analyses/working_repo/RegulatedNoiseHel/data/comparison/clip_etc"
old_data_path <- "/home/hkaufm49/analyses/NoiseControlCenter/RegulatedNoiseJoint/data/processed/spleen_og_3m"
new_data_path <- "/home/hkaufm49/analyses/NoiseControlCenter/RegulatedNoiseJoint/data/processed/spleen_percent_3m" #spleen_percent_3m
new_data_path



# 1. Read objects

# old spleen
old_spleen_blank <- merge_processed_seurat_objects(paste0(old_data_path, "/seurat_objects"))
old_spleen <- add_resvar_to_seurat_object(old_spleen_blank, paste0(old_data_path,"/res_var_tables"))
old_spleen

# reproduced spleen
reproduced_spleen_blank <- merge_processed_seurat_objects(paste0(new_data_path, "/seurat_objects"))
reproduced_spleen <- add_resvar_to_seurat_object(reproduced_spleen_blank, paste0(new_data_path,"/res_var_tables"))
reproduced_spleen




# quick: remove

paths <- list(
    og      = "/home/hkaufm49/analyses/NoiseControlCenter/RegulatedNoiseJoint/data/processed/spleen_og_3m",
    no_clip    = "/home/hkaufm49/analyses/NoiseControlCenter/RegulatedNoiseJoint/data/processed/spleen_clip_3m",
    percent_cutoff = "/home/hkaufm49/analyses/NoiseControlCenter/RegulatedNoiseJoint/data/processed/spleen_percent_3m"
)

load_resvar <- function(base_path, source_label) {
    files_rv <- list.files(paste0(base_path, "/res_var_tables"), pattern = "\\.rds$", full.names = TRUE)
    ids_rv <- sub("^.*_(\\d+m_(male|female)).*$", "\\1", basename(files_rv))
    dplyr::bind_rows(Map(\(f, id) dplyr::mutate(readRDS(f), age_sex = id), files_rv, ids_rv)) |>
        dplyr::mutate(source = source_label)
}

library(scales)


combined_df <- dplyr::bind_rows(
    Map(load_resvar, paths, names(paths))
)

og_filtered <- combined_df |>
    dplyr::filter(source == "og", gmean > 0.01) |>
    dplyr::mutate(source = "gmean_cutoff")

combined_df_4 <- dplyr::bind_rows(combined_df, og_filtered)

combined_df_4 <- combined_df_4 |>
    dplyr::mutate(source = factor(source, levels = c("og", "no_clip", "percent_cutoff", "gmean_cutoff")))

source_colors <- c(
    og              = "#04A6FF",
    no_clip            = "#009E73", 
    percent_cutoff         = "#65B101",
    gmean_cutoff = "#873257"
)

p <- ggplot(combined_df_4, aes(x = res_var, fill = source, color = source)) +
    geom_histogram(position = "identity", alpha = 0.6, bins = 80) +
    scale_x_log10(
        labels = label_log(),
        breaks = trans_breaks("log10", function(x) 10^x),
        limits = c(NA, 1000)
    ) +
    scale_fill_manual(values = source_colors) +
    scale_color_manual(values = source_colors) +
    facet_wrap(~ source, ncol = 1, strip.position = "right") +
    labs(x = "Residual variance", y = "Count") +
    theme_classic(base_size = 20) +
    theme(
        axis.title    = element_text(size = 20),
        axis.text     = element_text(size = 18),
        strip.text.y  = element_text(size = 16, angle = 0),
        strip.background = element_blank(),
        legend.position = "none",
        panel.spacing.y = unit(0.2, "lines")
    )

ggsave("/home/hkaufm49/analyses/working_repo/RegulatedNoiseHel/data/comparison/clip_etc/resvar_histogram_comparison.png",
       p, width = 10, height = 8)





files <- list.files(paste0(old_data_path, "/seurat_objects"), pattern = "\\.rds$", full.names = TRUE)
old_spleen_blank <- readRDS(files[1])
id <- sub("^.*_(\\d+m_(male|female)).*$", "\\1", basename(files[1]))
old_spleen_blank <- RenameCells(old_spleen_blank, add.cell.id = id)
old_spleen_blank$age_sex <- sapply(strsplit(colnames(old_spleen_blank), "_"), `[`, 1)

# add resvar
files_rv <- list.files(paste0(old_data_path, "/res_var_tables"), pattern = "\\.rds$", full.names = TRUE)
ids_rv <- sub("^.*_(\\d+m_(male|female)).*$", "\\1", basename(files_rv))
old_spleen_blank@misc$resvar_table <- dplyr::bind_rows(
    Map(\(f, id) dplyr::mutate(readRDS(f), age_sex = id), files_rv, ids_rv)
)

old_spleen <- old_spleen_blank
old_spleen


files <- list.files(paste0(new_data_path, "/seurat_objects"), pattern = "\\.rds$", full.names = TRUE)
new_spleen_blank <- readRDS(files[1])
id <- sub("^.*_(\\d+m_(male|female)).*$", "\\1", basename(files[1]))
new_spleen_blank <- RenameCells(new_spleen_blank, add.cell.id = id)
new_spleen_blank$age_sex <- sapply(strsplit(colnames(new_spleen_blank), "_"), `[`, 1)

# add resvar
files_rv <- list.files(paste0(new_data_path, "/res_var_tables"), pattern = "\\.rds$", full.names = TRUE)
ids_rv <- sub("^.*_(\\d+m_(male|female)).*$", "\\1", basename(files_rv))
new_spleen_blank@misc$resvar_table <- dplyr::bind_rows(
    Map(\(f, id) dplyr::mutate(readRDS(f), age_sex = id), files_rv, ids_rv)
)

reproduced_spleen <- new_spleen_blank
reproduced_spleen

# plot the correlation of mean and var


plot_df <- reproduced_spleen@misc$resvar_table

p <- ggplot(plot_df, aes(x = gmean, y = res_var, color = cluster)) +
    geom_point(alpha = 0.3) +
    #scale_x_log10() +
    scale_y_log10(
        labels = label_log(),
        breaks = scales::trans_breaks("log10", function(x) 10^x)) +
    labs(x = "gmean", y = "Residual variance", color = "Cluster") +
    theme_classic(base_size = 20) +
    theme(
        axis.title  = element_text(size = 20),
        axis.text   = element_text(size = 20),
        legend.title= element_text(size = 20),
        legend.text = element_text(size = 16)
    )

ggsave('/home/hkaufm49/analyses/working_repo/RegulatedNoiseHel/data/comparison/gene_perc_threshold/spleen_percent.png', p, width = 12, height = 10)


# _______



# 2. Comparing the original/old spleen object generated by stephan with my reproduced and updated versions

setdiff(rownames(reproduced_spleen), rownames(old_spleen)) |> head()
paste('new:', dim(reproduced_spleen), dim(reproduced_spleen@misc$resvar_table))
paste('old:', dim(old_spleen), dim(old_spleen@misc$resvar_table))


df_old <- old_spleen@misc$resvar_table 
df_new <- reproduced_spleen@misc$resvar_table


# 2.1 distribution resvar
compare_res_var_distributions(df_old, df_new, out_path)


# 2.2 correlation res_var
correlating_res_var(df_old, df_new, out_path)
correlating_res_var_log(df_old, df_new, out_path)
# heatmap
correlating_res_var_heat(df_old, df_new, out_path)
correlating_res_var_log(df_old, df_new, out_path)



# 2.3 clustering comparison
age_sex_group <- "18m_female"
umap_cluster_comparison(age_sex_group, old_data_path, new_data_path, out_path)
umap_cluster_comparison_grey(age_sex_group, old_data_path, new_data_path, out_path)


# 2.4 compare gene variability (HVG, LVG, Intermediate)

# percent overlap between tags
gene_var_group_comparison(df_old, df_new, out_path)


# 2.5 compare bootstrapping

bs_stats <- function(tissue, bs_path){
  
  bs_path <- 'data/processed/reproduced_vs4/bootstrapping_tables'

  quantile_perc <- c(.025, .975) 
  tissue <- 'Spleen'

  bs_files <- list.files(bs_path, pattern = "\\.rds$", full.names = TRUE)

  for (f in bs_files) {

   #f <- bs_files[6]
    message("Reading: ", f)
    age_group <- str_extract(f, "(?<=_)[0-9]+m_(female|male)(?=\\.rds)")
   # age_group <- stringr::str_extract(f, "[0-9]{2}_months_[A-Za-z]+")
    print(paste('age_sex_group = ', age_group))
    bootstrap_res <- readRDS(f)
    res_var_cl <- readRDS(paste0('data/processed/reproduced_vs4/res_var_tables/res_var_cl_', tissue , '_', age_group, '.rds' ))

    stats <- bootstrap_res |> 
      group_by(gene, cluster) |> 
      summarize(mean_resvar_bs = mean(ResVar),
                perc.hvg = sum(boolean_hvg) / n(),
                quant_low = quantile(ResVar, probs = quantile_perc[1]), 
                quant_high = quantile(ResVar, probs = quantile_perc[2]))
    
    results_tmp_tibble <- left_join(res_var_cl, stats, by = c("gene" = "gene", "cluster" = "cluster")) |>
      mutate(tissue = tissue, age = age_group)

    if (f == bs_files[1]) {
      results_tibble <- results_tmp_tibble
    } else {
      results_tibble <- rbind(results_tibble, results_tmp_tibble)
    }
  saveRDS(results_tibble, file = paste0('data/comparison/res_var_table_bootstrapping_reproduced.rds'))
  results_tibble[1:10, 4:11]
  }
}

# compare bs
bs_new <- readRDS('data/comparison/res_var_table_bootstrapping_new.rds')
bs_old <- readRDS('data/comparison/res_var_table_bootstrapping_old.rds')
bs_reproduced <- readRDS('data/comparison/res_var_table_bootstrapping_reproduced.rds')
head(bs_old)
unique(bs_old$age)
dim(bs_old)

bs_new <- bs_reproduced


stable_new <- bs_new |> filter(res_var > 5) |> mutate(stable_new = TRUE)
stable_old <- bs_old |> filter(res_var > 5) |> mutate(stable_old = TRUE)

comparison <- full_join(stable_new, stable_old, by = c("gene", "cluster", 'age')) |> 
  mutate(
    stable_new = replace_na(stable_new, FALSE),
    stable_old = replace_na(stable_old, FALSE),
    agreement  = stable_new == stable_old)

comparison |>
  summarise(
    both_stable     = sum(stable_new & stable_old),
    only_new_stable = sum(stable_new & !stable_old),
    only_old_stable = sum(!stable_new & stable_old),
    pct_agreement   = mean(agreement) * 100)

# the agreement of reproduced and reproduced fast is both 90.9% so the new bs is fine




          # troubleshooting
          onj1 <- readRDS("data/processed/reproduced/seurat_objects/Spleen_18m_female_processed.rds")
          onj12 <- GetAssayData(object = onj1, assay = "SCT", slot = "scale.data")
          raw <- readRDS('data/rawdata/Spleen_rawdata.rds')
          so_full <- raw

            so_full[["percent.mt"]] <- PercentageFeatureSet(so_full, pattern = "^Mt")
            so_full[["age_sex"]] <- so_full@meta.data %>% mutate(age_sex = paste0(age, "_", sex)) %>% pull(age_sex)
            so_full <- subset(so_full, subset = nFeature_originalexp > min_n_genes & nCount_originalexp > min_n_counts & nCount_originalexp < max_n_counts & percent.mt < max_percent_mt)
            
            # only analyze subsets with sufficient number of cells
            AgeSexGroups <- unique(so_full@meta.data$age_sex)
            keep <- vector(mode = "logical", length = length(AgeSexGroups))

            for (i in 1:length(AgeSexGroups)) {
              keep[i] <- so_full@meta.data %>% filter(age_sex == AgeSexGroups[i]) %>% nrow() >= min_cells
            }
            AgeSexGroups <- factor(AgeSexGroups[keep])
            print(AgeSexGroups)
            age_group <- "18m_female"
              so <- subset(so_full, subset = age_sex == age_group)


          so_intermediate <- SCTransform_v2(so, assay = "originalexp", verbose = FALSE)

          # after SCT end result
          dim(onj1)
          # after SCT directly
          dim(so_intermediate)

          # before SCT
          dim(so)



              # 1.2 Run Dimensionality Reduction 
              so <- RunPCA(so_intermediate, verbose = FALSE, npcs = npc_pca)

          dim(so)
              so <- RunUMAP(so, dims = 1:dim_umap, verbose = FALSE)
          dim(so)


              so <- FindNeighbors(so, reduction = "pca", dims = 1:dim_neighbors, verbose = FALSE) %>%
                FindClusters(resolution = cluster_res, algorithm = 4, verbose = FALSE)

          dim(so)

          so_i2 <- AssignUnstableCellFlag(so)
              frac_UnstableCells <- round(sum(so$UnstableCells) / nrow(so[[]]), 3)
            
              new_row <- c(tissue = tissue, age_group = age_group, fractionUnstable = frac_UnstableCells)
              fraction_removed <- bind_rows(fraction_removed, new_row)
              
              print(paste("Fraction of unstable cells being removed:", 
                          frac_UnstableCells, 
                          sep = " "))

          dim(so_i2)


              # 2.1.2 Subset the Seurat Object excluding the unstable cells
              filter_mask <- !so_i2@meta.data$UnstableCells
              so <- subset(so_i2, subset = UnstableCells == FALSE)
              
              # vst_out is not automatically subset, so it needs to be done manually
              so@assays$SCT@misc$vst.out$cell_attr <- so@assays$SCT@misc$vst.out$cell_attr[filter_mask,]

          dim(so)

              # 4.1 detection
              print("doublet detection ...")
              doublet_results <- detect_doublets(so@assays$SCT@counts, so@meta.data$seurat_clusters)
              so <- AddMetaData(so, column_to_rownames(doublet_results$doublet_density, var = "cell"))

              doublet_clusters <- doublet_results$cluster_table %>% # fine tune this step?
                filter(num.de < num.de_cutoff) %>% 
                pull(query_cluster)
              so@meta.data$dbl_dens.score
              
          dim(so)

          # vllt merging leads to different dims? check separately
          fem_rep1 <- readRDS("data/processed/reproduced_vs1/seurat_objects/Spleen_3m_female_processed.rds")
          fem_rep2 <- readRDS("data/processed/reproduced/seurat_objects/Spleen_3m_female_processed.rds")

          dim(fem_rep1)
          dim(fem_rep2)






