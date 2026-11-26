

library(Seurat)
library(tidyverse)
library(arrow)
library(patchwork)
library(Matrix)



base_dir      <- '/home/hkaufm49/analyses/Regnoise_vs2/data/processed/results_2026_09_24_spleen_G1'
processed_dir <- file.path(base_dir, 'bundles')
seurat_dir    <- file.path(base_dir, 'seurat_objects')
bootstrap_dir <- file.path(base_dir, 'bootstrap')
plot_dir      <- 'ImmuneNoise/droplet/plots/regnoise_vs2'  


# Cutoffs
# ---------------------------------------------------
hvg_cutoff <- 0.90
lvg_cutoff <- 0.20
var_cols   <- c(LVG = "#2c7bb6", Intermediate = "grey70", HVG = "#8b0000")


# Function to do it for all spleen units
# ---------------------------------------------------
process_variability <- function(results_path) {

  results_obj <- readRDS(results_path)

  # unit info
  unit <- results_obj |>
    keep(\(x) is.atomic(x) && length(x) == 1) |>
    as_tibble() #|>
    #rename(n_cells_unit = n_cells)

  id <- unit$unit_id

  so_path <- list.files(seurat_dir,    pattern = paste0(id, "\\.rds$"),     full.names = TRUE)
  bs_path <- list.files(bootstrap_dir, pattern = paste0(id, "\\.parquet$"), full.names = TRUE)

  if (length(so_path) != 1 || length(bs_path) != 1) {
    warning("Skipping ", id, ": expected 1 seurat + 1 bootstrap file, found ",
            length(so_path), " / ", length(bs_path))
    return(invisible(NULL))
  }

  so    <- readRDS(so_path)
  bs_df <- read_parquet(bs_path) |> as_tibble()

  # cluster-based info
  clusters <- map_dfr(results_obj$annotation, as_tibble) |>
    left_join(enframe(unlist(results_obj$hvg$per_cluster), "cluster", "n_hvg"), by = "cluster") |>
    rename(cluster_id = cluster) |>
    mutate(cluster = paste(gsub(" ", "_", suggested_label), cluster_id, sep = "_"))


  # bootstrapping
  per_gene <- bs_df |>
    rename(cluster_id = cluster) |>
    left_join(clusters, by = "cluster_id") |>
    bind_cols(unit)


  # # cell cycle scoring
  # so <- CellCycleScoring(so,
  #   s.features   = cc.genes.updated.2019$s.genes,
  #   g2m.features = cc.genes.updated.2019$g2m.genes,
  #   set.ident    = FALSE)

  #   cc_by_cluster_long <- so@meta.data |>
  #   dplyr::count(seurat_clusters, Phase) |>
  #   dplyr::group_by(seurat_clusters) |>
  #   dplyr::mutate(pct = n / sum(n) * 100) |>
  #   dplyr::ungroup() |>
  #   dplyr::rename(cluster_id = seurat_clusters) |>
  #   dplyr::mutate(cluster_id = as.character(cluster_id),
  #                 unit_id = id) |>
  #   dplyr::left_join(clusters |> dplyr::select(cluster_id, cluster),
  #                    by = "cluster_id")

  # cc_by_cluster <- cc_by_cluster_long |>
  #   tidyr::pivot_wider(
  #   id_cols      = c(cluster_id, unit_id),
  #   names_from   = Phase,
  #   values_from  = pct,
  #   values_fill  = 0,
  #   names_prefix = "pct_")


  # gmean
  expression_df <- AverageExpression(so, assays = "SCT", slot = "data", group.by = "seurat_clusters")$SCT |>
    as.data.frame() |>
    tibble::rownames_to_column("gene") |>
    tidyr::pivot_longer(-gene, names_to = "cluster_id", values_to = "mean_expr") |>
    dplyr::mutate(cluster_id = gsub("^g", "", cluster_id))

  assembled_df <- per_gene |>
    left_join(expression_df, by = c("gene", "cluster_id")) |>
    filter(mean_expr > 0, res_var > 0 )


  # mean / resvar histograms 
  cluster_cols <- setNames(
    scales::hue_pal()(n_distinct(assembled_df$cluster)),
    sort(unique(assembled_df$cluster)))

  plot_resvar_hist <- ggplot(assembled_df, aes(x = res_var, fill = cluster)) +
    geom_histogram(alpha = 0.5, position = "identity", bins = 500, colour = NA) +
    scale_x_log10(breaks = scales::breaks_log(n = 4), labels = scales::label_log()) +
    scale_fill_manual(values = cluster_cols) +
    theme_classic(base_size = 20) +
    labs(x = "Residual variance (log10)", y = "Count", fill = "Cluster", title = id)

  plot_mean <- ggplot(assembled_df, aes(x = mean_expr, fill = cluster)) +
    geom_histogram(alpha = 0.5, position = "identity", bins = 500, colour = NA) +
    scale_x_log10(breaks = scales::breaks_log(n = 4), labels = scales::label_log()) +
    scale_fill_manual(values = cluster_cols) +
    theme_classic(base_size = 20) +
    labs(x = "Mean expression (log10)", y = "Count", fill = "Cluster", title = id)

  ggsave(file.path(plot_dir, paste0('resvar_mean_histogram_', id, '.png')),  plot_mean | plot_resvar_hist, width = 20, height = 5)


# define borderline expressed genes
  counts <- GetAssayData(so, assay = "SCT", layer = "counts")
  counts <- counts[unique(per_gene$gene), ]   # only the genes you care about

  meta <- tibble(cell = colnames(so),
                cluster_id = as.character(so$seurat_clusters))


  # defining HVG and LVG 
  assembled_tagged_df <- assembled_df |>
  mutate(
    not_expressed = n_cells_detected <= 3,
    high_cut = quantile(q010, hvg_cutoff, na.rm = TRUE), 
    low_cut  = quantile(q090, lvg_cutoff, na.rm = TRUE),
    hvg = q010 >= high_cut,
    lvg = q090 <= low_cut,
    variability_class = factor(
      case_when(not_expressed ~ "Not expressed",
                hvg ~ "HVG",
                lvg ~ "LVG",
                TRUE ~ "Intermediate"),
      levels = c("Not expressed", "LVG", "Intermediate", "HVG"))) |>
  relocate(all_of(c('gene', 'mean_expr', 'res_var', 'cluster', 'n_cells_cluster', 'n_cells_detected', 'unit_id', 'variability_class', 'hvg', 'lvg')))


  # check
  message("\n=== ", id, " ===")
  print(table(assembled_tagged_df$variability_class))
  assembled_tagged_df |>
    mutate(
      call = case_when(
        hvg ~ "HVG (stable)",
        res_var >= high_cut & !hvg ~ "HVG (not stable)",
        lvg ~ "LVG (stable)",
        res_var <= low_cut & !lvg ~ "LVG (not stable)",
        TRUE ~ "Intermediate")) |>
    count(call) |>
    print()

  # plot
  cuts <- assembled_tagged_df |>
  group_by(cluster) |>
  summarise(
    hvg_bound = if (any(hvg)) min(res_var[hvg], na.rm = TRUE) else NA_real_,  # lowest res_var still called HVG
    lvg_bound = if (any(lvg)) max(res_var[lvg], na.rm = TRUE) else NA_real_,  # highest res_var still called LVG
    .groups = "drop") |>
  mutate(
    hvg_label = signif(hvg_bound, 3),   
    lvg_label = signif(lvg_bound, 3))

    # save cuts
    cuts |>
    mutate(unit_id = id,
           age = stringr::str_extract(id, "(?<=_)\\d+m"),
           .before = cluster) |>
    select(unit_id, age, cluster, hvg_bound, lvg_bound) |>
    write.table(file.path('ImmuneNoise/droplet/data', paste0('cutoffs_', id, '.tsv')),
                sep = "\t", row.names = FALSE, quote = FALSE)

    brks <- seq(min(log10(assembled_tagged_df$res_var), na.rm = TRUE),
              max(log10(assembled_tagged_df$res_var), na.rm = TRUE),
              length.out = 301)

  y_max <- assembled_tagged_df |>
    mutate(bin = cut(log10(res_var), breaks = brks, include.lowest = TRUE),
           lvg_layer = variability_class == "LVG") |>
    count(cluster, lvg_layer, bin) |>
    pull(n) |> max(na.rm = TRUE)

  brks <- seq(min(log10(assembled_tagged_df$res_var), na.rm = TRUE),
              max(log10(assembled_tagged_df$res_var), na.rm = TRUE),
              length.out = 301)

  hist_df <- assembled_tagged_df |>
    mutate(bin = cut(log10(res_var), breaks = brks, include.lowest = TRUE)) |>
    count(cluster, variability_class, bin) |>
    mutate(x = 10^((as.numeric(bin) - 0.5) * diff(brks)[1] + brks[1]),
           w = diff(brks)[1])

  # plot
  n_row <- ceiling(dplyr::n_distinct(assembled_tagged_df$cluster) / 4)

  plot_cutoffs <- ggplot(assembled_tagged_df, aes(x = res_var, fill = variability_class)) +
  geom_rect(data = cuts, aes(xmin = hvg_bound, xmax = Inf, ymin = -Inf, ymax = Inf),
            fill = "#f4a6a6", colour = NA, alpha = 0.2, inherit.aes = FALSE) +
  geom_rect(data = cuts, aes(xmin = 1e-3, xmax = lvg_bound, ymin = -Inf, ymax = Inf),
            fill = "#9ecae1", colour = NA, alpha = 0.2, inherit.aes = FALSE) +
  #geom_histogram(data = ~ dplyr::filter(.x, variability_class != "LVG"),
             # 3   breaks = brks, alpha = 0.8, position = "identity", colour = NA) +
  #geom_histogram(data = ~ dplyr::filter(.x, variability_class == "LVG"),
               #  breaks = brks, alpha = 0.8, position = "identity", colour = NA) +

  geom_col(data = \(d) dplyr::filter(hist_df, variability_class != "LVG"),
           aes(x = x, y = n, fill = variability_class, width = w),
           alpha = 0.8, position = "identity", inherit.aes = FALSE) +
  geom_col(data = \(d) dplyr::filter(hist_df, variability_class == "LVG"),
           aes(x = x, y = n, fill = variability_class, width = w),
           alpha = 0.8, position = "identity", inherit.aes = FALSE) +
  geom_vline(data = cuts, aes(xintercept = hvg_bound),
             colour = "#8b0000", linewidth = 0.15) +
  geom_vline(data = cuts, aes(xintercept = lvg_bound),
             colour = "#2c7bb6", linewidth = 0.15) +
  geom_text(data = cuts, aes(x = hvg_bound, y = Inf, label = hvg_label),
            colour = "#8b0000", vjust = 1.2, hjust = -0.2, size = 5, inherit.aes = FALSE) +
  geom_text(data = cuts, aes(x = lvg_bound, y = Inf, label = lvg_label),
            colour = "#2c7bb6", vjust = 1.2, hjust = 1.1, size = 5, inherit.aes = FALSE) +
  scale_x_log10(breaks = scales::breaks_log(n = 5), labels = scales::label_log()) +

  scale_fill_manual(values = var_cols,
                    limits = c("LVG", "Intermediate", "HVG")) +
  facet_wrap(~ cluster, ncol = 4,
             labeller = as_labeller(\(x) gsub("_", " ", x))) +
  #coord_cartesian(xlim = c(1e-3, 10), ylim = c(0, y_max * 1.05)) +
  coord_cartesian(xlim = c(quantile(assembled_tagged_df$res_var, 0.001, na.rm = TRUE),  max(assembled_tagged_df$res_var, na.rm = TRUE)),
                  ylim = c(0, y_max * 1.05)) +
  theme_classic(base_size = 20) +
       labs(x = "Residual variance", y = "Count", fill = NULL,
       title = id,
       subtitle = sprintf("HVG cutoff: upper %s%%   |   LVG cutoff: bottom %s%%",
                          format((1 - hvg_cutoff) * 100, trim = TRUE),
                          format(lvg_cutoff * 100, trim = TRUE)))

  ggsave(file.path(plot_dir, paste0('hvg_lvg_cutoffs_', id, '.png')), plot_cutoffs, width = 17, height = 2.5 * n_row + 1.5)

  invisible(assembled_tagged_df)

  return(list(assembled_df = assembled_tagged_df, cluster_cols = cluster_cols)) #cc_phase = cc_by_cluster_long,
  
}




# Call function
# ---------------------------------------------------
results_files <- list.files(processed_dir, pattern = '\\.rds$', full.names = TRUE)
tagged_list   <- map(results_files, possibly(process_variability, otherwise = NULL))

#results_files
#process_variability(results_files[4])
#results_obj <- readRDS(results_files[4])




# Save output
# ---------------------------------------------------
assembled_tagged_all <- tagged_list |>
  purrr::compact() |>
  purrr::map_dfr("assembled_df")

write_tsv(assembled_tagged_all, 'ImmuneNoise/droplet/data/assembled_df_annotated_spleen_G1.tsv')

# assembled_df_annotated_spleen_full_all_cell_cycle




# compare all cycles and G1 only number of HVG LVGs
g1 <- read_tsv('ImmuneNoise/droplet/data/assembled_df_annotated_spleen_full.tsv')
table(g1$variability_class)

all_c <- read_tsv('/home/hkaufm49/analyses/working_repo/ImmuneNoise/droplet/data/assembled_df_annotated_spleen_full_all_cell_cycle.tsv')
table(all_c$variability_class)





# Plot cell cycle
# ---------------------------------------------
cc_phase_df <- tagged_list |>
  purrr::compact() |>
  purrr::map_dfr("cc_phase")

# set the facet order you want here
unit_order <- c("Spleen_1m_male", "Spleen_3m_female", "Spleen_3m_male", "Spleen_18m_female", 'Spleen_21m_female', 'Spleen_24m_male', 'Spleen_30m_male')  
phase_order <- c("G1", "S", "G2M")

cc_phase_df <- cc_phase_df |>
  dplyr::mutate(
    unit_id = factor(unit_id, levels = unit_order),
    cluster = droplevels(factor(cluster)),
    Phase   = factor(Phase, levels = phase_order)) |>
  filter(!unit_id == 'Spleen_1m_male')

cc_plot <- ggplot(cc_phase_df, aes(x = pct, y = cluster, fill = Phase)) +
  geom_col(position = position_stack(reverse = TRUE), width = 0.7) +
  facet_wrap(~ unit_id, ncol= 2, scales = "free_y") +
  scale_fill_manual(values = c("G1" = "#8da0cb", "S" = "#a8cfc2", "G2M" = "#66c2a5")) +
  labs(x = "% of cells", y = "Cluster", fill = "Phase",
       title = "Cell cycle phase distribution by cluster") +
  theme_classic(base_size = 20)

ggsave(paste0(plot_dir, '/cell_cycle_all_ages_spleen.png'), cc_plot, width = 20, height = 35)







# plot the resvar cutoff change

# macrophages only
cuts_all <- list.files('ImmuneNoise/droplet/data', pattern = "^cutoffs_.*\\.tsv$", full.names = TRUE) |>
  map_dfr(read.delim) |>
  as_tibble() |>
  mutate(age = stringr::str_extract(unit_id, "(?<=_)\\d+m"), .before = cluster)

unique(macro_cuts$cluster)


macro_cuts <- cuts_all |>
  filter(str_detect(cluster, regex("macrophage|macro", ignore_case = TRUE))) |>
  mutate(age_num = as.numeric(str_remove(age, "m"))) |>
  arrange(age_num)


plot_age_hvg <- ggplot(macro_cuts, aes(x = factor(age_num, levels = sort(unique(age_num))),
                                   y = hvg_bound)) +
  geom_boxplot(outlier.shape = NA, width = 0.6,
               fill = "#8b0000", colour = "black", linewidth = 0.3) +
  geom_point(size = 2, alpha = 0.7) +
  scale_x_discrete(labels = \(x) paste0(x, "m")) +
  scale_y_log10(breaks = scales::breaks_log(n = 5), labels = scales::label_log()) +
  theme_classic(base_size = 20) +
  labs(x = "Age", y = "Residual variance cutoff",
       title = "Spleen macrophage clusters",
       subtitle = sprintf("HVG | Residual variance cutoff: upper %s%%",
                          format((1 - hvg_cutoff) * 100, trim = TRUE)))

plot_age_lvg <- ggplot(macro_cuts, aes(x = factor(age_num, levels = sort(unique(age_num))),
                                   y = lvg_bound)) +
  geom_boxplot(outlier.shape = NA, width = 0.6,
               fill = "#2c7bb6", colour = "black", linewidth = 0.3) +
  geom_point(size = 2, alpha = 0.7) +
  scale_x_discrete(labels = \(x) paste0(x, "m")) +
  scale_y_log10(breaks = scales::breaks_log(n = 5), labels = scales::label_log()) +
  theme_classic(base_size = 20) +
  labs(x = "Age", y = "Residual variance cutoff",
       title = "Spleen macrophage clusters",
       subtitle = sprintf("LVG | Residual variance cutoff: bottom %s%%",
                          format(lvg_cutoff * 100, trim = TRUE)))

ggsave('ImmuneNoise/droplet/plots/regnoise_vs2/macrophage_lvg_cutoff_vs_age.png',
       plot_age_lvg, width = 10, height = 6)

combo <- plot_age_lvg + plot_age_hvg

ggsave('ImmuneNoise/droplet/plots/regnoise_vs2/cutoff_vs_age_spleen_mac.png', combo, width = 15, height = 6)

 