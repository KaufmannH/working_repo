

# from stephan whole tms droplet

# load libraries
library(tidyverse)
library(patchwork)
library(arrow)
library(Matrix)
library(Seurat)
# use regnoise_vs2_envv


base_dir      <- '/home/stephan/RegulatedNoise/pipeline_v2/scpipeline/data/processed/droplet_pipeline_v2_fixed_bs'
processed_dir <- file.path(base_dir, 'bundles')
seurat_dir    <- file.path(base_dir, 'seurat_objects')
bootstrap_dir <- file.path(base_dir, 'bootstrap')
plot_dir      <- 'droplet/plots/regnoise_vs2'  

# tissue and age selection
selected_tissues <- c('Spleen', 'Limb_Muscle', 'Lung', 'Mammary_Gland',  'Fat', 'Marrow', 'Trachea', 'Liver')
age_selection    <- c('3m')
tissue_pattern <- paste0("^(", paste(selected_tissues, collapse = "|"), ")")
age_pattern    <- paste0("_(", paste(age_selection, collapse = "|"), ")(_|\\.)")

# Cutoffs
# ---------------------------------------------------
hvg_cutoff <- 0.95
lvg_cutoff <- 0.10
var_cols   <- c(LVG = "#2c7bb6", Intermediate = "grey70", HVG = "#8b0000")


# Function to do it for all spleen units
# ---------------------------------------------------
process_variability <- function(results_path) {
    #results_path <- "/home/stephan/RegulatedNoise/pipeline_v2/scpipeline/data/processed/droplet_pipeline_v2_fixed_bs/bundles/Thymus_21m_female.rds"

  # skip anything outside the selected tissues/ages
   
  fname <- basename(results_path)
  if (!grepl(tissue_pattern, fname) || !grepl(age_pattern, fname)) {
    return(invisible(NULL))}

  results_obj <- readRDS(results_path)

  # unit info
  unit <- results_obj |>
    keep(\(x) is.atomic(x) && length(x) == 1) |>
    as_tibble() |>
    rename(n_cells_unit = n_cells)

  id <- unit$unit_id
  print(paste0('Processing: ', id ))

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
    rename(n_cells_cluster = n_cells) |>
    rename(cluster_id = cluster) |>
    mutate(cluster = paste(gsub(" ", "_", suggested_label), cluster_id, sep = "_"))

  # bootstrapping
  per_gene <- bs_df |>
    rename(cluster_id = cluster) |>
    left_join(clusters, by = "cluster_id") |>
    bind_cols(unit)

  # gmean
  expression_df <- AverageExpression(so, assays = "SCT", slot = "data", group.by = "seurat_clusters")$SCT |>
    as.data.frame() |>
    tibble::rownames_to_column("gene") |>
    tidyr::pivot_longer(-gene, names_to = "cluster_id", values_to = "mean_expr") |>
    dplyr::mutate(cluster_id = gsub("^g", "", cluster_id))

  assembled_df <- per_gene |>
    left_join(expression_df, by = c("gene", "cluster_id")) |>
    filter(mean_expr > 0, res_var > 0)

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

  ggsave(file.path(plot_dir, paste0('resvar_mean_histogram_', id, '.png')),
         plot_mean | plot_resvar_hist, width = 20, height = 5)



  # defining HVG and LVG 
  assembled_tagged_df <- assembled_df |>
  mutate(
    high_cut = quantile(q010, hvg_cutoff, na.rm = TRUE), # cut boundary: top x% of CIs one-sided, 90% confidence interval 
    low_cut = quantile(q090, lvg_cutoff, na.rm = TRUE),  
    hvg    = q010 >= high_cut,                            # is lower/upper end of CI above/below cut bondary? 
    lvg    = q090 <= low_cut,   
    variability_class = factor(
      case_when(hvg ~ "HVG", lvg ~ "LVG", TRUE ~ "Intermediate"),
      levels = c("LVG", "Intermediate", "HVG"))) |>
  relocate(all_of(c('gene', 'mean_expr', 'res_var', 'cluster', "n_cells_cluster",
                    'unit_id', 'variability_class', 'hvg', 'lvg')))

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
    write.table(file.path('droplet/data', paste0('cutoffs_', id, '.tsv')),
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

}




# Call function
# ---------------------------------------------------
results_files <- list.files(processed_dir, pattern = '\\.rds$', full.names = TRUE)
tagged_list   <- map(results_files, possibly(process_variability, otherwise = NULL))

#results_files
#process_variability(results_files[4])



# Save output
# ---------------------------------------------------
assembled_tagged_all <- tagged_list |> list_rbind()
write_tsv(assembled_tagged_all, 'droplet/data/assembled_df_annotated_all_mac_tissues.tsv')






