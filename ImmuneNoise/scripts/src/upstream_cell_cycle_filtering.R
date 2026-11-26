

library(Seurat)
library(tidyverse)
library(patchwork)




raw_data_dir     <- '/home/hkaufm49/analyses/Regnoise_vs2/data/rawdata/Spleen'
target_dir    <- '/home/hkaufm49/analyses/Regnoise_vs2/data/rawdata/Spleen_G1_only'
plot_dir      <- 'ImmuneNoise/droplet/plots/regnoise_vs2'  


# 1. Function to do G1 filtering for all spleen units
# ---------------------------------------------------

process_cell_cycle <- function(raw_data_path) {

  id <- tools::file_path_sans_ext(basename(raw_data_path))
  so <- readRDS(raw_data_path)

  so <- NormalizeData(so, verbose = FALSE)

  keep <- Matrix::rowSums(GetAssayData(so, layer = "counts")) > 0
  so_score <- subset(so, features = rownames(so)[keep])
  message(id, ": ", sum(keep), " / ", length(keep), " genes detected")

  s_genes   <- intersect(stringr::str_to_title(cc.genes.updated.2019$s.genes),   rownames(so_score))
  g2m_genes <- intersect(stringr::str_to_title(cc.genes.updated.2019$g2m.genes), rownames(so_score))

  n_ctrl <- max(2, min(24, floor(length(unique(Matrix::rowMeans(GetAssayData(so_score, layer = "data")))) / 40)))

   so_score <- CellCycleScoring(so_score,
      s.features   = s_genes,
      g2m.features = g2m_genes,
      ctrl         = n_ctrl,
      set.ident    = FALSE)


  so$Phase <- so_score$Phase[colnames(so)]
  rm(so_score); gc()

  so_g1 <- subset(so, subset = Phase == "G1")
  message(id, ": ", ncol(so_g1), " / ", ncol(so), " cells in G1 (",
          round(100 * ncol(so_g1) / ncol(so), 1), "%)")
  saveRDS(so_g1, file.path(target_dir, paste0(gsub("_", "-", id), ".rds")))

  rm(so_g1, so); gc()
  invisible(id)
}


# Call function
# ---------------------------------------------------
raw_data_path <- list.files(raw_data_dir, pattern = '\\.rds$', full.names = TRUE)
map(raw_data_path, process_cell_cycle)




# 2. Test the difference between G1 only and all phases 
# ---------------------------------------------------------

# new proccessing with G1 'ImmuneNoise/droplet/data/assembled_df_annotated_spleen_G1.tsv'
g1_only <- read_tsv('ImmuneNoise/droplet/data/assembled_df_annotated_spleen_G1.tsv')
# new processing with all phaases
all_phases <- read_tsv('ImmuneNoise/droplet/data/assembled_df_annotated_spleen_full_all_cell_cycle.tsv')
#



var_class <- "LVG"  

g1_genes <- g1_only |>
  filter(variability_class == var_class) |>
  mutate(cell_type = str_remove(cluster, "_\\d+$")) |>   # B_cell_3 -> B_cell
  distinct(unit_id, cell_type, gene) |>
  mutate(in_g1 = TRUE)

all_genes <- all_phases |>
  filter(variability_class == var_class) |>
  mutate(cell_type = str_remove(cluster, "_\\d+$")) |>
  distinct(unit_id, cell_type, gene) |>
  mutate(in_all = TRUE)

overlap_df <- full_join(g1_genes, all_genes, by = c("unit_id", "cell_type", "gene")) |>
  mutate(
    in_g1  = coalesce(in_g1,  FALSE),
    in_all = coalesce(in_all, FALSE),
    status = case_when(
      in_g1 & in_all ~ "Shared",
      in_g1          ~ "G1 only",
      TRUE           ~ "All phases only"
    ),
    # last level sits at 0%, so Shared is anchored on the left
    status = factor(status, levels = c("All phases only", "G1 only", "Shared"))
  ) |>
  count(unit_id, cell_type, status, name = "n_genes") |>
  complete(nesting(unit_id, cell_type), status, fill = list(n_genes = 0)) |>
  group_by(unit_id, cell_type) |>
  mutate(pct     = 100 * n_genes / sum(n_genes),
         n_total = sum(n_genes)) |>
  ungroup() |>
  mutate(
    age       = as.integer(str_extract(unit_id, "(?<=_)\\d+")),   # Spleen_3m_female -> 3
    sex       = str_extract(unit_id, "[^_]+$"),
    cell_type = str_replace_all(cell_type, "_", " ")
  )

# panels ordered by age, then sex
sample_levels <- overlap_df |>
  distinct(age, sex) |>
  arrange(age, sex) |>
  mutate(lab = paste0(age, " · ", sex)) |>
  pull(lab)

overlap_df <- overlap_df |>
  mutate(sample    = factor(paste0(age, " · ", sex), levels = sample_levels),
         cell_type = factor(cell_type, levels = rev(sort(unique(cell_type)))))

totals_df <- overlap_df |>
  distinct(sample, cell_type, n_total)

status_cols <- c("Shared"          = "#3B4A6B",
                 "G1 only"         = "#8CC5B6",
                 "All phases only" = "#ede480")

p_pct <- ggplot(overlap_df, aes(x = pct, y = cell_type, fill = status)) +
  geom_col(width = 0.75) +
  geom_text(data = totals_df,
            aes(x = 101.5, y = cell_type, label = n_total),
            inherit.aes = FALSE, hjust = 0, size = 5.5, colour = "grey35") +
  scale_fill_manual(values = status_cols,
                    breaks = c("Shared", "G1 only", "All phases only")) +
  scale_x_continuous(limits = c(0, 112), breaks = seq(0, 100, 25),
                     expand = c(0, 0), labels = \(x) paste0(x, "%")) +
  facet_grid(sample ~ ., scales = "free_y", space = "free_y") +
  labs(x = paste0("% of ", var_class, "s of both runs"),
       y = NULL, fill = NULL,
       title = paste0(var_class, " overlap: G1-only vs all phases")) +
  theme_minimal(base_size = 20) +
  theme(
    panel.grid.major.y   = element_blank(),
    panel.grid.minor     = element_blank(),
    panel.grid.major.x   = element_line(colour = "grey90"),
    strip.background     = element_rect(fill = "grey95", colour = NA),
    strip.text.y         = element_text(angle = 0, hjust = 0, face = "bold"),
    panel.spacing.y      = unit(1, "lines"),
    legend.position      = "top",
    legend.justification = "left",
    plot.title.position  = "plot"
  )

# height scales with the number of bars so they don't get squashed or stretched
n_rows <- nrow(distinct(overlap_df, sample, cell_type))

ggsave(paste0('ImmuneNoise/droplet/plots/regnoise_vs2/cell_cycle_', var_class, '_comparison.png'),
       p_pct, width = 14, height = 2.5 + 0.5 * n_rows, limitsize = FALSE)