
# merge TMS data to one csv
# add cluster id and number of cells in each cluster


# load data
#gene_expression_data <- read_tsv('ImmuneNoise/droplet/data/assembled_df_annotated_spleen_full.tsv')
gene_expression_data <- read_tsv('droplet/data/assembled_df_annotated_all_mac_tissues.tsv')
head(gene_expression_data)


# rename cols
df_arranged <- gene_expression_data |>
    mutate(cluster_id = paste0(unit_id, "_", cluster)) |>
    mutate(age = str_remove(unit_id, "^[^_]+_")) |>
    mutate(tissue = sub("_.*$", "", unit_id)) |>
    mutate(cell_type = str_remove(cluster, "_\\d+$")) |>
    rename( gmean = mean_expr) |>
    relocate(gene, gmean, cluster_id, cell_type, tissue, age, res_var, hvg, lvg)

# optional: filter age and cell type
df_arranged <- df_arranged |>
    filter(str_detect(age, "3m")) |>
    filter(cell_type %in% c('macrophage', 'alveolar_macrophage'))
unique(df_arranged$tissue)
print("Df is done.")


# write combined df to a csv
saveRDS(df_arranged, 'droplet/data/combined_data.rds')
print("ImmuneNoise/Saved df to data.")



