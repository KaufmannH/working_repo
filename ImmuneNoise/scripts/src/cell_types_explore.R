

raw_data_dir     <- '/home/hkaufm49/analyses/Regnoise_vs2/data/rawdata/Spleen'

suppressMessages(library(Seurat))

files <- c("Spleen-3m-female.rds", "Spleen-3m-male.rds")

for (f in files) {
  so <- readRDS(file.path(raw_data_dir, f))
  counts <- sort(table(droplevels(so$cell_ontology_class)), decreasing = TRUE)
  cat("\n====", f, "(", ncol(so), "cells ) ====\n")
  print(as.data.frame(counts, responseName = "n_cells"), row.names = FALSE)
}
