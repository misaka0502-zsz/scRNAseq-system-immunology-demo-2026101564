# ============================================================
# 01_create_seurat_object.R
# Load 10X Genomics scRNA-seq data and create a Seurat object
# ============================================================

library(Seurat)
library(ggplot2)

# 1. Set input and output paths
input_dir <- "data/raw/filtered_feature_bc_matrix"
output_dir <- "results/objects"

dir.create("results/objects", recursive = TRUE, showWarnings = FALSE)

# 2. Read 10X data
counts <- Read10X(data.dir = input_dir)

# 3. Create Seurat object
seurat_obj <- CreateSeuratObject(
  counts = counts,
  project = "scRNAseq_system_immunology_demo",
  min.cells = 3,
  min.features = 200
)

# 4. Add sample metadata (optional)
metadata_file <- "data/metadata/sample_metadata.csv"
if (file.exists(metadata_file)) {
  metadata <- read.csv(metadata_file, stringsAsFactors = FALSE)
  # Add metadata manually when matching sample information is available
  # Example:
  # seurat_obj$group <- metadata$group[match(colnames(seurat_obj), metadata$sample_id)]
}

# 5. Inspect object
print(seurat_obj)
head(colnames(seurat_obj))
head(rownames(seurat_obj))

# 6. Save object
saveRDS(
  seurat_obj,
  file = file.path(output_dir, "01_raw_seurat_object.rds")
)

# 7. Session information
sessionInfo()
