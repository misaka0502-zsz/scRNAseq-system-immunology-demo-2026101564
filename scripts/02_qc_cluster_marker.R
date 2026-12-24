# ============================================================
# 02_qc_cluster_marker.R
# QC, normalization, clustering, UMAP and marker analysis
# ============================================================

library(Seurat)
library(ggplot2)
library(dplyr)

# 1. Read the raw Seurat object
seurat_obj <- readRDS("results/objects/01_raw_seurat_object.rds")

# 2. Calculate mitochondrial gene percentage
seurat_obj[["percent.mt"]] <- PercentageFeatureSet(
  object = seurat_obj,
  pattern = "^MT-"
)

# 3. Quality control before filtering
dir.create("figures/figure1", recursive = TRUE, showWarnings = FALSE)

pdf("figures/figure1/QC_violin_before_filtering.pdf", width = 8, height = 6)
VlnPlot(
  seurat_obj,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
  ncol = 3
)
dev.off()

# 4. Filter low-quality cells
# revision_1: use a stricter mitochondrial filtering threshold
seurat_obj <- subset(
  seurat_obj,
  subset = nFeature_RNA > 200 &
    nFeature_RNA < 6000 &
    percent.mt < 10
)

# 5. Normalize data
seurat_obj <- NormalizeData(
  seurat_obj,
  normalization.method = "LogNormalize",
  scale.factor = 10000
)

# 6. Find variable features
seurat_obj <- FindVariableFeatures(
  seurat_obj,
  selection.method = "vst",
  nfeatures = 2000
)

# 7. Scale data
seurat_obj <- ScaleData(seurat_obj)

# 8. PCA
seurat_obj <- RunPCA(
  seurat_obj,
  features = VariableFeatures(seurat_obj),
  npcs = 30
)

# 9. Clustering
seurat_obj <- FindNeighbors(
  seurat_obj,
  dims = 1:20
)

seurat_obj <- FindClusters(
  seurat_obj,
  resolution = 0.5
)

# 10. UMAP
seurat_obj <- RunUMAP(
  seurat_obj,
  dims = 1:20
)

# 11. Save processed object
saveRDS(
  seurat_obj,
  file = "results/objects/02_processed_seurat_object.rds"
)

# 12. UMAP visualization
pdf("figures/figure1/UMAP_clusters.pdf", width = 7, height = 6)
DimPlot(
  seurat_obj,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE
)
dev.off()

# 13. Marker gene analysis
cluster_markers <- FindAllMarkers(
  seurat_obj,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

write.csv(
  cluster_markers,
  file = "results/tables/cluster_markers.csv",
  row.names = FALSE
)

# 14. Top 10 markers per cluster
top10_markers <- cluster_markers %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC)) %>%
  slice_head(n = 10) %>%
  ungroup()

write.csv(
  top10_markers,
  file = "results/tables/top10_cluster_markers.csv",
  row.names = FALSE
)

# 15. Marker dot plot
marker_genes <- c(
  "CD3D", "CD3E", "CD4", "CD8A", "NKG7",
  "MS4A1", "CD79A", "CD14", "LYZ", "FCGR3A"
)

pdf("figures/figure1/marker_dotplot.pdf", width = 10, height = 6)
DotPlot(
  seurat_obj,
  features = marker_genes
) + RotatedAxis()
dev.off()

# 16. Feature plots for selected markers
pdf("figures/figure1/featureplot_marker_genes.pdf", width = 10, height = 8)
FeaturePlot(
  seurat_obj,
  features = c("CD3D", "MS4A1", "CD14", "NKG7"),
  ncol = 2
)
dev.off()

# 17. Save session information
sessionInfo()
