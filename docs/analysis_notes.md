# Analysis notes

## Project

scRNAseq-system-immunology-demo-2026101564

## QC parameters (initial version)

- `min.cells = 3`
- `min.features = 200`
- `nFeature_RNA > 200`
- `nFeature_RNA < 6000`
- `percent.mt < 15`

## QC parameters (revision_1)

In the `revision_1` branch, the mitochondrial threshold is changed to:

- `percent.mt < 10`

The revision branch is used to compare a stricter mitochondrial filtering threshold with the stable `main` version.

## Normalization and clustering

- `LogNormalize`
- `scale.factor = 10000`
- `FindVariableFeatures`: `vst`, `nfeatures = 2000`
- `RunPCA`: `npcs = 30`
- `FindNeighbors`: `dims = 1:20`
- `FindClusters`: `resolution = 0.5`
- `RunUMAP`: `dims = 1:20`

## Marker analysis

- `FindAllMarkers`: `only.pos = TRUE`, `min.pct = 0.25`, `logfc.threshold = 0.25`
- Top 10 markers per cluster are saved to `results/tables/top10_cluster_markers.csv`.

## Notes

These parameters should be adjusted according to the actual dataset and research question.

Large sequencing data and large Seurat objects should not be uploaded to GitHub.

## Version control

- `main`: stable initial workflow.
- `revision_1`: revision branch with `percent.mt < 10`.

The workflow is managed with Git commits, so each modification can be traced.
