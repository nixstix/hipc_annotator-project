# scRNA-seq Annotation Pipeline

A four-stage R pipeline for processing, clustering, and annotating single-cell RNA sequencing data, developed as part of the **HIPC Annotator Project**. Starting from a raw count matrix, the pipeline produces a per-cell type annotation file ready for submission.

---

## Pipeline overview

```
infection_study_04_unfiltered.rds
          │
          ▼
1_createSeurat.Rmd       → QC filtering, doublet removal
          │
          ▼  so_noDubs.rds
          │
2_clustering.Rmd         → HVG selection, PCA, UMAP, clustering
          │
          ▼  so_noDubs_clustered.rds
          │
3_findMarkers.Rmd        → Differential expression (one-vs-all)
          │
          ▼  DE_markers.tsv
          │
4_examineMarkers.Rmd     → AI annotation integration, submission file
          │
          ▼
     annotation.csv
```

---

## Requirements

### R version
R ≥ 4.2 recommended.

### R packages

| Package | Version | Install |
|---|---|---|
| Seurat | ≥ 5.0 | `install.packages("Seurat")` |
| scCustomize | ≥ 2.0 | `install.packages("scCustomize")` |
| DoubletFinder | ≥ 2.0 | `remotes::install_github("chris-mcginnis-ucsf/DoubletFinder")` |
| clustree | any | `install.packages("clustree")` |
| presto | any | `remotes::install_github("immunogenomics/presto")` |
| SCpubr | ≥ 2.0 | `install.packages("SCpubr")` |
| SeuratDisk | any | `remotes::install_github("mojaveazure/seurat-disk")` |
| zellkonverter | any | `BiocManager::install("zellkonverter")` |
| Matrix | any | `install.packages("Matrix")` |
| ggplot2 | any | `install.packages("ggplot2")` |
| tidyverse | any | `install.packages("tidyverse")` |

---

## Starting input

Two files are required before running the pipeline:

| File | Description |
|---|---|
| `*_unfiltered.rds` | Raw unfiltered Seurat object (gene × cell count matrix with metadata). Must include `subject_id` and `arm` columns in `@meta.data`. |
| `*_template.tsv` | Tab-separated file with a `cell_barcode` column listing all cell barcodes in the study. Used in stage 4 to ensure full coverage of the submission file. |

Place both files in the **parent directory** (`../`) relative to the script working directory.

---

## Usage

Run the notebooks in order. Each script saves its output to the working directory, which is read by the next script.

```r
# In RStudio, knit each notebook in sequence:
rmarkdown::render("1_createSeurat.Rmd")
rmarkdown::render("2_clustering.Rmd")
rmarkdown::render("3_findMarkers.Rmd")
# After AI annotation step (see below):
rmarkdown::render("4_examineMarkers.Rmd")
```

### AI annotation step (between scripts 3 and 4)

After running `3_findMarkers.Rmd`, the `DE_markers.tsv` output should be submitted to one or more LLMs for cell type annotation against a reference ontology. The pipeline expects two CSV files:

- `cluster_cell_type_annotations_claude.csv`
- `cluster_cell_type_annotations_gemini.csv`

Each file must contain at minimum a cluster number column and a cell type annotation column. Claude annotations are used as the primary source; Gemini annotations are retained for comparison.

---

## Outputs

| File | Description |
|---|---|
| `doublets.tsv` | Cell barcodes flagged as doublets by DoubletFinder |
| `so_noDubs.rds` | Filtered Seurat object (singlets only) |
| `so_noDubs_clustered.rds` | Seurat object with UMAP and cluster assignments |
| `DE_markers.tsv` | Per-cluster differentially expressed marker genes |
| `annotation.csv` | Final submission file: `cell_barcode`, `predicted_cell_type` |

Cells removed during QC are labelled `Low-Q` in the final annotation; confirmed doublets are labelled `Doublet`.

---

## Key parameters

| Parameter | Value | Location |
|---|---|---|
| MAD threshold for QC | 3 MADs | `1_createSeurat.Rmd` |
| Min genes per cell (floor) | 200 | `1_createSeurat.Rmd` |
| Max mitochondrial % | 15% | `1_createSeurat.Rmd` |
| Doublet rate assumption | 7.5% | `1_createSeurat.Rmd` |
| Number of HVGs | 2,000 | `2_clustering.Rmd` |
| PCs used | 1–20 | `2_clustering.Rmd` |
| Clustering resolutions tested | 0.4, 0.6, 0.8, 1.0, 1.2, 1.4 | `2_clustering.Rmd` |

