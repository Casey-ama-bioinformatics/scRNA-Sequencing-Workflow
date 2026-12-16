# Single-Cell RNA-seq Workflow: Aortoiliac Arteries, Diabetic (db/db) vs Wild-Type Mice

Casey K. Ho

## Introduction

This page documents the single-cell RNA sequencing (scRNA-seq) workflow used to characterize vascular and immune cell remodeling in the aortoiliac arteries of a diabetic mouse model of peripheral artery disease (PAD). Cells from db/db and wild-type (WT) male and female mice were profiled with 10x Genomics, and the analysis was done in R with Seurat. It follows the Book 46 analysis: quality control, clustering and cell type annotation, then a focused analysis of the endothelial cell (EC) clusters in male mice, including differential expression between db/db and WT and Gene Ontology (GO) enrichment.

The scripts this page is based on were written over several months (July to September 2025). Here they are merged into one ordered workflow. Parts of the original code that were repeated, superseded, or contained errors have been consolidated, and the changes are listed in the Notes at the end.

**Samples**

| Sample | Genotype | Sex |
|---|---|---|
| `dbmale` | db/db | male |
| `wtmale` | WT | male |
| `dbfemale` | db/db | female |
| `wtfemale` | WT | female |

**Workflow overview**

1. Load packages and define input files
2. Remove empty droplets and build Seurat objects
3. Quality control and filtering
4. Normalization, PCA, clustering, and UMAP (all samples)
5. Cell type annotation with marker genes
6. Subsetting endothelial and stromal clusters and reclustering
7. Male-only analysis
8. Endothelial subset: composition, markers, and expression by condition
9. Differential expression between db/db and WT within each EC cluster
10. GO enrichment and chord diagrams
11. Bar plot of cluster 2 endothelial genes

---

## 1. Load packages and define input files

The input is one 10x Genomics `.h5` file per sample (raw feature-barcode matrix). Run everything from the folder that contains these files, or change the paths below.

```r
library(Seurat)
library(DropletUtils)
library(Matrix)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

h5_files <- c(
  dbmale   = "dbmale.h5",
  wtmale   = "wtmale.h5",
  dbfemale = "dbfemale.h5",
  wtfemale = "wtfemale.h5"
)

male_samples <- c("dbmale", "wtmale")
```

## 2. Remove empty droplets and build Seurat objects

The raw matrix contains many droplets that hold only ambient RNA. `emptyDrops` from DropletUtils tests each barcode against the ambient profile, and barcodes with an FDR of 0.01 or lower are kept as cells. Each sample is then turned into a Seurat object, keeping genes detected in at least 3 cells and cells with at least 200 genes, and the four objects are merged. `add.cell.ids` prefixes each barcode with its sample name so that barcodes stay unique.

```r
build_sample <- function(h5_path, sample_name, fdr = 0.01) {
  raw_counts <- Read10X_h5(h5_path)

  set.seed(100)  # emptyDrops uses random sampling
  e.out <- emptyDrops(raw_counts)
  keep  <- which(e.out$FDR <= fdr & !is.na(e.out$FDR))
  message(sample_name, ": ", length(keep), " droplets retained as cells.")

  obj <- CreateSeuratObject(counts = raw_counts[, keep], project = sample_name,
                            min.cells = 3, min.features = 200)
  obj$sample <- sample_name
  obj
}

seurat_list <- Map(build_sample, h5_files, names(h5_files))

combined <- merge(seurat_list[[1]], y = seurat_list[-1],
                  add.cell.ids = names(seurat_list),
                  project = "merged_scRNAseq")

table(combined$sample)
saveRDS(combined, "combined_merged_raw.rds")   # merged, before QC filtering
```

## 3. Quality control and filtering

The percentage of mitochondrial reads (genes starting with `mt-` in mouse) is calculated for every cell. Cells are kept if they have more than 200 and fewer than 8,203 detected genes (to remove empty and doublet-like cells) and less than 15% mitochondrial reads (to remove dying cells). The number of cells per sample before and after filtering is compared to check that no sample lost an unusual fraction of its cells.

```r
combined[["percent.mt"]] <- PercentageFeatureSet(combined, pattern = "^mt-")
VlnPlot(combined, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

min_features <- 200
max_features <- 8203
max_mt       <- 15

combined <- subset(combined,
                   subset = nFeature_RNA > min_features &
                            nFeature_RNA < max_features &
                            percent.mt < max_mt)

saveRDS(combined, "combined_qc_filtered.rds")   # filtered, not yet normalized
```

Compare the cell counts before and after QC:

```r
pre_qc  <- sapply(seurat_list, ncol)
post_qc <- table(combined$sample)

cell_counts <- data.frame(
  Sample  = names(pre_qc),
  Pre_QC  = as.numeric(pre_qc),
  Post_QC = as.numeric(post_qc[names(pre_qc)])
) %>%
  mutate(Percent_Retained = round(100 * Post_QC / Pre_QC, 1))
print(cell_counts)

cell_counts %>%
  pivot_longer(c(Pre_QC, Post_QC), names_to = "Stage", values_to = "Cell_Count") %>%
  mutate(Stage = factor(Stage, levels = c("Pre_QC", "Post_QC"))) %>%
  ggplot(aes(x = Sample, y = Cell_Count, fill = Stage)) +
  geom_col(position = "dodge") +
  labs(title = "Cell counts per sample before and after QC",
       x = "Sample", y = "Number of cells") +
  theme_minimal()
```

## 4. Normalization, PCA, clustering, and UMAP (all samples)

The same processing is used for the full object, the male-only object, and the subsets, so it is wrapped in one function. The data is log-normalized, the 2,000 most variable genes are selected and scaled, and PCA is run on them. Cells are clustered in the first 15 principal components. A low clustering resolution (0.06) is used to get a small number of broad cell types. Cluster labels are renumbered to start at 1, and the UMAP is run with a fixed seed so that the layout can be reproduced.

The UMAP parameters (`min.dist`, `spread`) differ between stages and only affect how the plot looks, not the clusters.

```r
relabel_clusters_from_1 <- function(obj) {
  old <- levels(obj$seurat_clusters)
  old <- old[order(as.numeric(old))]
  new <- as.character(seq_along(old))
  obj$seurat_clusters <- factor(new[match(as.character(obj$seurat_clusters), old)],
                                levels = new)
  Idents(obj) <- "seurat_clusters"
  obj
}

process_and_cluster <- function(obj, resolution = 0.06, k_param = 20,
                                umap_min_dist = 0.3, umap_spread = 1,
                                dims = 1:15, seed = 1234) {
  obj <- NormalizeData(obj)
  obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)
  obj <- ScaleData(obj, features = VariableFeatures(obj))
  obj <- RunPCA(obj, features = VariableFeatures(obj), verbose = FALSE)
  obj <- FindNeighbors(obj, dims = dims, k.param = k_param)
  obj <- FindClusters(obj, resolution = resolution)
  set.seed(seed)
  obj <- RunUMAP(obj, dims = dims, min.dist = umap_min_dist, spread = umap_spread)
  relabel_clusters_from_1(obj)
}

combined <- process_and_cluster(combined, resolution = 0.06, k_param = 10,
                                umap_min_dist = 2, umap_spread = 15)
ElbowPlot(combined)   # check that 15 PCs is reasonable
```

Visualize the clusters and check that they are not driven by a single sample:

```r
DimPlot(combined, reduction = "umap", group.by = "seurat_clusters",
        label = TRUE, pt.size = 1, label.size = 6)
DimPlot(combined, group.by = "sample", pt.size = 0.5)

saveRDS(combined, "combined_seurat_object.rds")
```

## 5. Cell type annotation with marker genes

Clusters are annotated with canonical marker genes for the cell types expected in aortoiliac tissue and blood. A heatmap shows all markers across clusters, and violin plots show each cell type group separately. Marker genes that are not found in the data (for example human-specific genes) are dropped automatically.

```r
marker_list <- list(
  Endothelial     = c("Pecam1", "Vwf", "Cd34", "Eng", "Kdr", "Cldn5", "Tie1", "Esam", "Ecscr", "Mcam"),
  Fibroblast      = c("Pdgfra", "Pdgfrb", "Col1a1", "Dcn", "Lum", "Fap", "Thy1", "Acta2", "Vim", "Mfap5"),
  SmoothMuscle    = c("Tagln", "Myh11", "Cnn1", "Mylk", "Cald1", "Tpm1", "Lmod1", "Des", "Myocd"),
  Macrophage      = c("Cd68", "Cd14", "Cd163", "Lyz", "Msr1", "Mrc1", "Itgam", "Csf1r", "Marco", "C1qa"),
  Tcells          = c("Cd3d", "Cd3e", "Cd2", "Cd7", "Trac", "Il7r", "Cd5", "Cd28", "Lef1", "Ccr7"),
  Bcells          = c("Ms4a1", "Cd79a", "Cd79b", "Cd19", "Cd22", "Cd40", "Bank1", "Fcrl1", "Ighm", "Ighd"),
  NKcells         = c("Ncam1", "Klrd1", "Nkg7", "Gnly", "Prf1", "Gzmb", "Klrk1", "Fcgr3a", "Kir2dl1", "Il2rb"),
  Neutrophils     = c("S100a8", "S100a9", "Fcgr3b", "Ceacam8", "Elane", "Mpo", "Azu1", "Camp", "Cxcr2"),
  Erythroid       = c("Hbb", "Hba1", "Hba2", "Slc4a1", "Alas2", "Epb42", "Gypa", "Ank1", "Tfr2", "Rhag"),
  ErythRegulators = c("Gata1", "Klf1", "Ahsp", "Nfe2", "Slc25a37", "Fech", "Tfrc")
)
marker_list <- lapply(marker_list, intersect, rownames(combined))

Idents(combined) <- "seurat_clusters"
markers_to_plot  <- unlist(marker_list, use.names = FALSE)

# Markers are not always among the variable genes, so scale them in a temporary copy
DoHeatmap(ScaleData(combined, features = markers_to_plot),
          features = markers_to_plot, size = 3) +
  scale_fill_gradientn(colors = c("navy", "white", "firebrick3")) +
  theme(axis.text.y = element_text(size = 6),
        axis.text.x = element_text(angle = 90, hjust = 1)) +
  labs(title = "Heatmap of Marker Genes Across Clusters")

for (group_name in names(marker_list)) {
  genes <- marker_list[[group_name]]
  if (length(genes) == 0) next
  p <- VlnPlot(combined, features = genes, pt.size = 0.1, ncol = 5,
               group.by = "seurat_clusters") +
    plot_layout(guides = "collect") &
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          strip.text = element_text(size = 10))
  print(p)
  ggsave(paste0("violinplot_", group_name, ".png"), p, width = 12, height = 8, dpi = 300)
}
```

## 6. Subsetting endothelial and stromal clusters and reclustering

Clusters 3, 8, 9, and 10 contain the endothelial, smooth muscle, and stromal cells. They are extracted and reprocessed on their own so that the clustering is based only on variation within these cells. The old cluster labels are removed, and the original cluster is kept in `parent_cluster`.

```r
subset_and_recluster <- function(obj, clusters, ...) {
  Idents(obj) <- "seurat_clusters"
  sub <- subset(obj, idents = as.character(clusters))
  sub$parent_cluster  <- as.character(Idents(sub))
  sub$seurat_clusters <- NULL
  process_and_cluster(sub, ...)
}

subset_3_8_9_10 <- subset_and_recluster(combined, c(3, 8, 9, 10),
                                        resolution = 0.06, k_param = 10,
                                        umap_min_dist = 3, umap_spread = 10)

DimPlot(subset_3_8_9_10, reduction = "umap", label = TRUE, pt.size = 1, label.size = 6)
saveRDS(subset_3_8_9_10, "subset_clusters_3_8_9_10_reclustered.rds")
```

A smaller marker set (endothelial, stromal, smooth muscle, fibroblast) is used to annotate the subset. Each group is shown on the UMAP, and a heatmap shows the genes across cells grouped by cluster.

```r
sub_markers <- list(
  Endothelial = c("Pecam1", "Cdh5", "Cldn5", "Kdr"),
  Stromal     = c("Fn1", "Lgals3", "Myl9"),
  VSMCs       = c("Acta2", "Myh11", "Smtn"),
  Fibroblasts = c("Col1a1", "Col3a1", "Pdgfra", "Dcn", "Lama2")
)
sub_markers <- lapply(sub_markers, intersect, rownames(subset_3_8_9_10))

for (cell_type in names(sub_markers)) {
  genes <- sub_markers[[cell_type]]
  if (length(genes) == 0) { message("No valid genes found for ", cell_type); next }
  print(FeaturePlot(subset_3_8_9_10, features = genes, reduction = "umap",
                    pt.size = 1, order = TRUE, ncol = 2) +
          ggtitle(paste("UMAP: Markers for", cell_type)))
}
```

Heatmap with cells ordered by cluster (ComplexHeatmap):

```r
library(ComplexHeatmap)
library(circlize)

# Works with both Seurat v4 (slot) and v5 (layer)
get_expr <- function(obj, what = "data", assay = "RNA") {
  tryCatch(GetAssayData(obj, assay = assay, layer = what),
           error = function(e) GetAssayData(obj, assay = assay, slot = what))
}

counts_mat <- get_expr(subset_3_8_9_10, "counts")
sub_markers <- lapply(sub_markers, function(g) g[Matrix::rowSums(counts_mat[g, , drop = FALSE]) > 0])

grouped_genes   <- unlist(sub_markers, use.names = FALSE)
gene_cell_types <- setNames(rep(names(sub_markers), lengths(sub_markers)), grouped_genes)

expr_matrix      <- as.matrix(get_expr(subset_3_8_9_10, "data")[grouped_genes, ])
cell_clusters    <- subset_3_8_9_10$seurat_clusters
cell_order       <- order(cell_clusters)
expr_matrix      <- expr_matrix[, cell_order]
ordered_clusters <- cell_clusters[cell_order]

cluster_levels    <- sort(unique(ordered_clusters))
cluster_positions <- sapply(cluster_levels, function(cl) mean(which(ordered_clusters == cl)))

row_anno <- rowAnnotation(
  CellType = gene_cell_types[rownames(expr_matrix)],
  col = list(CellType = c(Endothelial = "skyblue", Stromal = "seagreen",
                          VSMCs = "orange", Fibroblasts = "pink"))
)
cluster_anno <- HeatmapAnnotation(
  Cluster = ordered_clusters,
  col = list(Cluster = setNames(rainbow(length(cluster_levels)), cluster_levels))
)

ht <- Heatmap(expr_matrix, name = "Expression",
              top_annotation = cluster_anno, left_annotation = row_anno,
              row_split = gene_cell_types[rownames(expr_matrix)],
              cluster_rows = FALSE, cluster_columns = FALSE,
              show_column_names = FALSE, column_title = "Cells grouped by Cluster",
              heatmap_legend_param = list(title = "Log-Normalized\nExpression"))
draw(ht)

decorate_heatmap_body("Expression", {
  for (i in seq_along(cluster_levels)) {
    grid.text(as.character(cluster_levels[i]),
              x = unit(cluster_positions[i] / ncol(expr_matrix), "npc"),
              y = unit(-1, "lines"), rot = 90, just = "right",
              gp = gpar(fontsize = 10, fontface = "bold"))
  }
})
```

## 7. Male-only analysis

The sex-specific analysis uses only the male samples (db/db vs WT). The QC-filtered object from step 3 is subset to the male samples and processed again, so that clusters reflect male cells only. Markers for each cluster are found with `FindAllMarkers`, and the top 10 per cluster are shown in a heatmap.

```r
combined_qc <- readRDS("combined_qc_filtered.rds")
seurat_obj_male <- subset(combined_qc, subset = sample %in% male_samples)
saveRDS(seurat_obj_male, "seurat_obj_male_only.rds")

seurat_obj_male <- process_and_cluster(seurat_obj_male, resolution = 0.06, k_param = 20,
                                       umap_min_dist = 0.3, umap_spread = 1)
ElbowPlot(seurat_obj_male)
DimPlot(seurat_obj_male, reduction = "umap", label = TRUE) + ggtitle("Male-only UMAP")

cluster_markers <- FindAllMarkers(seurat_obj_male, only.pos = TRUE,
                                  min.pct = 0.25, logfc.threshold = 0.25)
top_markers <- cluster_markers %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 10)
top_genes   <- intersect(unique(top_markers$gene), rownames(seurat_obj_male))

DoHeatmap(seurat_obj_male, features = top_genes, group.by = "seurat_clusters", size = 3) +
  theme(axis.text.y = element_text(size = 6),
        axis.text.x = element_text(angle = 45, hjust = 1))

saveRDS(seurat_obj_male, "seurat_obj_male_clustered.rds")
```

## 8. Endothelial subset: composition, markers, and expression by condition

Male clusters 3 and 4 contain the endothelial cells. They are extracted and reclustered into endothelial subclusters (`EC_male`). The bar plot shows how many cells from each sample fall into each subcluster, and `FindAllMarkers` gives the genes that define each subcluster. A `condition` column is added (db/db or WT), and the average expression per condition and subcluster is calculated for downstream plots.

> **Note:** The code that originally produced `subset_reclusters_male_3_4.rds` is not part of the scripts this page was built from. The step below is reconstructed from the file name, and the clustering settings are assumed to match the male-only settings. If you already have this object, load it with `readRDS()` instead and skip the `subset_and_recluster()` call.

```r
EC_male <- subset_and_recluster(seurat_obj_male, c(3, 4),
                                resolution = 0.06, k_param = 20,
                                umap_min_dist = 0.3, umap_spread = 1)
saveRDS(EC_male, "subset_reclusters_male_3_4.rds")

EC_male$cluster_id <- Idents(EC_male)
EC_male$condition  <- ifelse(EC_male$sample == "dbmale", "dbdb", "wtmale")
```

Cluster composition by sample:

```r
EC_male@meta.data %>%
  count(cluster = seurat_clusters, sample = orig.ident) %>%
  ggplot(aes(x = factor(cluster), y = n, fill = sample)) +
  geom_col() +
  labs(x = "Cluster", y = "Number of Cells", fill = "Sample") +
  theme_minimal()
```

Marker genes per subcluster:

```r
markers <- FindAllMarkers(EC_male, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
top10   <- markers %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 10) %>%
  pull(gene) %>% unique()

DoHeatmap(ScaleData(EC_male, features = top10), features = top10,
          size = 3, angle = 45) + NoLegend()
```

Average expression per condition and subcluster:

```r
avg_expr <- AverageExpression(EC_male, group.by = c("condition", "cluster_id"),
                              assays = "RNA")$RNA

expr_df <- as.data.frame(avg_expr) %>%
  tibble::rownames_to_column("gene") %>%
  pivot_longer(-gene, names_to = "condition_cluster", values_to = "avg_expr") %>%
  separate(condition_cluster, into = c("condition", "cluster"), sep = "_")
```

## 9. Differential expression between db/db and WT within each EC cluster

For each endothelial subcluster, db/db cells are compared with WT cells using `FindMarkers` (Wilcoxon test). Genes with an adjusted p-value below 0.05 are kept, and the result is written to `EC_sig_genes_wtmalevsdbmale.csv`, which the GO analysis and bar plot use as input.

> **Note:** The code that produced this table is not part of the scripts this page was built from. The step below is a reconstruction with assumed thresholds (`min.pct = 0.25`, `logfc.threshold = 0.25`, adjusted p < 0.05), and the direction of the comparison (db/db relative to WT) is also assumed. **Check it against how your existing CSV was made before relying on it, and keep your original CSV if it differs.**

```r
cluster_ids <- sort(unique(as.numeric(as.character(EC_male$cluster_id))))

ec_de <- lapply(cluster_ids, function(cl) {
  sub <- subset(EC_male, cells = colnames(EC_male)[as.character(EC_male$cluster_id) == as.character(cl)])
  Idents(sub) <- "condition"
  tryCatch({
    res <- FindMarkers(sub, ident.1 = "dbdb", ident.2 = "wtmale",
                       min.pct = 0.25, logfc.threshold = 0.25)
    res$gene    <- rownames(res)
    res$cluster <- cl
    res
  }, error = function(e) { message("Cluster ", cl, ": ", conditionMessage(e)); NULL })
})

sig_genes_df <- bind_rows(ec_de) %>% filter(p_val_adj < 0.05)
write.csv(sig_genes_df, "EC_sig_genes_wtmalevsdbmale.csv", row.names = FALSE)
```

## 10. GO enrichment and chord diagrams

For each endothelial subcluster, the differentially expressed genes are tested for enrichment of Biological Process GO terms with `clusterProfiler`, and the results are shown as chord diagrams that connect genes to GO terms or to broader functional categories. Three views were used, and they share the helper functions below:

- **Top GO terms:** the five most significant terms for the cluster, linked to their genes. Genes without a GO annotation go into a `NoGO` sector.
- **Manual functional groups:** genes assigned by hand to groups such as chaperones, ECM, and signaling.
- **GO term categories:** GO terms from the enrichment are assigned to 14 broader categories (for example cell cycle, inflammatory response) using keyword matching, for a defined set of genes of interest. This view also exports a gene-to-GO table.

```r
library(clusterProfiler)
library(org.Mm.eg.db)
library(circlize)
library(RColorBrewer)

sig_genes_df <- read.csv("EC_sig_genes_wtmalevsdbmale.csv", stringsAsFactors = FALSE)
clusters <- sort(unique(sig_genes_df$cluster))

# Genes of interest (signaling and heat shock / chaperone genes)
signaling_genes <- c("Pmepa1", "Rgs5", "Bcl6b", "Nrarp", "Srcap", "Arf6", "Gem", "Ist1",
                     "Maged2", "Slmap", "Tm4sf1", "Plk3", "Pde4c")
hsp_genes <- c("Hspa1a", "Hspa1b", "Hsp90aa1", "Hsp90ab1", "Hspb1", "Hsph1",
               "Dnaja1", "Dnajb4", "Ahsa2")
genes_of_interest <- c(signaling_genes, hsp_genes)

# SYMBOL -> ENTREZ mapping and BP enrichment; returns NULL if nothing maps or is enriched
run_go <- function(genes) {
  gene_map <- tryCatch(bitr(genes, fromType = "SYMBOL", toType = "ENTREZID",
                            OrgDb = org.Mm.eg.db), error = function(e) NULL)
  if (is.null(gene_map) || nrow(gene_map) == 0) return(NULL)
  ego <- tryCatch(enrichGO(gene = gene_map$ENTREZID, OrgDb = org.Mm.eg.db,
                           keyType = "ENTREZID", ont = "BP", readable = TRUE),
                  error = function(e) NULL)
  if (is.null(ego) || nrow(ego@result) == 0) return(NULL)
  list(gene_map = gene_map, ego = ego)
}

# Draw one chord diagram from a named list: term/category -> genes
draw_chord <- function(go2gene, title, gene_color = "grey",
                       legend_pos = "bottomright", label_cex = 0.6, legend_cex = 0.8) {
  go2gene <- go2gene[lengths(go2gene) > 0]
  if (length(go2gene) == 0) return(invisible(NULL))

  df <- data.frame(GO_term = rep(names(go2gene), lengths(go2gene)),
                   gene = unlist(go2gene), stringsAsFactors = FALSE)

  n_cats  <- length(go2gene)
  base    <- brewer.pal(max(3, min(12, n_cats)), "Set3")
  go_cols <- setNames(rep(base, length.out = n_cats), names(go2gene))
  genes   <- unique(df$gene)
  grid    <- c(go_cols, setNames(rep(gene_color, length(genes)), genes))

  circos.clear()
  chordDiagram(df, grid.col = grid, transparency = 0.4, annotationTrack = "grid")
  circos.trackPlotRegion(track.index = 1, bg.border = NA, panel.fun = function(x, y) {
    circos.text(mean(get.cell.meta.data("xlim")), get.cell.meta.data("ylim")[1] + 0.1,
                get.cell.meta.data("sector.index"),
                facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5), cex = label_cex)
  })
  par(xpd = NA)
  legend(legend_pos, legend = names(go2gene), fill = go_cols, cex = legend_cex, bty = "n")
  par(xpd = FALSE)
  title(title, cex.main = 1)
}

# Run a plotting function for every cluster into one multi-page PDF
plot_by_cluster <- function(file, fun) {
  pdf(file, width = 9, height = 9)
  for (cl in clusters) {
    genes <- unique(na.omit(as.character(sig_genes_df$gene[sig_genes_df$cluster == cl])))
    if (length(genes) > 0) fun(cl, genes)
  }
  dev.off()
}
```

**View 1: Top GO terms.** Set `gene_subset` to `signaling_genes` to reproduce the signaling-only version.

```r
chord_top_terms <- function(cl, genes, gene_subset = NULL, top_n = 5) {
  if (!is.null(gene_subset)) genes <- intersect(genes, gene_subset)
  if (length(genes) == 0) return(invisible(NULL))
  go <- run_go(genes)
  if (is.null(go)) return(invisible(NULL))

  top_go  <- go$ego@result[seq_len(min(top_n, nrow(go$ego@result))), ]
  go2gene <- setNames(strsplit(top_go$geneID, "/"), top_go$Description)

  if (is.null(gene_subset)) {
    unmapped <- setdiff(genes, go$gene_map$SYMBOL)
    if (length(unmapped) > 0) go2gene[["NoGO"]] <- unmapped
  } else {
    go2gene <- lapply(go2gene, intersect, genes)   # keep only the genes of interest
  }
  draw_chord(go2gene, paste("Cluster", cl, "- GO Chord Diagram"))
}

plot_by_cluster("EC_GO_chord_top_terms.pdf",
                function(cl, genes) chord_top_terms(cl, genes))
plot_by_cluster("EC_GO_chord_signaling_genes.pdf",
                function(cl, genes) chord_top_terms(cl, genes, gene_subset = signaling_genes))
```

**View 2: Manual functional groups.**

```r
gene_groups <- list(
  "HSP / Chaperones" = hsp_genes,
  "ECM / Matrix" = c("Col4a1", "Mgp", "Itga5"),
  "Cytoskeleton / Microtubules & Actin" = c("Tubb6", "Actn4", "Enah", "Filip1", "Myom1", "Rnd3", "Nckap5l", "Cap2"),
  "Signaling / Kinases / GTPases" = signaling_genes,
  "Transcription / Chromatin / RNA" = c("Et14", "H3f3b", "Polr2a", "Id4", "Raly", "Rsrp1", "Myocd"),
  "Mitochondrial / Metabolism / ETC" = c("Lars2", "Mrpl57", "mt-Nd4l", "Cox20"),
  "Membrane / Transporters" = c("Ost4", "Slco1c1"),
  "Immune / Cytokine / Checkpoint" = c("Ctla2a", "Il31ra", "Milr1", "Cd200"),
  "Reproduction / Meiosis" = c("Tex14"),
  "Unknown / Predicted" = c("Gm3336", "6030407O03Rik", "Gm26802", "4930523C07Rik", "8430419K02Rik")
)

chord_manual_groups <- function(cl, genes) {
  mappable <- tryCatch(bitr(genes, fromType = "SYMBOL", toType = "ENTREZID",
                            OrgDb = org.Mm.eg.db)$SYMBOL, error = function(e) character(0))
  go2gene <- lapply(gene_groups, intersect, mappable)
  draw_chord(go2gene, paste("Cluster", cl, "- Functional Group Chord Diagram"))
}

plot_by_cluster("EC_GO_chord_functional_groups.pdf", chord_manual_groups)
```

**View 3: GO term categories.** Each enriched GO term is assigned to the first category whose keywords match its description. Terms that match no category are left out, and heat shock genes are always added to the chaperone category. The gene-to-GO table is written once, after all clusters are done.

```r
go_category_map <- list(
  "Chaperones / Stress Response" = c(
    "protein folding", "chaperone mediated", "response to stress", "heat shock protein",
    "protein refolding", "response to heat", "response to temperature stimulus",
    "response to unfolded protein", "response to topologically incorrect protein",
    "cellular response to heat"),
  "Cytoskeleton / Cell Projection" = c(
    "actin cytoskeleton organization", "microtubule-based process", "cell junction organization",
    "cell morphogenesis", "cell projection organization", "cell junction disassembly",
    "filopodium assembly", "ruffle assembly", "actin filament polymerization"),
  "Metabolism / Mitochondria / Carbohydrate" = c(
    "oxidative phosphorylation", "ATP metabolic process", "mitochondrion organization",
    "energy derivation by oxidation of organic compounds", "cellular response to hexose stimulus",
    "cellular response to monosaccharide stimulus", "cellular response to carbohydrate stimulus",
    "response to hexose", "response to monosaccharide", "response to carbohydrate",
    "carbohydrate homeostasis"),
  "Transcription / Chromatin / Nuclear" = c(
    "gene expression", "chromatin organization", "RNA metabolic process", "transcription regulation",
    "nuclear chromosome segregation", "chromosome segregation", "ribonucleoprotein complex biogenesis"),
  "Cell Cycle / Division / Proliferation / Cytokinesis" = c(
    "cell cycle", "DNA replication", "regulation of cell proliferation", "mitotic cell cycle",
    "positive regulation of cell size", "regulation of cell size",
    "negative regulation of cell growth", "negative regulation of growth",
    "regulation of cell growth", "positive regulation of cell growth", "cytokinesis",
    "mitotic cytokinetic process", "cytokinetic process", "regulation of cytokinesis",
    "mitotic cytokinesis", "cytoskeleton-dependent cytokinesis", "regulation of cell division",
    "positive regulation of mitotic cytokinesis", "mitotic G1/S transition checkpoint signaling",
    "regulation of mitotic cytokinesis", "positive regulation of cytokinesis",
    "positive regulation of cell division", "metaphase chromosome alignment",
    "mitotic spindle organization", "microtubule cytoskeleton organization involved in mitosis"),
  "ECM / Matrix / Adhesion" = c(
    "extracellular matrix organization", "collagen fibril organization", "cell adhesion",
    "positive regulation of supramolecular fiber organization",
    "regulation of supramolecular fiber organization"),
  "Hormones / Peptides / Nitric Oxide" = c(
    "hormone activity", "peptide hormone secretion", "neuropeptide signaling pathway",
    "regulation of hormone levels", "positive regulation of nitric oxide biosynthetic process",
    "regulation of nitric oxide biosynthetic process"),
  "Transport / Vesicle / Secretion" = c(
    "transmembrane transport", "ion transport", "vesicle-mediated transport", "protein localization",
    "endocytosis", "exocytosis", "regulation of protein secretion", "protein secretion",
    "negative regulation of protein secretion", "negative regulation of secretion by cell",
    "negative regulation of secretion"),
  "Protein Modification / Polymerization / Stability" = c(
    "regulation of protein ubiquitination", "negative regulation of protein ubiquitination",
    "regulation of protein modification by small protein conjugation or removal",
    "negative regulation of protein modification by small protein conjugation or removal",
    "regulation of post-translational protein modification",
    "negative regulation of post-translational protein modification",
    "negative regulation of protein modification process",
    "positive regulation of protein polymerization", "regulation of protein polymerization",
    "protein polymerization", "positive regulation of protein-containing complex assembly",
    "regulation of protein-containing complex assembly", "protein stabilization",
    "inclusion body assembly"),
  "Kinase / SMAD / Signal Regulation" = c(
    "negative regulation of protein kinase activity", "negative regulation of kinase activity",
    "regulation of protein kinase activity", "negative regulation of phosphorylation",
    "negative regulation of SMAD protein signal transduction",
    "regulation of SMAD protein signal transduction", "SMAD protein signal transduction"),
  "Autophagy / Organelle Maintenance" = c(
    "regulation of cellular component size", "regulation of organelle assembly",
    "membraneless organelle assembly",
    "regulation of cellular response to transforming growth factor beta stimulus",
    "cellular response to transforming growth factor beta stimulus",
    "response to transforming growth factor beta", "chaperone-mediated autophagy"),
  "Membrane / Electrophysiology" = c(
    "membrane depolarization during action potential", "membrane depolarization",
    "regulation of membrane depolarization", "action potential", "regulation of cation channel activity"),
  "Inflammatory Response" = c(
    "response to cytokine", "inflammatory response", "positive regulation of leukocyte activation",
    "regulation of leukocyte differentiation", "interleukin-1 production", "interleukin-6 production",
    "interleukin-8 production", "cytokine-mediated signaling pathway",
    "tumor necrosis factor-mediated signaling pathway",
    "positive regulation of response to biotic stimulus"),
  "Apoptotic Process" = c(
    "hepatocyte apoptotic process", "myeloid cell apoptotic process", "epithelial cell apoptotic process",
    "intrinsic apoptotic signaling pathway", "extrinsic apoptotic signaling pathway")
)

assign_category <- function(term) {
  for (cat in names(go_category_map)) {
    if (any(vapply(go_category_map[[cat]], grepl, logical(1), x = term, ignore.case = TRUE)))
      return(cat)
  }
  "Other"
}

gene2go_rows <- list()   # collected for export

chord_categories <- function(cl, genes) {
  interest <- intersect(genes, genes_of_interest)
  if (length(interest) == 0) return(invisible(NULL))
  go <- run_go(interest)
  if (is.null(go)) return(invisible(NULL))

  mappable <- intersect(interest, go$gene_map$SYMBOL)
  ego_df <- go$ego@result %>%
    mutate(Category = vapply(Description, assign_category, character(1))) %>%
    filter(Category != "Other") %>%
    arrange(p.adjust)

  # Gene <-> term table (top 10 terms per gene, or "Not enriched")
  pairs <- ego_df %>% select(Description, geneID, p.adjust, Category) %>%
    separate_rows(geneID, sep = "/")
  for (g in mappable) {
    hit <- head(pairs[pairs$geneID == g, ], 10)
    gene2go_rows[[length(gene2go_rows) + 1]] <<- if (nrow(hit) > 0) {
      data.frame(Cluster = cl, Gene = g, GO_Term = hit$Description,
                 Category = hit$Category, p_adjust = hit$p.adjust)
    } else {
      data.frame(Cluster = cl, Gene = g, GO_Term = "Not enriched",
                 Category = NA, p_adjust = NA)
    }
  }

  # Category -> genes, limited to the genes of interest in this cluster
  go2gene <- split(ego_df$geneID, ego_df$Category)
  go2gene <- lapply(go2gene, function(x) intersect(unique(unlist(strsplit(x, "/"))), mappable))

  # Heat shock genes are always shown under chaperones
  hsp_here <- intersect(mappable, hsp_genes)
  if (length(hsp_here) > 0) {
    chap <- "Chaperones / Stress Response"
    go2gene[[chap]] <- unique(c(go2gene[[chap]], hsp_here))
  }
  draw_chord(go2gene, paste("Cluster", cl, "- Grouped GO Chord Diagram"),
             gene_color = "lightblue", legend_pos = "topright")
}

plot_by_cluster("EC_GO_chord_categories.pdf", chord_categories)

write.csv(bind_rows(gene2go_rows), "EC_Cluster_Gene_GO_top10_withCategories.csv",
          row.names = FALSE)
```

Terms that land in the `Other` category are dropped from the plots. To see which terms are not covered by the category map, print `go$ego@result$Description[vapply(go$ego@result$Description, assign_category, character(1)) == "Other"]` inside `chord_categories()`.

## 11. Bar plot of cluster 2 endothelial genes

The seven cluster 2 genes that have a known function are grouped by hand (cytokinesis, chromosome organization, leukocyte differentiation, inflammatory response, and not enriched) and plotted by log2 fold change. Genes are ordered by group, with the not-enriched genes last.

```r
de_data <- read.csv("EC_sig_genes_wtmalevsdbmale.csv", stringsAsFactors = FALSE)
cluster_col <- intersect(c("cluster", "Cluster"), colnames(de_data))[1]

custom_groups <- data.frame(
  gene  = c("Plk3", "Arf6", "Ist1", "Gem", "Nrarp", "Bcl6b", "Srcap"),
  Group = c(rep("Cytokinesis", 3), "Chromosome organization",
            "Leukocyte differentiation", "Inflammatory response", "Not enriched")
)

group_colors <- c("Cytokinesis" = "#FBB4AE",
                  "Chromosome organization" = "#CAB2D6",
                  "Leukocyte differentiation" = "#A6CEE3",
                  "Inflammatory response" = "#B3E2CD",
                  "Not enriched" = "grey80")

plot_data <- de_data %>%
  filter(.data[[cluster_col]] == 2) %>%            # cluster 2 only
  inner_join(custom_groups, by = "gene")

ordered <- bind_rows(
  plot_data %>% filter(Group != "Not enriched") %>% arrange(Group, avg_log2FC),
  plot_data %>% filter(Group == "Not enriched") %>% arrange(avg_log2FC)
) %>% mutate(gene = factor(gene, levels = unique(gene)))

p <- ggplot(ordered, aes(x = gene, y = avg_log2FC, fill = Group)) +
  geom_col(width = 0.7, color = "black") +
  scale_fill_manual(values = group_colors) +
  theme_minimal(base_size = 12) +
  labs(title = "Cluster 2 Endothelial Genes Grouped by Function",
       x = "Gene", y = "Log2 Fold Change", fill = "Group") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        panel.grid = element_blank(), panel.border = element_blank(),
        axis.line = element_line(color = "black"))

ggsave("EC_cluster2_endothelial_customGroups_barplot.pdf", p, width = 10, height = 6)
```

---

## Notes

**Changes from the original scripts**

- **Subset reclustering bug fixed.** In the original `07162025Analysis.R`, the reclustering of clusters 3, 8, 9, and 10 called `FindNeighbors`, `FindClusters`, and `RunUMAP` on `combined` (the full object) instead of the subset, and the second copy of the block also normalized the wrong object. The saved `subset_clusters_3_8_9_10_reclustered.rds` and `subset45_clusters_3_8_9_10_reclustered.rds` files may therefore really be the full object. Rerun step 6 and compare, because the subset UMAP and cluster numbers can change.
- **Duplicate code merged.** The two identical subset blocks ("paper 46" and "paper 45") are now one subset with two marker sets. The male QC script and the long `##STEP 1` text file were copies of the other scripts and are covered by steps 2 to 10. Five GO chord variants became three views that share the same helper functions; the 9-category map was replaced by the 14-category map that contains it.
- **Clustering settings kept as in the original,** and gathered in the `process_and_cluster()` calls. The seed for `emptyDrops` and the UMAP seed are now set everywhere.
- **Cell barcodes** now get the sample prefix once. The original added it twice (for example `dbmale_dbmale_AAAC...`).
- **Marker heatmaps** now scale the plotted genes in a temporary copy, because markers that are not among the 2,000 variable genes would otherwise be missing from the heatmap.
- **Bar plot cluster filter.** The original only filtered to cluster 2 when the column was named `Cluster`, but the GO scripts use `cluster`. The filter now works with either name, which can change the plot if the CSV has these genes in other clusters.
- **No hard-coded paths.** All files are read from and written to the working directory.

**Steps with no original code (reconstructed, check before use)**

1. `seurat_obj_male_only.rds`: rebuilt by subsetting the QC-filtered object to the male samples (step 7).
2. `subset_reclusters_male_3_4.rds`: rebuilt from the file name, with assumed clustering settings (step 8).
3. `EC_sig_genes_wtmalevsdbmale.csv`: rebuilt with assumed thresholds and direction (step 9).

**Before sharing**

This workflow describes unpublished lab data (the manuscript is under review). Get your PI's approval before posting this page or any of the data or objects publicly.

**Seurat version**

The code uses functions that work in Seurat v4 and v5. In v5, `merge()` keeps one data layer per sample. If you want a single joined layer for normalization and variable gene selection, run `combined <- JoinLayers(combined)` after merging, but this can change the variable genes compared with earlier results.
