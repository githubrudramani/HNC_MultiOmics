# =============================================================================
# DIFFERENTIAL EXPRESSION ANALYSIS WITH HEATMAP, PCA, AND GSEA
# =============================================================================

# Load libraries
library("Hmisc")
library(tidyverse)
library(limma) 
library(edgeR)
library(plotly) 
library(cowplot)
library(ggplot2)
library(ggpubr)
library(lme4)
library(car)
library(pheatmap)
library(RColorBrewer)
library(clusterProfiler)
library(org.Mm.eg.db)  # Mouse annotation database
library(enrichplot)
library(DOSE)
library(ggrepel)  # For volcano plot labels
rm(list=ls())

setwd("~/work/essential/Limesand_multiomics/Reproducible/")
# Create directory structure
dir.create("Jan11_2026/plots/RNA", recursive = TRUE, showWarnings = FALSE)
dir.create("Jan11_2026/data/RNA", recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# 1. READ DATA AND PREPROCESSING
# =============================================================================

# Read the gene data
rna <- read.csv("data/rawCount_removed_outlier.csv", row.names = 1)
meta <- read.csv("data/meta.csv", row.names = 1)
meta <- meta[colnames(rna), , drop = FALSE]
# Note that the figures and data used in paper did not remove any outlier
#view(head(rna))
# Check if column names match
any(colnames(rna) == row.names(meta))
identical(colnames(rna), rownames(meta))

# Filter low count genes
dim(rna)
keep <- rowSums(rna > 5) > 5  # At least 5 samples with count > 5
f <- rna[keep, ]
dim(f)

# =============================================================================
# 2. DIFFERENTIAL EXPRESSION ANALYSIS
# =============================================================================

# Design matrix
sample <- factor(meta$sample, levels = c("UT", "D3", "D14", "D30"))
design <- model.matrix(~ 0 + sample)
colnames(design) <- levels(sample)
colnames(design)

# Create DGEList and normalize
myDGEList <- DGEList(f)
myDGEList.norm <- calcNormFactors(myDGEList, method = "TMM")
v.DEGList.norm <- voom(myDGEList.norm, design, plot = FALSE)

# Fit linear model
fit <- lmFit(v.DEGList.norm, design)

# Create contrast matrix
contrast.matrix <- makeContrasts(
  #Treatment_vs_UT = (D3 + D14 + D30)/3 - UT,
  D3vsUT = D3 - UT,
  D14vsUT = D14 - UT,
  D30vsUT = D30 - UT,
  #D30vsD14 = D30 - D14,
  #D30vsD3 = D30 - D3,
  #D14vsD3 = D14 - D3,
  levels = design)

fits <- contrasts.fit(fit, contrast.matrix)
ebFit <- eBayes(fits)

# =============================================================================
# 3. EXTRACT SIGNIFICANT GENES AND SAVE
# =============================================================================

sig_genes <- c()
all_sig_list <- list()

for (cof in colnames(ebFit$coefficients)) {
  print(paste("Processing:", cof))
  myTopHits <- topTable(ebFit, adjust = "BH", coef = cof, 
                        number = 18000, sort.by = "logFC")
  
  # Filter significant genes
  genes <- myTopHits %>% 
    filter(adj.P.Val <= 0.05 & abs(logFC) > 1)
  
  write.csv(genes, paste0("Jan11_2026/data/RNA/", cof, "_sig.csv"))

  gene_names <- rownames(genes)
  sig_genes <- append(sig_genes, gene_names)
  all_sig_list[[cof]] <- gene_names
  
  print(paste("Significant genes:", length(gene_names)))
}

# Get unique significant genes
sig_genes_unique <- unique(sig_genes)
print(paste("Total unique significant genes:", length(sig_genes_unique)))

# Save normalized data
norm <- v.DEGList.norm$E
write.csv(norm, "Jan11_2026/data/RNA/rna_normalized.csv")

# ============================================
# Option 2: ggvenn (modern ggplot2 style)
# ============================================
p <- ggvenn(
  all_sig_list,
  fill_color = c("#E41A1C", "#377EB8", "#4DAF4A"),
  stroke_size = 0.5,
  set_name_size = 5,
  text_size = 5
) +
  ggtitle("Significant Genes Overlap (adj.P.Val ≤ 0.05, |logFC| > 1)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))

print(p)

# Save ggvenn plot
ggsave("Jan11_2026/plots//RNA/venn_diagram_ggvenn.pdf", 
       plot = p, width = 6, height = 6)

# =============================================================================
# 4. SAVE ALL STATISTICS
# =============================================================================

for (cof in colnames(ebFit$coefficients)) {
  print(cof)
  myTopHits <- topTable(ebFit, adjust = "BH", coef = cof, 
                        number = 18000, sort.by = "logFC")
  write.csv(myTopHits, paste0("Jan11_2026/data/RNA/", cof, ".csv"))
}

# =============================================================================
# 5. PCA PLOT
# =============================================================================

# Perform PCA on normalized data
pca_data <- prcomp(t(norm), scale. = TRUE)

# Extract PC scores
pca_scores <- as.data.frame(pca_data$x)
pca_scores$sample <- meta$sample

# Calculate variance explained
variance_explained <- round(100 * pca_data$sdev^2 / sum(pca_data$sdev^2), 1)

pca_scores$sample <- factor(
  pca_scores$sample,
  levels = c("UT", "D3", "D14", "D30")
)

# Create PCA plot
pca_plot <- ggplot(pca_scores, aes(x = PC1, y = PC2, color = sample, fill = sample)) +
  geom_point(size = 4, alpha = 0.8) +
  stat_ellipse(aes(color = sample), level = 0.95, size = 1, type = "norm") +
  scale_color_manual(values = c(
    UT  = "#F8766D",
    D3  = "#7CAE00",
    D14 = "#00BFC4",
    D30 = "#C77CFF"
  )) +
  scale_fill_manual(values = c(
    UT  = "#F8766D",
    D3  = "#7CAE00",
    D14 = "#00BFC4",
    D30 = "#C77CFF"
  )) +
  labs(
    x = paste0("PC1 (", variance_explained[1], "%)"),
    y = paste0("PC2 (", variance_explained[2], "%)"),
    color = "sample",
    fill  = "sample"
  ) +
  theme_bw() +
  theme(
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_line(color = "grey95"),
    legend.position  = "right",
    legend.title     = element_text(face = "bold"),
    axis.title       = element_text(face = "bold", size = 12),
    plot.background  = element_rect(fill = "grey95")
  )

pca_plot
ggsave("Jan11_2026/plots/RNA/PCA_plot.pdf", pca_plot, width = 4, height = 3)

# Save PCA data
#write.csv(pca_scores, "Jan11_2026/data/RNA/PCA_scores.csv")
#write.csv(data.frame(PC = paste0("PC", 1:length(variance_explained)),
          #            Variance_Explained = variance_explained),
          # "Jan11_2026/data/RNA/PCA_variance_explained.csv", row.names = FALSE)

# =============================================================================
# 6. HEATMAP OF ALL NORMALIZED GENES - MATCHING YOUR IMAGE STYLE
# =============================================================================

# Get all normalized counts
norm_all <- norm

# Scale the data for better visualization (z-score by row)
norm_all_scaled <- t(scale(t(norm_all)))

# Prepare annotation data
annotation_col <- data.frame(
  sample = meta$sample,
  row.names = rownames(meta)
)

# Define colors matching your image
ann_colors <- list(
  sample = c(UT = "#7CAE00", D3 = "#F8766D", 
             D14 = "#00BFC4", D30 = "#C77CFF")
)

# Create heatmap matching your image style
dev.off()


annotation_col$sample <- factor(
  annotation_col$sample,
  levels = c("UT", "D3", "D14", "D30")
)

ord <- order(annotation_col$sample)

norm_all_scaled <- norm_all_scaled[, ord]
annotation_col  <- annotation_col[ord, , drop = FALSE]

color = colorRampPalette(
  c("#081D58", "#2171B5", "white", "#CB181D", "#67000D")
)(100)


dev.off()
pdf("Jan11_2026/plots/RNA/heatmap_all_normalized_genes.pdf", width = 4, height = 4)
pheatmap(norm_all_scaled,
         annotation_col = annotation_col,
         annotation_colors = ann_colors,
         annotation_names_col = FALSE,
         show_rownames = FALSE,
         show_colnames = TRUE,
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         clustering_distance_rows = "euclidean",
         clustering_distance_cols = "euclidean",
         clustering_method = "complete",
         scale = "none",  # Already scaled
         color = color , # colorRampPalette(c("#3A4CC0", "#B0D4F1", "white", "#F7B7A3", "#C72E29"))(100),
         border_color = NA,
         fontsize = 10,
         fontsize_row = 6,
         fontsize_col = 8,
         annotation_legend = TRUE,
         legend = TRUE)
dev.off()

# Heatmap for significant genes only
norm_sig_scaled <- norm_all_scaled[sig_genes_unique, ]

pdf("Jan11_2026/plots/RNA/heatmap_significant_genes.pdf", width = 10, height = 12)
pheatmap(norm_sig_scaled,
         annotation_col = annotation_col,
         annotation_colors = ann_colors,
         annotation_names_col = FALSE,
         show_rownames = FALSE,
         show_colnames = FALSE,
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         clustering_distance_rows = "euclidean",
         clustering_distance_cols = "euclidean",
         clustering_method = "complete",
         scale = "none",
         color = color , #colorRampPalette(c("#3A4CC0", "#B0D4F1", "white", "#F7B7A3", "#C72E29"))(100),
         border_color = NA,
         fontsize = 10,
         fontsize_row = 6,
         fontsize_col = 8,
         annotation_legend = TRUE,
         legend = TRUE)
dev.off()



# =============================================================================
# 7. VOLCANO PLOTS
# =============================================================================

# Function to create volcano plot
create_volcano_plot <- function(contrast_name, ebFit, top_n_label = 10) {
  
  print(paste("Creating volcano plot for:", contrast_name))
  
  # Get results
  res <- topTable(ebFit, adjust = "BH", coef = contrast_name, 
                  number = Inf, sort.by = "none")
  
  # Add a column for significance
  res$significance <- "NS"
  res$significance[res$adj.P.Val < 0.05 & res$logFC > 1] <- "Up"
  res$significance[res$adj.P.Val < 0.05 & res$logFC < -1] <- "Down"
  res$significance <- factor(res$significance, levels = c("Up", "Down", "NS"))
  
  # Add gene names
  res$gene <- rownames(res)
  
  # Select top genes to label (by p-value and logFC)
  res_sig <- res %>% filter(significance != "NS")
  if (nrow(res_sig) > 0) {
    top_up <- res_sig %>% 
      filter(significance == "Up") %>% 
      arrange(adj.P.Val) %>% 
      head(top_n_label)
    
    top_down <- res_sig %>% 
      filter(significance == "Down") %>% 
      arrange(adj.P.Val) %>% 
      head(top_n_label)
    
    genes_to_label <- c(top_up$gene, top_down$gene)
  } else {
    genes_to_label <- c()
  }
  
  res$label <- ifelse(res$gene %in% genes_to_label, res$gene, "")
  
  # Count significant genes
  n_up <- sum(res$significance == "Up")
  n_down <- sum(res$significance == "Down")
  
  # Create plot
  p <- ggplot(res, aes(x = logFC, y = -log10(adj.P.Val), color = significance)) +
    geom_point(size = 1, alpha = 0.85) +   # bigger & darker points
    scale_color_manual(values = c(
      "Up"   = "#B2182B",   # darker red
      "Down" = "#2166AC",   # darker blue
      "NS"   = "grey35"
    )) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey20", linewidth = 0.6) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey20", linewidth = 0.6) +
    geom_text_repel(
      aes(label = label),
      size = 3,               # larger text
      fontface = "bold",
      max.overlaps = Inf,
      box.padding = 0.6,
      point.padding = 0.4,
      segment.color = "grey30",
      segment.size = 0.6,
      show.legend = FALSE
    ) +
    labs(
      title = contrast_name,
      subtitle = paste0("Up: ", n_up, " | Down: ", n_down),
      x = "log2 Fold Change",
      y = "-log10(adj. P value)",
      color = "Significance"
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
      plot.subtitle = element_text(hjust = 0.5, size = 12),
      axis.title = element_text(face = "bold", size = 14),
      axis.text = element_text(size = 12),
      legend.position = "top",
      legend.title = element_text(face = "bold", size = 12),
      legend.text = element_text(size = 11),
      panel.grid = element_blank()
    )
  
  
  return(p)
}

# Create volcano plots for key contrasts
contrasts_volcano <- c("D3vsUT", "D14vsUT", "D30vsUT")

for (contrast in contrasts_volcano) {
  p_volcano <- create_volcano_plot(contrast, ebFit, top_n_label = 10)
  
  ggsave(paste0("Jan11_2026/plots/RNA/volcano_plot_", contrast, ".pdf"), 
         p_volcano, width = 4, height = 4)
}

# Create a combined volcano plot
p1 <- create_volcano_plot("D3vsUT", ebFit, top_n_label = 8)
p2 <- create_volcano_plot("D14vsUT", ebFit, top_n_label = 8)
p3 <- create_volcano_plot("D30vsUT", ebFit, top_n_label = 8)

p_combined <- plot_grid(p1, p2, p3, ncol = 3, labels = c("A", "B", "C"))

ggsave("Jan11_2026/plots/RNA/volcano_plot_combined.pdf", 
       p_combined, width = 15, height = 4.5)

### Let's clustering with optimal clusters ############
##############################################
library(cluster)
library(pheatmap)
library(RColorBrewer)
library(ggplot2)

# ===== 1. SILHOUETTE ANALYSIS TO FIND OPTIMAL k =====
set.seed(123)

# Calculate distance matrix
gene_dist <- dist(norm_all_scaled, method = "euclidean")

# Hierarchical clustering
gene_hclust <- hclust(gene_dist, method = "complete")

# Test different k values
sil_width <- numeric(24)
for (k in 2:25) {
  clusters_temp <- cutree(gene_hclust, k = k)
  sil_temp <- silhouette(clusters_temp, gene_dist)
  sil_width[k-1] <- mean(sil_temp[, 3])
  
  if (k %% 5 == 0) {
    cat(sprintf("k=%d: Silhouette = %.4f\n", k, sil_width[k-1]))
  }
}

# Find optimal k
optimal_k <- which.max(sil_width) + 1
cat(sprintf("\n✓ Optimal k = %d (Silhouette = %.4f)\n", 
            optimal_k, max(sil_width)))

# Plot silhouette analysis
pdf("Jan11_2026/plots/RNA/silhouette_analysis.pdf", width = 8, height = 6)
plot(2:25, sil_width, type = "b", pch = 19, col = "steelblue",
     xlab = "Number of Clusters (k)",
     ylab = "Average Silhouette Width",
     main = "Silhouette Analysis for Optimal k",
     cex.lab = 1.2, cex.axis = 1.1, cex.main = 1.3, lwd = 2)
abline(v = optimal_k, col = "red", lty = 2, lwd = 2)
text(optimal_k, max(sil_width) * 0.95, 
     paste("Optimal k =", optimal_k), 
     col = "red", pos = 4, cex = 1.2)
dev.off()

# ===== 2. CUT TREE AT OPTIMAL k =====
optimal_k = 4
gene_clusters <- cutree(gene_hclust, k = optimal_k)

# Calculate silhouette for final clustering
final_sil <- silhouette(gene_clusters, gene_dist)
avg_sil <- mean(final_sil[, 3])
cat(sprintf("Final clustering silhouette width: %.4f\n", avg_sil))

# Plot detailed silhouette
pdf("Jan11_2026/plots/RNA/silhouette_detailed.pdf", width = 10, height = 8)
plot(final_sil, col = 1:optimal_k, 
     main = paste("Silhouette Plot: k =", optimal_k),
     border = NA, cex.names = 0.8)
dev.off()

# ===== 3. CREATE CLUSTER ANNOTATION FOR HEATMAP =====
cluster_annotation <- data.frame(
  Cluster = factor(paste0("C", gene_clusters)),
  row.names = rownames(norm_all_scaled)
)

# ===== 4. ORDER GENES BY CLUSTER =====
gene_order <- order(gene_clusters)
norm_all_scaled_ordered <- norm_all_scaled[gene_order, ]
cluster_annotation_ordered <- data.frame(
  Cluster = cluster_annotation$Cluster[gene_order],
  row.names = rownames(norm_all_scaled_ordered)
)

# ===== 5. DEFINE COLORS =====
n_clusters <- length(unique(gene_clusters))
cluster_colors <- list(
  Cluster = setNames(
    brewer.pal(min(n_clusters, 12), "Set3")[1:n_clusters],
    paste0("C", 1:n_clusters)
  )
)

# ===== 6. CREATE HEATMAP WITH SILHOUETTE-BASED CLUSTERS =====
pdf("Jan11_2026/plots/RNA/heatmap_silhouette_genes.pdf", width = 10, height = 12)
pheatmap(norm_all_scaled_ordered,
         annotation_col = annotation_col,
         annotation_row = cluster_annotation_ordered,
         annotation_colors = c(ann_colors, cluster_colors),
         annotation_names_col = FALSE,
         show_rownames = FALSE,
         show_colnames = FALSE,
         cluster_rows = FALSE,  # Already ordered by clusters
         cluster_cols = FALSE,
         scale = "none",
         color = color,
         border_color = NA,
         gaps_row = cumsum(table(gene_clusters)[unique(gene_clusters[gene_order])]),
         fontsize = 10,
         annotation_legend = TRUE,
         legend = TRUE)
dev.off()



