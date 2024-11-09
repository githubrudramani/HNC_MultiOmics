# Read the hilic data
library(pheatmap)
setwd("~/work/essential/Limesand_multiomics/Reproducible/")

hilic <- read.csv("data/hilic_removed_outlier.csv", row.names = 1)
colnames(hilic)
hilic[1:5, 1:5]
dim(hilic)

# Get the sample information
meta <- data.frame(hilic["sample", ])

# Remove the sample information from hilic metabolite data
hilic <- hilic[-which(rownames(hilic) == "sample"), ]
hilic[1:5, 1:5]

# Convert to numeric
hilic <- data.frame(sapply(hilic, as.numeric))
rownames(hilic) <- rownames(hilic)

heatmap(as.matrix(hilic))

# Convert data frame to matrix if it's not already
hilic_matrix <- as.matrix(hilic)

# Perform hierarchical clustering on the rows (genes)
gene_dist <- dist(hilic_matrix)  # Compute distance matrix
gene_clust <- hclust(gene_dist)  # Perform hierarchical clustering

# Cut the tree to get 18 clusters
gene_clusters <- cutree(gene_clust, k = 18)

# Create a color annotation for the gene clusters
gene_annotation <- data.frame(Cluster = gene_clusters)
gene_annotation$Cluster <- factor(as.character(gene_annotation$Cluster))

# Ensure the row names match
if (!identical(rownames(gene_annotation), rownames(hilic_matrix))) {
  stop("Row names of gene_annotation and hilic_matrix do not match.")
}

# Define the exact colors for the annotations (based on the uploaded image)
cluster_colors <- c(
  "1" = "#000000", "2" = "#0000FF", "3" = "#008000", "4" = "#800080",
  "5" = "#FFA500", "6" = "#A52A2A", "7" = "#800000", "8" = "#FF00FF",
  "9" = "#00FFFF", "10" = "#FFFF00", "11" = "#FFD700", "12" = "#D2B48C",
  "13" = "#C0C0C0", "14" = "#FF6347", "15" = "#4682B4", "16" = "#9ACD32",
  "17" = "#EE82EE", "18" = "#008B8B"
)

# Create a sample annotation data frame (assuming you have sample annotations)
sample_annotation <- data.frame(t(meta))
sample_annotation$sample <- factor(sample_annotation$sample,
                                   levels = c("UT", "D3", "D14", "D30"))

# Define annotation colors for the pheatmap function
annotation_colors <- list(
  Cluster = cluster_colors
)

# Define the color palette for the heatmap (blue-white-red)
color_palette <- colorRampPalette(c("blue", "white", "red"))(50)

# Plot the heatmap without clustering columns (samples)
pheatmap(hilic_matrix, cluster_cols = FALSE, 
         annotation_row = gene_annotation,
         annotation_col = sample_annotation,
         annotation_colors = annotation_colors,
         show_rownames = FALSE,  # To avoid cluttering, row names are not shown
         color = color_palette,
         cutree_rows = 18,
         main = "Heatmap of HILIC Metabolite")

