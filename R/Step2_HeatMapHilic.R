################################################################################
# COMPLETE HILIC METABOLOMICS CLUSTERING PIPELINE - FINAL
# Head and Neck Radiation Treatment Time-Course Analysis
# Method: Z-score normalization + Euclidean distance + Complete linkage
################################################################################

library(pheatmap)
library(cluster)
library(ggplot2)
library(gridExtra)
rm(list=ls())
# Set working directory
setwd("~/work/essential/Limesand_multiomics/Reproducible/")

# Create output directories
dir.create("Jan11_2026/plots/metabolite", recursive = TRUE, showWarnings = FALSE)
dir.create("Jan11_2026/data/metabolite", recursive = TRUE, showWarnings = FALSE)

cat("✓ Output directories created\n")

p_cutoff <- 0.05

################################################################################
# STEP 1: DATA PREPARATION
################################################################################

cat("\n========================================\n")
cat("STEP 1: LOADING AND PREPARING DATA\n")
cat("========================================\n")

# Read the HILIC data
hilic <- read.csv("data/hilic_removed_outlier.csv", row.names = 1)
dim(hilic)
head(hilic)
# Extract sample information
meta <- read.csv("data/meta.csv", row.names = 1)
dim(meta)
meta <- meta[colnames(hilic),, drop = FALSE]
identical(rownames(meta), colnames(hilic))

names <- rownames(hilic)

# Convert to numeric matrix
hilic <- data.frame(sapply(hilic, as.numeric))
rownames(hilic) <- names
hilic_matrix <- as.matrix(hilic)

cat(sprintf("Dataset dimensions: %d metabolites × %d samples\n", 
            nrow(hilic_matrix), ncol(hilic_matrix)))

# Z-score normalization (row-wise: each metabolite)
# This is required for correlation-based clustering
hilic_matrix_scaled <- t(scale(t(hilic_matrix)))
rownames(hilic_matrix_scaled) <- names


# Prepare sample annotation
sample_annotation <- meta
sample_annotation$sample <- factor(sample_annotation$sample,
                                   levels = c("UT", "D3", "D14", "D30"))
cat(sprintf("Timepoints: %s\n", paste(levels(sample_annotation$sample), collapse = ", ")))

################################################################################
# STEP 2: SILHOUETTE VALIDATION - DETERMINE OPTIMAL k
################################################################################

# Perform silhouette analysis on UNSCALED data
sil_width <- numeric(24)
gene_dist_unscaled <- dist(hilic_matrix, method = "euclidean")


for (k in 2:25) {
  gene_clust_temp <- hclust(gene_dist_unscaled, method = "complete")
  clusters <- cutree(gene_clust_temp, k = k)
  sil <- silhouette(clusters, gene_dist_unscaled)
  sil_width[k-1] <- mean(sil[, 3])
  
  if (k %% 5 == 0) cat(sprintf("  k=%d: Silhouette = %.4f\n", k, mean(sil[, 3])))
}

# Find where silhouette plateaus/saturates
plot(2:25, sil_width, type = "b", pch = 19,
     xlab = "Number of Clusters (k)",
     ylab = "Average Silhouette Width",
     main = "Silhouette Analysis for Optimal k (HILIC)",
     cex.lab = 1.2, cex.axis = 1.1, cex.main = 1.3)
optimal_k <- 18

dev.off()
# Plot silhouette validation
pdf("Jan11_2026/plots/metabolite/01_cluster_validation_silhouette_HILIC.pdf", 
    width = 8, height = 6)
plot(2:25, sil_width, type = "b", pch = 19,
     xlab = "Number of Clusters (k)",
     ylab = "Average Silhouette Width",
     main = "Silhouette Analysis for Optimal k (HILIC)",
     cex.lab = 1.2, cex.axis = 1.1, cex.main = 1.3)
abline(v = 18, col = "red", lty = 2, lwd = 2)
text(18, max(sil_width) * 0.9, 
     "k = 18", col = "red", pos = 4, cex = 1.2, font = 2)
grid()
dev.off()

# Save silhouette results
sil_results <- data.frame(
  k = 2:25,
  Avg_Silhouette = sil_width
)
write.csv(sil_results, 
          "Jan11_2026/data/metabolite/silhouette_validation_results_HILIC.csv", 
          row.names = FALSE)

cat("✓ Silhouette analysis completed\n")

################################################################################
# STEP 3: PERFORM CLUSTERING WITH k=18
################################################################################


# Perform hierarchical clustering on Z-scored data for final clustering
gene_dist <- dist(hilic_matrix_scaled, method = "euclidean")
#gene_cor <- cor(t(hilic_matrix), method = "pearson")
#gene_dist <- as.dist(1 - gene_cor)

gene_clust <- hclust(gene_dist, method = "complete")
gene_clusters <- cutree(gene_clust, k = optimal_k)
data.frame(gene_clusters)
# Count metabolites per cluster
cluster_sizes <- table(gene_clusters)
cat("\nMetabolites per cluster:\n")
print(cluster_sizes)

# Calculate silhouette on Z-scored data (for final clustering)
sil_optimal <- silhouette(gene_clusters, gene_dist)
cat(sprintf("\nAverage Silhouette Width for k=%d (on Z-scored data): %.4f\n", 
            optimal_k, mean(sil_optimal[, 3])))

# Detailed silhouette plot
pdf("Jan11_2026/plots/metabolite/02_silhouette_plot_k18_detailed_HILIC.pdf", 
    width = 10, height = 12)
plot(sil_optimal, col = 1:optimal_k, border = NA, 
     main = sprintf("Silhouette Plot for k=%d Clusters (HILIC)", optimal_k),
     cex.names = 0.8)
abline(v = mean(sil_optimal[, 3]), col = "red", lty = 2, lwd = 2)
text(mean(sil_optimal[, 3]), nrow(hilic_matrix) * 0.95, 
     sprintf("Avg = %.3f", mean(sil_optimal[, 3])), 
     col = "red", pos = 4, cex = 1.2, font = 2)
dev.off()

## save gene cluster data
# Create metabolite → cluster mapping
metabolite_cluster_map <- data.frame(
  Metabolite = rownames(hilic_matrix),
  #Cluster = gene_clusters,
  Cluster_Label = paste0("cluster ", gene_clusters),
  stringsAsFactors = FALSE
)

# Quick check
head(metabolite_cluster_map)
# Order metabolite–cluster table by cluster number
metabolite_cluster_map_ordered <- metabolite_cluster_map[
  order(metabolite_cluster_map$Cluster),
]

write.csv(
  metabolite_cluster_map_ordered,
  "Jan11_2026/data/metabolite/metabolite_cluster_assignment_k18_HILIC.csv",
  row.names = FALSE
)



################################################################################
# STEP 4: CREATE HEATMAP WITH ANNOTATIONS
################################################################################

# Create gene annotation with proper row names
gene_annotation <- data.frame(Cluster = factor(gene_clusters))
rownames(gene_annotation) <- rownames(hilic_matrix_scaled)

# Define cluster colors (18 colors - matching your original)
cluster_colors <- c(
  "1" = "#E41A1C",   # Red
  "2" = "#4DAF4A",   # Green
  "3" = "#FFFF33",   # Yellow
  "4" = "#377EB8",   # Blue
  "5" = "#FF7F00",   # Orange
  "6" = "#984EA3",   # Purple
  "7" = "#00FFFF",   # Cyan
  "8" = "#FF00FF",   # Magenta
  "9" = "#A4D93A",   # Lime green
  "10" = "#FFC0CB",  # Pink
  "11" = "#008B8B",  # Dark cyan
  "12" = "#E6E6FA",  # Lavender
  "13" = "#A52A2A",  # Brown
  "14" = "#FFFACD",  # Light yellow
  "15" = "#8B0000",  # Dark red
  "16" = "#AFEEEE",  # Pale turquoise
  "17" = "#808000",  # Olive
  "18" = "#F5DEB3"   # Wheat/tan
)

# Annotation colors
annotation_colors <- list(Cluster = cluster_colors)

# Color palette for heatmap
color_palette <- colorRampPalette(c("blue", "white", "red"))(50)

dev.off()
# Create heatmap with dendrogram
pdf("Jan11_2026/plots/metabolite/03_heatmap_k18_HILIC.pdf", width = 6, height = 6)
pheatmap(hilic_matrix_scaled,
         cluster_cols = FALSE,
         cluster_rows = gene_clust,
         cutree_rows = optimal_k,
         annotation_row = gene_annotation,
         annotation_col = sample_annotation,
         annotation_colors = annotation_colors,
         show_rownames = FALSE,
         color = color_palette,
         main = "Heatmap of HILIC Metabolites",
         fontsize = 11)
dev.off()

cat("✓ Heatmap created successfully\n")

################################################################################
# STEP 5: STATISTICAL TESTING - MULTIPLE TIMEPOINT COMPARISONS
################################################################################


# Get column indices for all timepoints
ut_cols <- which(sample_annotation$sample == "UT")
d3_cols <- which(sample_annotation$sample == "D3")
d14_cols <- which(sample_annotation$sample == "D14")
d30_cols <- which(sample_annotation$sample == "D30")

cat(sprintf("UT samples: %d\n", length(ut_cols)))
cat(sprintf("D3 samples: %d\n", length(d3_cols)))
cat(sprintf("D14 samples: %d\n", length(d14_cols)))
cat(sprintf("D30 samples: %d\n", length(d30_cols)))

################################################################################
# D3 vs UT COMPARISON
################################################################################
cat("\n--- D3 vs UT Comparison ---\n")
cluster_stats_d3 <- data.frame(
  Cluster = 1:optimal_k,
  N_Metabolites = as.numeric(cluster_sizes),
  Mean_UT = numeric(optimal_k),
  Mean_D3 = numeric(optimal_k),
  SD_UT = numeric(optimal_k),
  SD_D3 = numeric(optimal_k),
  Log2_Difference = numeric(optimal_k),
  Fold_Change = numeric(optimal_k),
  T_statistic = numeric(optimal_k),
  P_value = numeric(optimal_k),
  Significant = logical(optimal_k),
  stringsAsFactors = FALSE
)

for (i in 1:optimal_k) {
  cluster_metabolites <- hilic_matrix[gene_clusters == i, , drop = FALSE]
  cluster_means_per_sample <- colMeans(cluster_metabolites, na.rm = TRUE)
  
  ut_values <- cluster_means_per_sample[ut_cols]
  d3_values <- cluster_means_per_sample[d3_cols]
  
  mean_ut <- mean(ut_values, na.rm = TRUE)
  mean_d3 <- mean(d3_values, na.rm = TRUE)
  sd_ut <- sd(ut_values, na.rm = TRUE)
  sd_d3 <- sd(d3_values, na.rm = TRUE)
  
  # Calculate log2 difference and fold change
  log2_diff <- mean_d3 - mean_ut
  fold_change <- 2^log2_diff
  
  t_test <- t.test(d3_values, ut_values)
  
  cluster_stats_d3$Mean_UT[i] <- mean_ut
  cluster_stats_d3$Mean_D3[i] <- mean_d3
  cluster_stats_d3$SD_UT[i] <- sd_ut
  cluster_stats_d3$SD_D3[i] <- sd_d3
  cluster_stats_d3$Log2_Difference[i] <- log2_diff
  cluster_stats_d3$Fold_Change[i] <- fold_change
  cluster_stats_d3$T_statistic[i] <- t_test$statistic
  cluster_stats_d3$P_value[i] <- t_test$p.value
  cluster_stats_d3$Significant[i] <- t_test$p.value < p_cutoff
  
  cat(sprintf("  Cluster %2d: UT=%.3f, D3=%.3f, log2FC=%.3f, FC=%.2fx, p=%.4f %s\n",
              i, mean_ut, mean_d3, log2_diff, fold_change, t_test$p.value,
              ifelse(t_test$p.value < p_cutoff, "***", "")))
}

write.csv(cluster_stats_d3, 
          "Jan11_2026/data/metabolite/cluster_D3_vs_UT_statistics_HILIC.csv", 
          row.names = FALSE)
cat(sprintf("\nSignificant clusters D3 vs UT (p < 0.05): %d\n", 
            sum(cluster_stats_d3$Significant)))
cat(sprintf("Significant cluster IDs: %s\n", 
            paste(cluster_stats_d3$Cluster[cluster_stats_d3$Significant], collapse = ", ")))

################################################################################
# D14 vs UT COMPARISON
################################################################################
cat("\n--- D14 vs UT Comparison ---\n")
cluster_stats_d14 <- data.frame(
  Cluster = 1:optimal_k,
  N_Metabolites = as.numeric(cluster_sizes),
  Mean_UT = numeric(optimal_k),
  Mean_D14 = numeric(optimal_k),
  SD_UT = numeric(optimal_k),
  SD_D14 = numeric(optimal_k),
  Log2_Difference = numeric(optimal_k),
  Fold_Change = numeric(optimal_k),
  T_statistic = numeric(optimal_k),
  P_value = numeric(optimal_k),
  Significant = logical(optimal_k),
  stringsAsFactors = FALSE
)
?t.test
for (i in 1:optimal_k) {
  cluster_metabolites <- hilic_matrix[gene_clusters == i, , drop = FALSE]
  cluster_means_per_sample <- colMeans(cluster_metabolites, na.rm = TRUE)
  
  ut_values <- cluster_means_per_sample[ut_cols]
  d14_values <- cluster_means_per_sample[d14_cols]
  
  mean_ut <- mean(ut_values, na.rm = TRUE)
  mean_d14 <- mean(d14_values, na.rm = TRUE)
  sd_ut <- sd(ut_values, na.rm = TRUE)
  sd_d14 <- sd(d14_values, na.rm = TRUE)
  
  # Calculate log2 difference and fold change
  log2_diff <- mean_d14 - mean_ut
  fold_change <- 2^log2_diff
  
  t_test <- t.test(d14_values, ut_values)
  
  cluster_stats_d14$Mean_UT[i] <- mean_ut
  cluster_stats_d14$Mean_D14[i] <- mean_d14
  cluster_stats_d14$SD_UT[i] <- sd_ut
  cluster_stats_d14$SD_D14[i] <- sd_d14
  cluster_stats_d14$Log2_Difference[i] <- log2_diff
  cluster_stats_d14$Fold_Change[i] <- fold_change
  cluster_stats_d14$T_statistic[i] <- t_test$statistic
  cluster_stats_d14$P_value[i] <- t_test$p.value
  cluster_stats_d14$Significant[i] <- t_test$p.value < p_cutoff
  
  cat(sprintf("  Cluster %2d: UT=%.3f, D14=%.3f, log2FC=%.3f, FC=%.2fx, p=%.4f %s\n",
              i, mean_ut, mean_d14, log2_diff, fold_change, t_test$p.value,
              ifelse(t_test$p.value < p_cutoff, "***", "")))
}

write.csv(cluster_stats_d14, 
          "Jan11_2026/data/metabolite/cluster_D14_vs_UT_statistics_HILIC.csv", 
          row.names = FALSE)
cat(sprintf("\nSignificant clusters D14 vs UT (p < 0.05): %d\n", 
            sum(cluster_stats_d14$Significant)))
cat(sprintf("Significant cluster IDs: %s\n", 
            paste(cluster_stats_d14$Cluster[cluster_stats_d14$Significant], collapse = ", ")))

################################################################################
# D30 vs UT COMPARISON
################################################################################
cat("\n--- D30 vs UT Comparison ---\n")
cluster_stats_d30 <- data.frame(
  Cluster = 1:optimal_k,
  N_Metabolites = as.numeric(cluster_sizes),
  Mean_UT = numeric(optimal_k),
  Mean_D30 = numeric(optimal_k),
  SD_UT = numeric(optimal_k),
  SD_D30 = numeric(optimal_k),
  Log2_Difference = numeric(optimal_k),
  Fold_Change = numeric(optimal_k),
  T_statistic = numeric(optimal_k),
  P_value = numeric(optimal_k),
  Significant = logical(optimal_k),
  stringsAsFactors = FALSE
)

for (i in 1:optimal_k) {
  cluster_metabolites <- hilic_matrix[gene_clusters == i, , drop = FALSE]
  cluster_means_per_sample <- colMeans(cluster_metabolites, na.rm = TRUE)
  
  ut_values <- cluster_means_per_sample[ut_cols]
  d30_values <- cluster_means_per_sample[d30_cols]
  
  mean_ut <- mean(ut_values, na.rm = TRUE)
  mean_d30 <- mean(d30_values, na.rm = TRUE)
  sd_ut <- sd(ut_values, na.rm = TRUE)
  sd_d30 <- sd(d30_values, na.rm = TRUE)
  
  # Calculate log2 difference and fold change
  log2_diff <- mean_d30 - mean_ut
  fold_change <- 2^log2_diff
  
  t_test <- t.test(d30_values, ut_values)
  
  cluster_stats_d30$Mean_UT[i] <- mean_ut
  cluster_stats_d30$Mean_D30[i] <- mean_d30
  cluster_stats_d30$SD_UT[i] <- sd_ut
  cluster_stats_d30$SD_D30[i] <- sd_d30
  cluster_stats_d30$Log2_Difference[i] <- log2_diff
  cluster_stats_d30$Fold_Change[i] <- fold_change
  cluster_stats_d30$T_statistic[i] <- t_test$statistic
  cluster_stats_d30$P_value[i] <- t_test$p.value
  cluster_stats_d30$Significant[i] <- t_test$p.value < p_cutoff
  
  cat(sprintf("  Cluster %2d: UT=%.3f, D30=%.3f, log2FC=%.3f, FC=%.2fx, p=%.4f %s\n",
              i, mean_ut, mean_d30, log2_diff, fold_change, t_test$p.value,
              ifelse(t_test$p.value < p_cutoff, "***", "")))
}

write.csv(cluster_stats_d30, 
          "Jan11_2026/data/metabolite/cluster_D30_vs_UT_statistics_HILIC.csv", 
          row.names = FALSE)
cat(sprintf("\nSignificant clusters D30 vs UT (p < 0.05): %d\n", 
            sum(cluster_stats_d30$Significant)))
cat(sprintf("Significant cluster IDs: %s\n", 
            paste(cluster_stats_d30$Cluster[cluster_stats_d30$Significant], collapse = ", ")))

################################################################################
# COMBINED SUMMARY TABLE
################################################################################

combined_stats <- data.frame(
  Cluster = 1:optimal_k,
  N_Metabolites = as.numeric(cluster_sizes),
  
  # D3 vs UT
  D3_Mean = cluster_stats_d3$Mean_D3,
  D3_Log2FC = cluster_stats_d3$Log2_Difference,
  D3_FC = cluster_stats_d3$Fold_Change,
  D3_Pvalue = cluster_stats_d3$P_value,
  D3_Sig = cluster_stats_d3$Significant,
  
  # D14 vs UT
  D14_Mean = cluster_stats_d14$Mean_D14,
  D14_Log2FC = cluster_stats_d14$Log2_Difference,
  D14_FC = cluster_stats_d14$Fold_Change,
  D14_Pvalue = cluster_stats_d14$P_value,
  D14_Sig = cluster_stats_d14$Significant,
  
  # D30 vs UT
  D30_Mean = cluster_stats_d30$Mean_D30,
  D30_Log2FC = cluster_stats_d30$Log2_Difference,
  D30_FC = cluster_stats_d30$Fold_Change,
  D30_Pvalue = cluster_stats_d30$P_value,
  D30_Sig = cluster_stats_d30$Significant,
  
  # Summary
  UT_Mean = cluster_stats_d30$Mean_UT,
  Any_Significant = cluster_stats_d3$Significant | 
    cluster_stats_d14$Significant | 
    cluster_stats_d30$Significant,
  N_Significant_Timepoints = as.integer(cluster_stats_d3$Significant) + 
    as.integer(cluster_stats_d14$Significant) + 
    as.integer(cluster_stats_d30$Significant),
  stringsAsFactors = FALSE
)

# Add significance markers as text
combined_stats$D3_Sig_Marker <- ifelse(combined_stats$D3_Sig, "***", "")
combined_stats$D14_Sig_Marker <- ifelse(combined_stats$D14_Sig, "***", "")
combined_stats$D30_Sig_Marker <- ifelse(combined_stats$D30_Sig, "***", "")

write.csv(combined_stats, 
          "Jan11_2026/data/metabolite/cluster_ALL_timepoints_statistics_HILIC.csv", 
          row.names = FALSE)



################################################################################
# STEP 6: SAVE METABOLITE LISTS FOR SIGNIFICANT CLUSTERS
################################################################################

# Set individual log2FC threshold
individual_log2fc_threshold <- 0.5

################################################################################
# D3 vs UT - Merge all significant clusters
################################################################################
significant_clusters_d3 <- cluster_stats_d3$Cluster[cluster_stats_d3$Significant]
if (length(significant_clusters_d3) > 0) {
  cat("--- D3 vs UT ---\n")
  
  all_upregulated_d3 <- data.frame(Metabolite = character(), 
                                   Cluster = integer(), 
                                   Cluster_Log2FC = numeric(),
                                   Individual_Log2FC = numeric(),
                                   stringsAsFactors = FALSE)
  all_downregulated_d3 <- data.frame(Metabolite = character(), 
                                     Cluster = integer(), 
                                     Cluster_Log2FC = numeric(),
                                     Individual_Log2FC = numeric(),
                                     stringsAsFactors = FALSE)
  
  for (clust in significant_clusters_d3) {
    cluster_log2fc <- cluster_stats_d3$Log2_Difference[clust]
    
    cluster_data <- hilic_matrix[gene_clusters == clust, , drop = FALSE]
    metabolite_means_ut <- rowMeans(cluster_data[, ut_cols, drop = FALSE], na.rm = TRUE)
    metabolite_means_d3 <- rowMeans(cluster_data[, d3_cols, drop = FALSE], na.rm = TRUE)
    metabolite_log2fc <- metabolite_means_d3 - metabolite_means_ut
    
    cluster_df <- data.frame(
      Metabolite = names(metabolite_log2fc),
      Cluster = clust,
      Cluster_Log2FC = cluster_log2fc,
      Individual_Log2FC = metabolite_log2fc,
      stringsAsFactors = FALSE
    )
    
    if (cluster_log2fc > 0) {
      all_upregulated_d3 <- rbind(all_upregulated_d3, cluster_df)
      n_pos <- sum(metabolite_log2fc > 0)
      n_neg <- sum(metabolite_log2fc < 0)
      n_strong_pos <- sum(metabolite_log2fc > individual_log2fc_threshold)
      cat(sprintf("  Cluster %02d (cluster log2FC=%.3f, p=%.4f): %d metabolites → UP (%d strong >%.1f)\n", 
                  clust, cluster_log2fc, cluster_stats_d3$P_value[clust],
                  nrow(cluster_df), n_strong_pos, individual_log2fc_threshold))
    } else {
      all_downregulated_d3 <- rbind(all_downregulated_d3, cluster_df)
      n_pos <- sum(metabolite_log2fc > 0)
      n_neg <- sum(metabolite_log2fc < 0)
      n_strong_neg <- sum(metabolite_log2fc < -individual_log2fc_threshold)
      cat(sprintf("  Cluster %02d (cluster log2FC=%.3f, p=%.4f): %d metabolites → DOWN (%d strong <-%.1f)\n", 
                  clust, cluster_log2fc, cluster_stats_d3$P_value[clust],
                  nrow(cluster_df), n_strong_neg, individual_log2fc_threshold))
    }
  }
  
  # Sort by cluster number (ascending), then by individual Log2FC
  if (nrow(all_upregulated_d3) > 0) {
    all_upregulated_d3 <- all_upregulated_d3[order(all_upregulated_d3$Cluster, 
                                                   -all_upregulated_d3$Individual_Log2FC), ]
  }
  if (nrow(all_downregulated_d3) > 0) {
    all_downregulated_d3 <- all_downregulated_d3[order(all_downregulated_d3$Cluster, 
                                                       all_downregulated_d3$Individual_Log2FC), ]
  }
  
  # Save FULL lists (all metabolites)
  if (nrow(all_upregulated_d3) > 0) {
    filename_up_full <- "Jan11_2026/data/metabolite/D3_vs_UT_ALL_UP_metabolites_FULL_HILIC.csv"
    write.csv(all_upregulated_d3, filename_up_full, row.names = FALSE)
    cat(sprintf("\n  FULL D3 UP: %s (%d metabolites from %d clusters)\n", 
                basename(filename_up_full), nrow(all_upregulated_d3),
                length(unique(all_upregulated_d3$Cluster))))
  }
  
  if (nrow(all_downregulated_d3) > 0) {
    filename_down_full <- "Jan11_2026/data/metabolite/D3_vs_UT_ALL_DOWN_metabolites_FULL_HILIC.csv"
    write.csv(all_downregulated_d3, filename_down_full, row.names = FALSE)
    cat(sprintf("  FULL D3 DOWN: %s (%d metabolites from %d clusters)\n", 
                basename(filename_down_full), nrow(all_downregulated_d3),
                length(unique(all_downregulated_d3$Cluster))))
  }
  
  # Save FILTERED lists (|individual log2FC| > threshold)
  if (nrow(all_upregulated_d3) > 0) {
    filtered_up_d3 <- all_upregulated_d3[all_upregulated_d3$Individual_Log2FC > individual_log2fc_threshold, ]
    if (nrow(filtered_up_d3) > 0) {
      filename_up_filt <- "Jan11_2026/data/metabolite/D3_vs_UT_ALL_UP_metabolites_FILTERED_HILIC.csv"
      write.csv(filtered_up_d3, filename_up_filt, row.names = FALSE)
      cat(sprintf("  FILTERED D3 UP (log2FC>%.1f): %s (%d metabolites)\n", 
                  individual_log2fc_threshold, basename(filename_up_filt), nrow(filtered_up_d3)))
    }
  }
  
  if (nrow(all_downregulated_d3) > 0) {
    filtered_down_d3 <- all_downregulated_d3[all_downregulated_d3$Individual_Log2FC < -individual_log2fc_threshold, ]
    if (nrow(filtered_down_d3) > 0) {
      filename_down_filt <- "Jan11_2026/data/metabolite/D3_vs_UT_ALL_DOWN_metabolites_FILTERED_HILIC.csv"
      write.csv(filtered_down_d3, filename_down_filt, row.names = FALSE)
      cat(sprintf("  FILTERED D3 DOWN (log2FC<-%.1f): %s (%d metabolites)\n", 
                  individual_log2fc_threshold, basename(filename_down_filt), nrow(filtered_down_d3)))
    }
  }
  cat("\n")
}

################################################################################
# D14 vs UT - Merge all significant clusters
################################################################################
significant_clusters_d14 <- cluster_stats_d14$Cluster[cluster_stats_d14$Significant]
if (length(significant_clusters_d14) > 0) {
  cat("--- D14 vs UT ---\n")
  
  all_upregulated_d14 <- data.frame(Metabolite = character(), 
                                    Cluster = integer(), 
                                    Cluster_Log2FC = numeric(),
                                    Individual_Log2FC = numeric(),
                                    stringsAsFactors = FALSE)
  all_downregulated_d14 <- data.frame(Metabolite = character(), 
                                      Cluster = integer(), 
                                      Cluster_Log2FC = numeric(),
                                      Individual_Log2FC = numeric(),
                                      stringsAsFactors = FALSE)
  
  for (clust in significant_clusters_d14) {
    cluster_log2fc <- cluster_stats_d14$Log2_Difference[clust]
    
    cluster_data <- hilic_matrix[gene_clusters == clust, , drop = FALSE]
    metabolite_means_ut <- rowMeans(cluster_data[, ut_cols, drop = FALSE], na.rm = TRUE)
    metabolite_means_d14 <- rowMeans(cluster_data[, d14_cols, drop = FALSE], na.rm = TRUE)
    metabolite_log2fc <- metabolite_means_d14 - metabolite_means_ut
    
    cluster_df <- data.frame(
      Metabolite = names(metabolite_log2fc),
      Cluster = clust,
      Cluster_Log2FC = cluster_log2fc,
      Individual_Log2FC = metabolite_log2fc,
      stringsAsFactors = FALSE
    )
    
    if (cluster_log2fc > 0) {
      all_upregulated_d14 <- rbind(all_upregulated_d14, cluster_df)
      n_strong_pos <- sum(metabolite_log2fc > individual_log2fc_threshold)
      cat(sprintf("  Cluster %02d (cluster log2FC=%.3f, p=%.4f): %d metabolites → UP (%d strong >%.1f)\n", 
                  clust, cluster_log2fc, cluster_stats_d14$P_value[clust],
                  nrow(cluster_df), n_strong_pos, individual_log2fc_threshold))
    } else {
      all_downregulated_d14 <- rbind(all_downregulated_d14, cluster_df)
      n_strong_neg <- sum(metabolite_log2fc < -individual_log2fc_threshold)
      cat(sprintf("  Cluster %02d (cluster log2FC=%.3f, p=%.4f): %d metabolites → DOWN (%d strong <-%.1f)\n", 
                  clust, cluster_log2fc, cluster_stats_d14$P_value[clust],
                  nrow(cluster_df), n_strong_neg, individual_log2fc_threshold))
    }
  }
  
  if (nrow(all_upregulated_d14) > 0) {
    all_upregulated_d14 <- all_upregulated_d14[order(all_upregulated_d14$Cluster, 
                                                     -all_upregulated_d14$Individual_Log2FC), ]
  }
  if (nrow(all_downregulated_d14) > 0) {
    all_downregulated_d14 <- all_downregulated_d14[order(all_downregulated_d14$Cluster, 
                                                         all_downregulated_d14$Individual_Log2FC), ]
  }
  
  # Save FULL lists
  if (nrow(all_upregulated_d14) > 0) {
    filename_up_full <- "Jan11_2026/data/metabolite/D14_vs_UT_ALL_UP_metabolites_FULL_HILIC.csv"
    write.csv(all_upregulated_d14, filename_up_full, row.names = FALSE)
    cat(sprintf("\n  FULL D14 UP: %s (%d metabolites from %d clusters)\n", 
                basename(filename_up_full), nrow(all_upregulated_d14),
                length(unique(all_upregulated_d14$Cluster))))
  }
  
  if (nrow(all_downregulated_d14) > 0) {
    filename_down_full <- "Jan11_2026/data/metabolite/D14_vs_UT_ALL_DOWN_metabolites_FULL_HILIC.csv"
    write.csv(all_downregulated_d14, filename_down_full, row.names = FALSE)
    cat(sprintf("  FULL D14 DOWN: %s (%d metabolites from %d clusters)\n", 
                basename(filename_down_full), nrow(all_downregulated_d14),
                length(unique(all_downregulated_d14$Cluster))))
  }
  
  # Save FILTERED lists
  if (nrow(all_upregulated_d14) > 0) {
    filtered_up_d14 <- all_upregulated_d14[all_upregulated_d14$Individual_Log2FC > individual_log2fc_threshold, ]
    if (nrow(filtered_up_d14) > 0) {
      filename_up_filt <- "Jan11_2026/data/metabolite/D14_vs_UT_ALL_UP_metabolites_FILTERED_HILIC.csv"
      write.csv(filtered_up_d14, filename_up_filt, row.names = FALSE)
      cat(sprintf("  FILTERED D14 UP (log2FC>%.1f): %s (%d metabolites)\n", 
                  individual_log2fc_threshold, basename(filename_up_filt), nrow(filtered_up_d14)))
    }
  }
  
  if (nrow(all_downregulated_d14) > 0) {
    filtered_down_d14 <- all_downregulated_d14[all_downregulated_d14$Individual_Log2FC < -individual_log2fc_threshold, ]
    if (nrow(filtered_down_d14) > 0) {
      filename_down_filt <- "Jan11_2026/data/metabolite/D14_vs_UT_ALL_DOWN_metabolites_FILTERED_HILIC.csv"
      write.csv(filtered_down_d14, filename_down_filt, row.names = FALSE)
      cat(sprintf("  FILTERED D14 DOWN (log2FC<-%.1f): %s (%d metabolites)\n", 
                  individual_log2fc_threshold, basename(filename_down_filt), nrow(filtered_down_d14)))
    }
  }
  cat("\n")
}

################################################################################
# D30 vs UT - Merge all significant clusters
################################################################################
significant_clusters_d30 <- cluster_stats_d30$Cluster[cluster_stats_d30$Significant]
if (length(significant_clusters_d30) > 0) {
  cat("--- D30 vs UT ---\n")
  
  all_upregulated_d30 <- data.frame(Metabolite = character(), 
                                    Cluster = integer(), 
                                    Cluster_Log2FC = numeric(),
                                    Individual_Log2FC = numeric(),
                                    stringsAsFactors = FALSE)
  all_downregulated_d30 <- data.frame(Metabolite = character(), 
                                      Cluster = integer(), 
                                      Cluster_Log2FC = numeric(),
                                      Individual_Log2FC = numeric(),
                                      stringsAsFactors = FALSE)
  
  for (clust in significant_clusters_d30) {
    cluster_log2fc <- cluster_stats_d30$Log2_Difference[clust]
    
    cluster_data <- hilic_matrix[gene_clusters == clust, , drop = FALSE]
    metabolite_means_ut <- rowMeans(cluster_data[, ut_cols, drop = FALSE], na.rm = TRUE)
    metabolite_means_d30 <- rowMeans(cluster_data[, d30_cols, drop = FALSE], na.rm = TRUE)
    metabolite_log2fc <- metabolite_means_d30 - metabolite_means_ut
    
    cluster_df <- data.frame(
      Metabolite = names(metabolite_log2fc),
      Cluster = clust,
      Cluster_Log2FC = cluster_log2fc,
      Individual_Log2FC = metabolite_log2fc,
      stringsAsFactors = FALSE
    )
    
    if (cluster_log2fc > 0) {
      all_upregulated_d30 <- rbind(all_upregulated_d30, cluster_df)
      n_strong_pos <- sum(metabolite_log2fc > individual_log2fc_threshold)
      cat(sprintf("  Cluster %02d (cluster log2FC=%.3f, p=%.4f): %d metabolites → UP (%d strong >%.1f)\n", 
                  clust, cluster_log2fc, cluster_stats_d30$P_value[clust],
                  nrow(cluster_df), n_strong_pos, individual_log2fc_threshold))
    } else {
      all_downregulated_d30 <- rbind(all_downregulated_d30, cluster_df)
      n_strong_neg <- sum(metabolite_log2fc < -individual_log2fc_threshold)
      cat(sprintf("  Cluster %02d (cluster log2FC=%.3f, p=%.4f): %d metabolites → DOWN (%d strong <-%.1f)\n", 
                  clust, cluster_log2fc, cluster_stats_d30$P_value[clust],
                  nrow(cluster_df), n_strong_neg, individual_log2fc_threshold))
    }
  }
  
  if (nrow(all_upregulated_d30) > 0) {
    all_upregulated_d30 <- all_upregulated_d30[order(all_upregulated_d30$Cluster, 
                                                     -all_upregulated_d30$Individual_Log2FC), ]
  }
  if (nrow(all_downregulated_d30) > 0) {
    all_downregulated_d30 <- all_downregulated_d30[order(all_downregulated_d30$Cluster, 
                                                         all_downregulated_d30$Individual_Log2FC), ]
  }
  
  # Save FULL lists
  if (nrow(all_upregulated_d30) > 0) {
    filename_up_full <- "Jan11_2026/data/metabolite/D30_vs_UT_ALL_UP_metabolites_FULL_HILIC.csv"
    write.csv(all_upregulated_d30, filename_up_full, row.names = FALSE)
    cat(sprintf("\n  FULL D30 UP: %s (%d metabolites from %d clusters)\n", 
                basename(filename_up_full), nrow(all_upregulated_d30),
                length(unique(all_upregulated_d30$Cluster))))
  }
  
  if (nrow(all_downregulated_d30) > 0) {
    filename_down_full <- "Jan11_2026/data/metabolite/D30_vs_UT_ALL_DOWN_metabolites_FULL_HILIC.csv"
    write.csv(all_downregulated_d30, filename_down_full, row.names = FALSE)
    cat(sprintf("  FULL D30 DOWN: %s (%d metabolites from %d clusters)\n", 
                basename(filename_down_full), nrow(all_downregulated_d30),
                length(unique(all_downregulated_d30$Cluster))))
  }
  
  # Save FILTERED lists
  if (nrow(all_upregulated_d30) > 0) {
    filtered_up_d30 <- all_upregulated_d30[all_upregulated_d30$Individual_Log2FC > individual_log2fc_threshold, ]
    if (nrow(filtered_up_d30) > 0) {
      filename_up_filt <- "Jan11_2026/data/metabolite/D30_vs_UT_ALL_UP_metabolites_FILTERED_HILIC.csv"
      write.csv(filtered_up_d30, filename_up_filt, row.names = FALSE)
      cat(sprintf("  FILTERED D30 UP (log2FC>%.1f): %s (%d metabolites)\n", 
                  individual_log2fc_threshold, basename(filename_up_filt), nrow(filtered_up_d30)))
    }
  }
  
  if (nrow(all_downregulated_d30) > 0) {
    filtered_down_d30 <- all_downregulated_d30[all_downregulated_d30$Individual_Log2FC < -individual_log2fc_threshold, ]
    if (nrow(filtered_down_d30) > 0) {
      filename_down_filt <- "Jan11_2026/data/metabolite/D30_vs_UT_ALL_DOWN_metabolites_FILTERED_HILIC.csv"
      write.csv(filtered_down_d30, filename_down_filt, row.names = FALSE)
      cat(sprintf("  FILTERED D30 DOWN (log2FC<-%.1f): %s (%d metabolites)\n", 
                  individual_log2fc_threshold, basename(filename_down_filt), nrow(filtered_down_d30)))
    }
  }
  cat("\n")
}

################################################################################
# Summary
################################################################################

summary_df <- data.frame(
  Comparison = c("D3 vs UT", "D14 vs UT", "D30 vs UT"),
  N_Significant_Clusters = c(length(significant_clusters_d3),
                             length(significant_clusters_d14),
                             length(significant_clusters_d30)),
  Total_UP_Full = c(nrow(all_upregulated_d3),
                    nrow(all_upregulated_d14),
                    nrow(all_upregulated_d30)),
  Total_DOWN_Full = c(nrow(all_downregulated_d3),
                      nrow(all_downregulated_d14),
                      nrow(all_downregulated_d30)),
  Total_UP_Filtered = c(
    if(exists("filtered_up_d3")) nrow(filtered_up_d3) else 0,
    if(exists("filtered_up_d14")) nrow(filtered_up_d14) else 0,
    if(exists("filtered_up_d30")) nrow(filtered_up_d30) else 0
  ),
  Total_DOWN_Filtered = c(
    if(exists("filtered_down_d3")) nrow(filtered_down_d3) else 0,
    if(exists("filtered_down_d14")) nrow(filtered_down_d14) else 0,
    if(exists("filtered_down_d30")) nrow(filtered_down_d30) else 0
  )
)

print(summary_df)

write.csv(summary_df, 
          "Jan11_2026/data/metabolite/ALL_timepoints_UP_DOWN_summary_HILIC.csv", 
          row.names = FALSE)


################################################################################
# STEP 7: TEMPORAL TREND ANALYSIS
################################################################################
library(ggplot2)
library(reshape2)


################################################################################
# INDIVIDUAL PLOTS FOR SIGNIFICANT CLUSTERS ONLY
################################################################################

# Get only significant clusters
significant_clusters <- combined_stats$Cluster[combined_stats$Any_Significant]

cat(sprintf("\nCreating individual trajectory plots for %d significant clusters...\n", 
            length(significant_clusters)))

for (clust in significant_clusters) {
  # Determine significance label
  sig_comparisons <- c()
  if (combined_stats$D3_Sig[clust]) sig_comparisons <- c(sig_comparisons, "D3")
  if (combined_stats$D14_Sig[clust]) sig_comparisons <- c(sig_comparisons, "D14")
  if (combined_stats$D30_Sig[clust]) sig_comparisons <- c(sig_comparisons, "D30")
  
  sig_label <- paste(sig_comparisons, collapse = ", ")
  
  # Get cluster data
  cluster_metabolites <- hilic_matrix_scaled[gene_clusters == clust, , drop = FALSE]
  metabolite_names <- rownames(cluster_metabolites)
  plot_data <- data.frame(cluster_metabolites)
  plot_data$Metabolite <- metabolite_names
  
  # Melt to long format
  plot_data_long <- melt(plot_data, 
                         id.vars = "Metabolite",
                         variable.name = "Sample",
                         value.name = "Expression")
  
  # Add timepoint information
  plot_data_long$Timepoint <- sample_annotation$sample[match(plot_data_long$Sample, 
                                                             rownames(sample_annotation))]
  
  # Calculate mean trajectory
  mean_trajectory <- aggregate(Expression ~ Timepoint, 
                               data = plot_data_long, 
                               FUN = mean)
  mean_trajectory$Timepoint <- factor(mean_trajectory$Timepoint, 
                                      levels = c("UT", "D3", "D14", "D30"))
  
  # Get y position for label
  y_max <- max(plot_data_long$Expression, na.rm = TRUE)
  y_min <- min(plot_data_long$Expression, na.rm = TRUE)
  y_range <- y_max - y_min
  y_label <- y_max + y_range * 0.1
  
  # Create plot (all significant clusters use red)
  p <- ggplot() +
    # Individual metabolite lines (gray)
    geom_line(data = plot_data_long,
              aes(x = Timepoint, y = Expression, group = Metabolite),
              color = "gray70", alpha = 0.3, size = 0.5) +
    geom_point(data = plot_data_long,
               aes(x = Timepoint, y = Expression),
               color = "black", size = 1.5, alpha = 0.6) +
    # Mean trend line (red for significant)
    geom_line(data = mean_trajectory,
              aes(x = Timepoint, y = Expression, group = 1),
              color = "red", size = 1.2) +
    geom_point(data = mean_trajectory,
               aes(x = Timepoint, y = Expression),
               color = "red", size = 3) +
    # Add horizontal line at y=0
    geom_hline(yintercept = 0, linetype = "solid", color = "black", size = 0.5) +
    # Add significance label
    annotate("text", x = 2.5, y = y_label, label = sig_label,
             color = "red", size = 5, fontface = "bold", hjust = 0.5) +
    theme_minimal(base_size = 13) +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA),
      axis.line = element_line(color = "black", size = 0.5)
    ) +
    labs(
      title = sprintf("Metabolite Expression By Group - Cluster %d", clust),
      x = "Sample",
      y = "Normalized Expression"
    ) +
    ylim(c(y_min - 0.5, y_label + 0.3))
  
  # Save individual plot
  ggsave(sprintf("Jan11_2026/plots/metabolite/trajectory_cluster_%02d_HILIC.pdf", clust),
         plot = p, width = 6, height = 5, device = "pdf")
  
  cat(sprintf("  ✓ Cluster %02d: %s\n", clust, sig_label))
}

################################################################################
# COMBINED PLOT - ALL 18 CLUSTERS WITH DIRECTION-BASED COLORS
################################################################################

cat("\nCreating combined trajectory plot (all 18 clusters with direction colors)...\n")

# Prepare data for all clusters
all_clusters_data <- data.frame()

for (clust in 1:optimal_k) {
  cluster_metabolites <- hilic_matrix_scaled[gene_clusters == clust, , drop = FALSE]
  
  plot_data <- data.frame(cluster_metabolites)
  plot_data$Metabolite <- rownames(cluster_metabolites)
  plot_data$Cluster <- clust
  plot_data$Significant <- combined_stats$Any_Significant[clust]
  
  plot_data_long <- melt(plot_data, 
                         id.vars = c("Metabolite", "Cluster", "Significant"),
                         variable.name = "Sample",
                         value.name = "Expression")
  
  plot_data_long$Timepoint <- sample_annotation$sample[
    match(plot_data_long$Sample, rownames(sample_annotation))
  ]
  
  all_clusters_data <- rbind(all_clusters_data, plot_data_long)
}

# Calculate mean trajectories for all clusters
mean_traj_all <- aggregate(Expression ~ Timepoint + Cluster + Significant, 
                           data = all_clusters_data, 
                           FUN = mean)
mean_traj_all$Timepoint <- factor(mean_traj_all$Timepoint, 
                                  levels = c("UT", "D3", "D14", "D30"))

# Determine cluster direction (UP or DOWN) for ALL clusters based on D30 vs UT
cluster_direction_all <- data.frame()
for (clust in 1:optimal_k) {
  clust_data <- mean_traj_all[mean_traj_all$Cluster == clust, ]
  ut_expr <- clust_data$Expression[clust_data$Timepoint == "UT"]
  d30_expr <- clust_data$Expression[clust_data$Timepoint == "D30"]
  
  direction <- ifelse(d30_expr > ut_expr, "UP", "DOWN")
  
  # Line color: RED for significant clusters, BLACK for NS
  # Text color: RED for significant UP, BLUE for significant DOWN, BLACK for NS
  is_sig <- combined_stats$Any_Significant[clust]
  line_color <- ifelse(is_sig, "red", "black")
  text_color <- ifelse(is_sig, ifelse(direction == "UP", "red", "blue"), "black")
  
  cluster_direction_all <- rbind(cluster_direction_all, data.frame(
    Cluster = clust,
    Direction = direction,
    LineColor = line_color,
    TextColor = text_color
  ))
}

# Add direction and colors to mean trajectory data
mean_traj_all <- merge(mean_traj_all, cluster_direction_all, by = "Cluster")

# Create significance labels for each cluster with direction-based colors
sig_labels <- data.frame()
for (clust in 1:optimal_k) {
  sig_comparisons <- c()
  if (combined_stats$D3_Sig[clust]) sig_comparisons <- c(sig_comparisons, "D3")
  if (combined_stats$D14_Sig[clust]) sig_comparisons <- c(sig_comparisons, "D14")
  if (combined_stats$D30_Sig[clust]) sig_comparisons <- c(sig_comparisons, "D30")
  
  if (length(sig_comparisons) > 0) {
    label_text <- paste(sig_comparisons, collapse = ", ")
  } else {
    label_text <- "NS"
  }
  
  # Get y position for label (top of plot)
  cluster_data <- all_clusters_data[all_clusters_data$Cluster == clust, ]
  y_pos <- max(cluster_data$Expression, na.rm = TRUE) * 0.95
  
  # Get text color from cluster_direction_all
  text_color <- cluster_direction_all$TextColor[cluster_direction_all$Cluster == clust]
  
  sig_labels <- rbind(sig_labels, data.frame(
    Cluster = clust,
    Label = label_text,
    x = 2.5,  # Center position
    y = y_pos,
    Significant = combined_stats$Any_Significant[clust],
    TextColor = text_color
  ))
}

# Create combined plot
p_combined <- ggplot() +
  # Individual metabolite lines (light gray)
  geom_line(data = all_clusters_data,
            aes(x = Timepoint, y = Expression, group = Metabolite),
            color = "gray70", alpha = 0.2, size = 0.3) +
  # Black dots for each individual data point
  geom_point(data = all_clusters_data,
             aes(x = Timepoint, y = Expression),
             color = "black", size = 0.5, alpha = 0.3) +
  # Mean trajectory lines (RED for significant, BLACK for NS)
  geom_line(data = mean_traj_all,
            aes(x = Timepoint, y = Expression, group = 1),
            color = mean_traj_all$LineColor, size = 0.8) +
  geom_point(data = mean_traj_all,
             aes(x = Timepoint, y = Expression),
             color = mean_traj_all$LineColor, size = 2) +
  # Horizontal line at y=0
  geom_hline(yintercept = 0, linetype = "solid", color = "gray50", size = 0.3) +
  # Add significance labels (RED=sig UP, BLUE=sig DOWN, BLACK=NS)
  geom_text(data = sig_labels,
            aes(x = x, y = y, label = Label),
            color = sig_labels$TextColor,
            size = 3.5, fontface = "bold", hjust = 0.5, vjust = 1) +
  # Facet by cluster
  facet_wrap(~ Cluster, ncol = 6, scales = "free_y",
             labeller = labeller(Cluster = function(x) paste0("Cluster ", x))) +
  # Theme
  theme_minimal(base_size = 10) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    strip.text = element_text(face = "bold", size = 9),
    strip.background = element_rect(fill = "gray90", color = NA),
    axis.line = element_line(color = "black", size = 0.3)
  ) +
  labs(
    title = "Metabolite Expression Trajectories - All Clusters (HILIC)",
    subtitle = "Significant clusters: RED line. Labels: RED=Up, BLUE=Down, BLACK=NS",
    x = "Sample",
    y = "Normalized Expression"
  )

# Save combined plot
ggsave("Jan11_2026/plots/metabolite/trajectory_all_clusters_combined_HILIC.pdf",
       plot = p_combined, width = 18, height = 14, device = "pdf")



### COMBINED PLOT - SIGNIFICANT CLUSTERS ONLY (3 COLUMNS)####

cat("\nCreating combined trajectory plot (significant clusters only)...\n")

# Filter for significant clusters only
sig_cluster_ids <- which(combined_stats$Any_Significant)
cat("Number of significant clusters:", length(sig_cluster_ids), "\n")
cat("Significant cluster IDs:", paste(sig_cluster_ids, collapse = ", "), "\n")

if (length(sig_cluster_ids) == 0) {
  cat("Warning: No significant clusters found!\n")
} else {
  
  # Prepare data for significant clusters only
  sig_clusters_data <- data.frame()
  
  for (clust in sig_cluster_ids) {
    cluster_metabolites <- hilic_matrix_scaled[gene_clusters == clust, , drop = FALSE]
    
    plot_data <- data.frame(cluster_metabolites)
    plot_data$Metabolite <- rownames(cluster_metabolites)
    plot_data$Cluster <- clust
    plot_data$Significant <- combined_stats$Any_Significant[clust]
    
    plot_data_long <- melt(plot_data, 
                           id.vars = c("Metabolite", "Cluster", "Significant"),
                           variable.name = "Sample",
                           value.name = "Expression")
    
    plot_data_long$Timepoint <- sample_annotation$sample[
      match(plot_data_long$Sample, rownames(sample_annotation))
    ]
    
    sig_clusters_data <- rbind(sig_clusters_data, plot_data_long)
  }
  
  # Calculate mean trajectories for significant clusters
  mean_traj_sig <- aggregate(Expression ~ Timepoint + Cluster + Significant, 
                             data = sig_clusters_data, 
                             FUN = mean)
  mean_traj_sig$Timepoint <- factor(mean_traj_sig$Timepoint, 
                                    levels = c("UT", "D3", "D14", "D30"))
  
  # Determine cluster direction (UP or DOWN) based on mean expression at D30 vs UT
  cluster_direction <- data.frame()
  for (clust in sig_cluster_ids) {
    clust_data <- mean_traj_sig[mean_traj_sig$Cluster == clust, ]
    ut_expr <- clust_data$Expression[clust_data$Timepoint == "UT"]
    d30_expr <- clust_data$Expression[clust_data$Timepoint == "D30"]
    
    direction <- ifelse(d30_expr > ut_expr, "UP", "DOWN")
    color <- ifelse(direction == "UP", "red", "blue")
    
    cluster_direction <- rbind(cluster_direction, data.frame(
      Cluster = clust,
      Direction = direction,
      Color = color
    ))
  }
  
  # Add direction and color to mean trajectory data
  mean_traj_sig <- merge(mean_traj_sig, cluster_direction, by = "Cluster")
  
  # Create significance labels for significant clusters with direction-based colors
  sig_labels_only <- data.frame()
  for (clust in sig_cluster_ids) {
    sig_comparisons <- c()
    if (combined_stats$D3_Sig[clust]) sig_comparisons <- c(sig_comparisons, "D3")
    if (combined_stats$D14_Sig[clust]) sig_comparisons <- c(sig_comparisons, "D14")
    if (combined_stats$D30_Sig[clust]) sig_comparisons <- c(sig_comparisons, "D30")
    
    label_text <- paste(sig_comparisons, collapse = ", ")
    
    # Get y position for label (top of plot)
    cluster_data <- sig_clusters_data[sig_clusters_data$Cluster == clust, ]
    y_pos <- max(cluster_data$Expression, na.rm = TRUE) * 0.95
    
    # Get cluster direction and color
    clust_dir <- cluster_direction$Direction[cluster_direction$Cluster == clust]
    clust_color <- cluster_direction$Color[cluster_direction$Cluster == clust]
    
    sig_labels_only <- rbind(sig_labels_only, data.frame(
      Cluster = clust,
      Label = label_text,
      x = 2.5,  # Center position
      y = y_pos,
      Direction = clust_dir,
      Color = clust_color
    ))
  }
  
  # Calculate number of rows for 3 columns
  n_sig_clusters <- length(sig_cluster_ids)
  n_rows <- ceiling(n_sig_clusters / 3)
  
  cat("Creating plot with", n_sig_clusters, "clusters in", n_rows, "rows and 3 columns\n")
  
  # Create combined plot for significant clusters only
  p_sig_only <- ggplot() +
    # Individual metabolite lines (light gray)
    geom_line(data = sig_clusters_data,
              aes(x = Timepoint, y = Expression, group = Metabolite),
              color = "gray70", alpha = 0.2, size = 0.3) +
    # Black dots for each individual data point
    geom_point(data = sig_clusters_data,
               aes(x = Timepoint, y = Expression),
               color = "black", size = 0.5, alpha = 0.3) +
    # Mean trajectory lines (thinner red line)
    geom_line(data = mean_traj_sig,
              aes(x = Timepoint, y = Expression, group = 1),
              color = "red", size = 0.8) +
    geom_point(data = mean_traj_sig,
               aes(x = Timepoint, y = Expression),
               color = "red", size = 2) +
    # Horizontal line at y=0
    geom_hline(yintercept = 0, linetype = "solid", color = "gray50", size = 0.3) +
    # Add significance labels with direction-based colors (UP=red, DOWN=blue)
    geom_text(data = sig_labels_only,
              aes(x = x, y = y, label = Label),
              color = sig_labels_only$Color,
              size = 3.5, fontface = "bold", hjust = 0.5, vjust = 1) +
    # Facet by cluster - 3 columns
    facet_wrap(~ Cluster, ncol = 3, scales = "free_y",
               labeller = labeller(Cluster = function(x) paste0("Cluster ", x))) +
    # Theme
    theme_minimal(base_size = 12) +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA),
      strip.text = element_text(face = "bold", size = 11),
      strip.background = element_rect(fill = "gray90", color = NA),
      axis.line = element_line(color = "black", size = 0.3),
      axis.text = element_text(size = 10),
      axis.title = element_text(size = 12, face = "bold"),
      plot.title = element_text(hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5)
    ) +
    labs(
      title = "Metabolite Expression Trajectories - Significant Clusters Only (HILIC)",
      subtitle = paste0("Showing ", n_sig_clusters, " significant clusters (p<0.05).\n",
                        "Labels indicate which comparisons are significant (Red=Up, Blue=Down)."),
      x = "Sample",
      y = "Normalized Expression"
    )
  
  # Save significant clusters only plot
  # Adjust height based on number of rows
  plot_width <- 8  # Fixed width for 3 columns
  plot_height <- min(9, 4 * n_rows)
  
  ggsave("Jan11_2026/plots/metabolite/trajectory_significant_clusters_only_HILIC.pdf",
         plot = p_sig_only, width = plot_width, height = plot_height, device = "pdf")
  
  cat("✓ Significant clusters only plot created\n")
  cat("  Saved as: Jan11_2026/plots/metabolite/trajectory_significant_clusters_only_HILIC.pdf\n")
  cat("  Dimensions:", plot_width, "x", plot_height, "inches\n")
  
  # Print the plot
  print(p_sig_only)
}
