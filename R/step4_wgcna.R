# =============================================================================
# WGCNA Analysis of Transcriptomic and Metabolite Data
# Author: Rudramani Pokhrel
# Date: 2023-12-20
# =============================================================================

# =============================================================================
# 1. IMPORT LIBRARIES
# =============================================================================

library(WGCNA)
library(tidyverse)
library(dendextend)
library(flashClust)
library(DESeq2)
library(pheatmap)
library(reshape2)
library(matrixStats)
library(gridExtra)
library(CorLevelPlot)


rm(list=ls())
allowWGCNAThreads() # allow multi-threading
setwd("~/work/essential/Limesand_multiomics/Reproducible/")
# =============================================================================
# 2. READ RNA COUNT DATA
# =============================================================================

count <- read.csv("data/count_voom_normalized_with_sigRNA.csv", row.names = 1)
dim(count)
# 2237 significant RNAs p.adj < 0.01
count[1:5,1:6]

# Read metadata
phenoData <- read.csv("data/meta_for_wgcna.csv", row.names = 1)

# Check if columns of count match with rows of phenoData
any(colnames(count) == rownames(phenoData))
identical(colnames(count), rownames(phenoData))

# =============================================================================
# 3. READ METABOLITE DATA AND COMBINE WITH RNA DATA
# =============================================================================

mb <- read.csv("data/hilic_rp_with_sig_metabolite.csv", row.names = 1)
dim(mb)

# check sample order
any(colnames(mb) == colnames(count))
identical(colnames(mb), colnames(count))

# Combine RNA and metabolite data
combined <- rbind(count, mb)
dim(combined)
head(combined)

# Scale the data sample-wise
combinedt <- scale(combined)
dim(combinedt)
colMeans(combinedt)
colSds(combinedt)


# Optional: save scaled data
# write.csv(combinedt, "data/gene_metabolite_combined_scaled.csv")

# =============================================================================
# 4. PCA PLOT ON COMBINED DATA
# =============================================================================

state <- factor(phenoData$sample, levels = c("UT", "D3", "D14", "D30"))
state
table(state)
# state
# UT  D3 D14 D30 
# 7   7   7   8 
colnames(combinedt)
pca <- prcomp(t(combinedt))
pca.dat <- pca$x
pca.var <- pca$sdev^2
pca.var.percent <- round(pca.var/sum(pca.var)*100, digits = 2)

pca.dat <- data.frame(pca.dat)
ggplot(pca.dat, aes(PC1, PC2, color = state)) +
  geom_point() +
  stat_ellipse(level = 0.95, geom = "polygon", alpha = 0.1) +
  labs(x = paste0("PC1: ", pca.var.percent[1], "%"),
       y = paste0("PC2: ", pca.var.percent[2], "%")) +
  coord_fixed()
ggsave("Jan11_2026/plots/wgcna/pca_all.pdf", width = 5 , height = 5)
# =============================================================================
# 5. NETWORK CONSTRUCTION - SOFT THRESHOLDING POWER SELECTION
# =============================================================================

data.norm.filt <- t(combinedt)
power <- c(c(1:20), seq(20, 50, 2))

sft <- pickSoftThreshold(data.norm.filt, 
                         powerVector = power,
                         networkType = "signed",
                         verbose = 5)

# Optional: save sft object
# save(sft, file = "data/gene_hilic_sft_scaled.rda")
# load("data/gene_hilic_sft_scaled.rda")

sft.data <- sft$fitIndices

# Plot R^2 and connectivity
p1 <- ggplot(sft.data, aes(Power, SFT.R.sq, label = Power)) +
  geom_point() +
  geom_text(nudge_y = 0.1) +
  geom_hline(yintercept = 0.9, color = "red") +
  labs(x = "Power", y = "Scale free topology model fit, signed R^2") +
  theme_classic() +
  geom_vline(xintercept = 15, color = "red", linetype = "dashed")

p2 <- ggplot(sft.data, aes(Power, mean.k., label = Power)) +
  geom_point() +
  geom_text(nudge_y = 0.1) +
  labs(x = "Power", y = "Mean Connectivity") +
  theme_classic() +
  geom_vline(xintercept = 15, color = "red", linetype = "dashed")


p_combined <- grid.arrange(p1, p2, nrow = 2)

ggsave(
  filename = "Jan11_2026/plots/wgcna/soft_power.pdf",
  plot = p_combined,
  width = 6,
  height = 6.5
)
# =============================================================================
# 6. APPLY WGCNA BLOCKWISE MODULE FUNCTION
# =============================================================================

# Convert matrix to numeric
data.norm.filt[] <- sapply(data.norm.filt, as.numeric)
soft_power <- 15
temp_cor <- cor # to prevent namespace error
cor <- WGCNA::cor

dim(data.norm.filt)

# Run blockwise modules
bwnet <- blockwiseModules(data.norm.filt, 
                          maxBlockSize = 4009,
                          TOMType = "signed",
                          power = soft_power,
                          mergeCutHeight = 0.50,
                          numericLabels = FALSE,
                          randomSeed = 123,
                          verbose = 3)

# Set back correlation to normal R function
cor <- temp_cor

# Optional: save bwnet object
# save(bwnet, file = "data/gene_hilic_bwnet_scaled.rda")
# load("data/gene_hilic_bwnet_scaled.rda")

# =============================================================================
# 7. MODULE EIGENGENES AND DENDOGRAM
# =============================================================================

# Module Eigengenes
module_eigengenes <- bwnet$MEs
print(module_eigengenes)

# Number of genes for each module
table(bwnet$colors)

# Plot the dendogram and module colors
pdf("Jan11_2026/plots/wgcna/clusterdendogram.pdf",
    height = 4, width = 6)
plotDendroAndColors(bwnet$dendrograms[[1]],
                    colors = cbind(bwnet$unmergedColors, bwnet$colors),
                    groupLabels = c("unmerged", "merged"),
                    dendroLabels = FALSE,
                    addGuide = TRUE,
                    hang = 0.03,
                    guideHang = 0.05)

dev.off()
# =============================================================================
# 8. RELATE MODULES WITH TRAITS
# =============================================================================

# Create numerical/binary traits
traits <- phenoData %>% 
  dplyr::mutate(data.UT.vs.all = ifelse(grepl("UT", sample), 1, 0)) %>%
  dplyr::select(2)

# Binarize categorical variables
phenoData$sample <- factor(phenoData$sample,
                            levels = c("UT", "D3", "D14", "D30"))

table(phenoData$sample)

day.out <- binarizeCategoricalColumns(phenoData$sample,
                                      includePairwise = FALSE,
                                      includeLevelVsAll = TRUE,
                                      minCount = 1)

colnames(day.out)

# Merge traits
traits <- cbind(traits, day.out)
colnames(traits) <- c("UT", "D3", "D14", "D30")

# Define numbers of genes and samples
nSamples <- nrow(data.norm.filt)
nGenes <- ncol(data.norm.filt)

# Calculate module-trait correlation
module.train.corr <- cor(module_eigengenes, traits, use = "p")
module.train.corr.pvals <- corPvalueStudent(module.train.corr, nSamples)

# =============================================================================
# 9. VISUALIZE MODULE-TRAIT CORRELATIONS WITH HEATMAP
# =============================================================================

heatmap.data <- merge(module_eigengenes, traits, by = "row.names")
head(heatmap.data)

heatmap.data <- heatmap.data %>% 
  column_to_rownames(var = "Row.names")

names(heatmap.data)
pdf("Jan11_2026/plots/wgcna/heatmap_cor.pdf",
    height = 4, width = 5)
CorLevelPlot(heatmap.data,
             x = names(heatmap.data)[11:14], # traits
             y = names(heatmap.data)[1:9],   # modules
             col = c("blue1", "skyblue", "white", "pink", "red"),
             rotLabX = 0)
dev.off()
# =============================================================================
# 10. FIND HUB GENES IN BLUE MODULE
# =============================================================================

col <- "blue"
dim(module_eigengenes)
colors <- bwnet$colors
colors <- colors[colors == col]

data <- data.norm.filt[, names(colors)]

# Correlation between sample and data
sample_numeric <- as.numeric(factor(phenoData$sample, 
                                    levels = c("UT", "D3", "D14", "D30")))
GS3 <- as.numeric(cor(sample_numeric, data, method = "pearson"))

MM <- cor(module_eigengenes[1:9], data, use = 'p')
MM_blue <- MM[c("MEblue"), ]

f <- data.frame(GS3)
f$gene <- names(colors)
colnames(f) <- c("corr", "gene")
f$MM <- MM_blue

ft <- f

# Define color based on conditions
ft$color <- ifelse(ft$corr > 0.5 & ft$MM > 0.5, "red", "black")

# Create scatter plot
ggplot(ft, aes(y = corr, x = MM, color = color)) +
  geom_point() +
  scale_color_identity() +
  labs(
    title = "Blue Module - Hub Genes",
    y = "RNA / Metabolite Significance",
    x = "Module Membership"
  ) +
  theme(
    axis.text = element_text(size = 14),
    axis.title = element_text(size = 16),
    plot.title = element_text(size = 18, hjust = 0.5)
  )
ggsave("Jan11_2026/plots/wgcna/blue_module_hub_genes.pdf",
       width = 4, height = 4)

ft_sig <- ft %>% 
     dplyr::filter(corr > 0.5 & MM > 0.5)
write.csv(ft_sig, "Jan11_2026/data/wgcna/blue_module_sig_hub_genes.csv")

# =============================================================================
# 11. FIND HUB GENES IN TURQUOISE MODULE
# =============================================================================

col <- "turquoise"
colors <- bwnet$colors
colors <- colors[colors == col]

data <- data.norm.filt[, names(colors)]
GS4 <- as.numeric(cor(sample_numeric, data, method = "pearson"))

MM <- cor(module_eigengenes[1:9], data, use = 'p')
MM_turquoise <- MM[c("MEturquoise"), ]

f <- data.frame(GS4)
f$gene <- names(colors)
colnames(f) <- c("corr", "gene")
f$MM <- MM_turquoise

ft <- f

# Define color based on conditions
ft$color <- ifelse(ft$corr > 0.5 & ft$MM < -0.5, "red",
                   ifelse(ft$corr < -0.5 & ft$MM > 0.5, "blue", "black"))

# Create scatter plot
ggplot(ft, aes(x = MM, y = corr, color = color)) +
  geom_point() +
  scale_color_identity() +
  labs(
    title = "Turquoise Module - Hub Genes",
    y = "RNA / Metabolite Significance",
    x = "Module Membership"
  ) +
  theme(
    axis.text = element_text(size = 14),
    axis.title = element_text(size = 16),
    plot.title = element_text(size = 18, hjust = 0.5)
  )
ggsave("Jan11_2026/plots/wgcna/Turquoise_module_hub_genes.pdf",
       width = 4, height = 4)

head(ft)
# Filter hub genes
ft_blue <- ft %>% dplyr::filter(corr < -0.5 & MM > 0.5 )
head(ft_blue)
write.csv(ft_blue, "Jan11_2026/data/wgcna/Turquoise_module_sig_hub_BLUE_genes.csv")


ft_red <- ft %>% dplyr::filter(corr > 0.5 & MM < -0.5 )
head(ft_red)
write.csv(ft_red, "Jan11_2026/data/wgcna/Turquoise_module_sig_hub_RED_genes.csv")


# Optional: save filtered hub genes
# write.csv(ft, "data/turquoise_GS_MM_filtered_opposite.csv")

# =============================================================================
# 12. CORRELATION HEATMAP BETWEEN MODULES
# =============================================================================

cormat <- cor(bwnet$MEs, bwnet$MEs, "p")
me_cor <- cor(bwnet$MEs, bwnet$MEs, "p")

reorder_cormat <- function(cormat){
  dd <- as.dist((1 - cormat)/2)
  hc <- hclust(dd)
  cormat <- cormat[hc$order, hc$order]
}

# Reorder the correlation matrix
cormat <- reorder_cormat(me_cor)

# Remove Grey Module
cormat <- cormat[c(1, 2, c(4:10)), c(1, 2, c(4:10))]
color_breaks <- seq(-1, 1, length.out = 101)
pdf("Jan11_2026/plots/wgcna/module_module_heatmap.pdf",
    height = 4, width = 5)
pheatmap(cormat,
         color = colorRampPalette(c("blue", "white", "red"))(100),
         breaks = color_breaks)

dev.off()
# =============================================================================
# 13. CLUSTERING OF MODULE EIGENGENES
# =============================================================================

head(module_eigengenes)

# Remove the grey module
MEDiss <- 1 - cor(module_eigengenes[1:9])
METree <- flashClust(as.dist(MEDiss), method = "average")
pdf("Jan11_2026/plots/wgcna/clustering_of_modules.pdf", height = 5, width = 5)
plot(METree, main = "Clustering of modules", xlab = "", sub = "")
dev.off()
# =============================================================================
# 14. PLOTTING NUMBER OF GENES IN EACH MODULE
# =============================================================================

tab <- data.frame(bwnet$colors)

dim(count)
dim(mb)
tab$molecule <- c(rep("gene", 2237), rep("metabolite", 1772))
tab <- tab[!tab$bwnet.colors %in% c("grey"), ]
head(tab)

color_counts <- table(tab$molecule, tab$bwnet.colors)
cc <- data.frame(color_counts)

colnames(cc) <- c("molecule", "color", "Freq")

ggplot(cc, aes(x = color, y = Freq, fill = molecule)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(title = "Genes and Metabolites Count",
       x = "Module Color",
       y = "Count") +
  scale_fill_manual(values = c("gene" = "red", "metabolite" = "blue")) +
  theme_bw() + 
  theme(axis.text.x = element_text(angle = 60, vjust = 1, 
                                   size = 12, hjust = 1),
        axis.text.y = element_text(angle = 0, vjust = 0.3, 
                                   size = 12, hjust = 1),
        legend.text = element_text(size = 14),
        plot.title = element_text(size = 18, hjust = 0.5))

ggsave("Jan11_2026/plots/wgcna/no_of_molecules_in_modules.pdf",
       height = 4, width = 5)
# =============================================================================
# END OF SCRIPT
# =============================================================================

# =============================================================================
# 16. Turquoise Module CIRCADIAN GENE NETWORK ANALYSIS - METABOLITE CONNECTIVITY
# =============================================================================

# Define circadian genes by their actual gene names
# These name are extraced from pathways data
circadian_genes_red <- c("Cry2", "Per3", "Dbp", "Nr1d1", "Bhlhe41")
circadian_genes_blue <- c("Cry1", "Arntl", "Nfil3")

all_circadian_genes <- c(circadian_genes_red, circadian_genes_blue)

# Check which circadian genes are present in the data
circadian_in_data <- all_circadian_genes[all_circadian_genes %in% colnames(data.norm.filt)]
cat("Circadian genes found in dataset:", length(circadian_in_data), "\n")
print(circadian_in_data)

# ----- 16.1: Calculate Intramodular Connectivity (FULL NETWORK) -----
# Calculate adjacency matrix for full network
adjacency <- adjacency(data.norm.filt, 
                       power = soft_power, 
                       type = "signed")

# Calculate connectivity measures
connectivity <- intramodularConnectivity(adjacency, bwnet$colors)

# Extract connectivity for circadian genes
if(length(circadian_in_data) > 0) {
  circadian_connectivity <- connectivity[circadian_in_data, ]
  circadian_connectivity$gene <- rownames(circadian_connectivity)
  circadian_connectivity$module <- bwnet$colors[circadian_in_data]
  
  # Add gene group (red or blue)
  circadian_connectivity$group <- ifelse(circadian_connectivity$gene %in% circadian_genes_red, 
                                         "Red_Group", "Blue_Group")
  
  print("Circadian gene connectivity:")
  print(circadian_connectivity)
  
  write.csv(circadian_connectivity, 
            "Jan11_2026/data/wgcna/circadian_gene_connectivity.csv")
}

# ----- 16.5.2: Gene-Metabolite Correlations (TURQUOISE MODULE ONLY) -----
cat("\n=== Gene-Metabolite Correlations for Turquoise Module ===\n")

# Get turquoise module members
turquoise_features <- names(bwnet$colors[bwnet$colors == "turquoise"])

# Separate turquoise genes and metabolites
turquoise_genes_only <- turquoise_features[turquoise_features %in% colnames(data.norm.filt)[1:2237]]
turquoise_metabolites <- turquoise_features[turquoise_features %in% colnames(data.norm.filt)[2238:ncol(data.norm.filt)]]

cat("Turquoise module genes:", length(turquoise_genes_only), "\n")
cat("Turquoise module metabolites:", length(turquoise_metabolites), "\n")

# Extract turquoise gene and metabolite data
gene_data_turq <- data.norm.filt[, turquoise_genes_only]
metabolite_data_turq <- data.norm.filt[, turquoise_metabolites]

# Calculate gene-metabolite correlations (TURQUOISE ONLY)
gene_metabolite_cor_turq <- cor(gene_data_turq, metabolite_data_turq, use = "pairwise.complete.obs")

# Extract correlations for circadian genes
circadian_genes_present <- circadian_in_data[circadian_in_data %in% rownames(gene_metabolite_cor_turq)]

if(length(circadian_genes_present) > 0) {
  circadian_metabolite_cor <- gene_metabolite_cor_turq[circadian_genes_present, , drop = FALSE]
  
  # Find significant metabolite connections (|r| > 0.6)
  significant_threshold <- 0.6
  
  circadian_met_links <- list()
  
  for(gene in circadian_genes_present) {
    sig_metabolites <- which(abs(circadian_metabolite_cor[gene, ]) > significant_threshold)
    
    if(length(sig_metabolites) > 0) {
      met_df <- data.frame(
        gene = gene,
        gene_group = ifelse(gene %in% circadian_genes_red, "Red_Group", "Blue_Group"),
        metabolite = names(sig_metabolites),
        correlation = circadian_metabolite_cor[gene, sig_metabolites],
        module = bwnet$colors[gene]
      )
      circadian_met_links[[gene]] <- met_df
    }
  }
  
  # Combine all links
  all_circadian_met_links <- do.call(rbind, circadian_met_links)
  
  print(paste("Total circadian gene-metabolite links (|r| > 0.6, Turquoise only):", 
              nrow(all_circadian_met_links)))
  
  write.csv(all_circadian_met_links, 
            "Jan11_2026/data/wgcna/circadian_metabolite_connections_turquoise.csv",
            row.names = FALSE)
  
  # Summary table by gene
  summary_table <- all_circadian_met_links %>%
    group_by(gene, gene_group, module) %>%
    summarise(
      n_metabolites = n(),
      mean_correlation = mean(abs(correlation)),
      max_correlation = max(abs(correlation)),
      min_correlation = min(abs(correlation)),
      .groups = "drop"
    ) %>%
    arrange(gene_group, desc(n_metabolites))
  
  print("Summary of circadian gene-metabolite connections (Turquoise):")
  print(summary_table)
  
  write.csv(summary_table, 
            "Jan11_2026/data/wgcna/circadian_metabolite_summary_turquoise.csv",
            row.names = FALSE)
  
  # Summary by group
  group_summary <- all_circadian_met_links %>%
    group_by(gene_group) %>%
    summarise(
      n_genes = n_distinct(gene),
      total_metabolite_links = n(),
      avg_links_per_gene = n() / n_distinct(gene),
      mean_correlation = mean(abs(correlation)),
      .groups = "drop"
    )
  
  print("\nSummary by circadian gene group (Turquoise):")
  print(group_summary)
  
  write.csv(group_summary,
            "Jan11_2026/data/wgcna/circadian_group_summary_turquoise.csv",
            row.names = FALSE)
}

# ----- 11.5.3: Network Topology Analysis (FULL NETWORK) -----
# Calculate betweenness centrality
library(igraph)

# Create network graph (using a threshold to reduce edges)
adjacency_threshold <- adjacency
adjacency_threshold[adjacency_threshold < 0.1] <- 0

network_graph <- graph_from_adjacency_matrix(adjacency_threshold,
                                             mode = "undirected",
                                             weighted = TRUE,
                                             diag = FALSE)

# Calculate betweenness centrality
betweenness_all <- betweenness(network_graph, directed = FALSE)

# Extract for circadian genes
if(length(circadian_in_data) > 0) {
  circadian_betweenness <- betweenness_all[circadian_in_data]
  
  # Calculate relative betweenness (compared to module average)
  module_betweenness <- data.frame(
    gene = names(betweenness_all),
    betweenness = betweenness_all,
    module = bwnet$colors[names(betweenness_all)]
  )
  
  # Module averages
  module_avg_betweenness <- module_betweenness %>%
    group_by(module) %>%
    summarise(avg_betweenness = mean(betweenness, na.rm = TRUE))
  
  # Combine with circadian gene info
  circadian_topology <- data.frame(
    gene = names(circadian_betweenness),
    gene_group = ifelse(names(circadian_betweenness) %in% circadian_genes_red, 
                        "Red_Group", "Blue_Group"),
    betweenness = circadian_betweenness,
    module = bwnet$colors[names(circadian_betweenness)]
  ) %>%
    left_join(module_avg_betweenness, by = "module") %>%
    mutate(fold_vs_module_avg = betweenness / avg_betweenness) %>%
    arrange(gene_group, desc(betweenness))
  
  print("\nCircadian gene betweenness centrality:")
  print(circadian_topology)
  
  write.csv(circadian_topology,
            "Jan11_2026/data/wgcna/circadian_betweenness.csv",
            row.names = FALSE)
}

# ----- 11.5.4: Visualize Circadian Gene Network Position -----
# Enhanced turquoise module plot with circadian genes highlighted
col <- "turquoise"
colors <- bwnet$colors
colors_turq <- colors[colors == col]

data_turq <- data.norm.filt[, names(colors_turq)]
GS_turq <- as.numeric(cor(sample_numeric, data_turq, method = "pearson"))

MM <- cor(module_eigengenes[1:9], data_turq, use = 'p')
MM_turquoise <- MM[c("MEturquoise"), ]

f_turq <- data.frame(
  gene = names(colors_turq),
  GS = GS_turq,
  MM = MM_turquoise
)

# Add circadian gene labels
f_turq$gene_type <- ifelse(f_turq$gene %in% circadian_genes_red, "Circadian_Red",
                           ifelse(f_turq$gene %in% circadian_genes_blue, "Circadian_Blue",
                                  "Other"))

# Add gene labels for plotting
f_turq$label <- ifelse(f_turq$gene_type != "Other", f_turq$gene, "")

# Create enhanced plot
p <- ggplot(f_turq, aes(x = MM, y = GS)) +
  geom_point(data = subset(f_turq, gene_type == "Other"), 
             color = "black", alpha = 0.5, size = 1) +
  geom_point(data = subset(f_turq, gene_type == "Circadian_Red"), 
             color = "red", size = 3) +
  geom_point(data = subset(f_turq, gene_type == "Circadian_Blue"), 
             color = "blue", size = 3) +
  ggrepel::geom_text_repel(data = subset(f_turq, gene_type != "Other"),
                           aes(label = label),
                           size = 3,
                           max.overlaps = 20) +
  labs(
    title = "Turquoise Module - Hub Genes",
    y = "RNA / Metabolite Significance",
    x = "Module Membership"
  ) +
  theme_bw() +
  theme(
    axis.text = element_text(size = 14),
    axis.title = element_text(size = 16),
    plot.title = element_text(size = 18, hjust = 0.5)
  )
print(p)
ggsave("Jan11_2026/plots/wgcna/Turquoise_module_circadian_highlighted.pdf",
       width = 6, height = 5)

# ----- 16.5: Network Disruption Analysis -----
# Calculate network metrics with and without circadian genes
full_network_density <- sum(adjacency > 0.1) / (ncol(adjacency)^2)

# Remove circadian genes
genes_to_keep <- !colnames(adjacency) %in% circadian_in_data
adjacency_no_circadian <- adjacency[genes_to_keep, genes_to_keep]

reduced_network_density <- sum(adjacency_no_circadian > 0.1) / 
  (ncol(adjacency_no_circadian)^2)

network_disruption <- (full_network_density - reduced_network_density) / 
  full_network_density * 100

cat("\n=== Network Disruption Analysis ===\n")
cat("Circadian genes analyzed:", paste(circadian_in_data, collapse = ", "), "\n")
cat("Full network density:", full_network_density, "\n")
cat("Network density without circadian genes:", reduced_network_density, "\n")
cat("Network disruption (%):", network_disruption, "\n\n")

# Save summary report
disruption_report <- data.frame(
  metric = c("Circadian genes analyzed",
             "Full network density", 
             "Density without circadian genes", 
             "Network disruption (%)"),
  value = c(paste(circadian_in_data, collapse = ", "),
            as.character(full_network_density), 
            as.character(reduced_network_density), 
            as.character(network_disruption))
)

write.csv(disruption_report,
          "Jan11_2026/data/wgcna/network_disruption_analysis.csv",
          row.names = FALSE)

# =============================================================================
# 16.7: TOM ANALYSIS - TURQUOISE MODULE ONLY
# =============================================================================
cat("\n=== Calculating TOM for Turquoise Module ONLY ===\n")

# ----- Subset Data to Turquoise Module -----
data_turquoise <- data.norm.filt[, turquoise_features]

cat("Features in turquoise module:", length(turquoise_features), "\n")
cat("  - Genes:", length(turquoise_genes_only), "\n")
cat("  - Metabolites:", length(turquoise_metabolites), "\n")

# ----- Calculate Adjacency for Turquoise Only -----
adjacency_turquoise <- adjacency(data_turquoise, 
                                 power = soft_power, 
                                 type = "signed")

# ----- Calculate TOM for Turquoise Only -----
TOM_turquoise <- TOMsimilarity(adjacency_turquoise, TOMType = "signed")
colnames(TOM_turquoise) <- colnames(data_turquoise)
rownames(TOM_turquoise) <- colnames(data_turquoise)

cat("TOM matrix dimensions:", dim(TOM_turquoise), "\n")

# ----- Extract TOM scores for Circadian Genes vs Turquoise Metabolites -----
circadian_genes_in_turquoise <- circadian_in_data[circadian_in_data %in% turquoise_genes_only]
cat("\nCircadian genes in turquoise:", length(circadian_genes_in_turquoise), "\n")
print(circadian_genes_in_turquoise)

if(length(circadian_genes_in_turquoise) == 0) {
  cat("WARNING: No circadian genes found in turquoise module!\n")
} else {
  # Extract TOM scores
  circadian_metabolite_TOM <- TOM_turquoise[circadian_genes_in_turquoise, 
                                            turquoise_metabolites, 
                                            drop = FALSE]
  
  cat("TOM subset dimensions:", dim(circadian_metabolite_TOM), "\n")
  
  # ----- Create Table 1: All Circadian-Metabolite TOM Connections -----
  all_connections <- data.frame()
  
  for(gene in circadian_genes_in_turquoise) {
    for(met in turquoise_metabolites) {
      connection_score <- circadian_metabolite_TOM[gene, met]
      
      all_connections <- rbind(all_connections, data.frame(
        Gene = gene,
        Metabolite = met,
        Gene_Metabolite_Connection_Score = connection_score
      ))
    }
  }
  
  # Sort by connection score
  all_connections <- all_connections %>%
    arrange(desc(Gene_Metabolite_Connection_Score))
  
  cat("\nTotal gene-metabolite pairs:", nrow(all_connections), "\n")
  
  # Save full table
  write.csv(all_connections,
            "Jan11_2026/data/wgcna/Turquoise_Circadian_Metabolite_TOM_All.csv",
            row.names = FALSE)
  
  # ----- Apply 0.1 Cutoff and Group by Circadian Gene -----
  cutoff_threshold <- 0.1
  
  # Filter connections above cutoff
  filtered_connections <- all_connections %>%
    filter(Gene_Metabolite_Connection_Score > cutoff_threshold)
  
  cat("\n=== After applying cutoff of", cutoff_threshold, "===\n")
  cat("Connections above cutoff:", nrow(filtered_connections), "\n")
  cat("Unique metabolites above cutoff:", 
      length(unique(filtered_connections$Metabolite)), "\n")
  
  # ----- Create Table 2: Metabolite Total Scores (Using Only Cutoff Metabolites) -----
  # Get metabolites that passed the cutoff
  cutoff_metabolites <- unique(filtered_connections$Metabolite)
  
  # Calculate total connection score for each metabolite across all circadian genes
  # BUT ONLY for connections that passed the cutoff
  metabolite_total_scores <- filtered_connections %>%
    group_by(Metabolite) %>%
    summarise(
      Connection_Score_to_Circadian_Rhythm_Genes = sum(Gene_Metabolite_Connection_Score),
      n_circadian_genes_connected = n(),
      mean_connection_score = mean(Gene_Metabolite_Connection_Score),
      max_connection_score = max(Gene_Metabolite_Connection_Score),
      .groups = "drop"
    ) %>%
    arrange(desc(Connection_Score_to_Circadian_Rhythm_Genes))
  
  cat("\nMetabolites with connections > cutoff:", nrow(metabolite_total_scores), "\n")
  cat("Top 10 metabolites by total connection score:\n")
  print(head(metabolite_total_scores, 10))
  
  # Save metabolite summary
  write.csv(metabolite_total_scores,
            "Jan11_2026/data/wgcna/Turquoise_Metabolite_Total_Scores_Cutoff0.1.csv",
            row.names = FALSE)
  
  # ----- Create Table 3: Gene-Grouped Table (Primary Output) -----
  # Group by gene, showing only metabolites above cutoff
  suppl_table_s7_by_gene <- filtered_connections %>%
    left_join(metabolite_total_scores %>% 
                select(Metabolite, Connection_Score_to_Circadian_Rhythm_Genes),
              by = "Metabolite") %>%
    select(Gene, 
           Metabolite, 
           Gene_Metabolite_Connection_Score,
           Connection_Score_to_Circadian_Rhythm_Genes) %>%
    arrange(Gene, 
            desc(Gene_Metabolite_Connection_Score))
  
  cat("\n=== Supplementary Table S7 (Grouped by Gene, Cutoff 0.1) ===\n")
  cat("Total rows:", nrow(suppl_table_s7_by_gene), "\n")
  print(head(suppl_table_s7_by_gene, 30))
  
  # Save Supplementary Table S7 - Grouped by Gene
  write.csv(suppl_table_s7_by_gene,
            "Jan11_2026/data/wgcna/Supplementary_Table_S7_By_Gene_Cutoff0.1.csv",
            row.names = FALSE)
  
  # ----- Summary Statistics by Gene (Using Cutoff Connections Only) -----
  gene_summary_tom <- filtered_connections %>%
    group_by(Gene) %>%
    summarise(
      n_metabolites_above_cutoff = n(),
      mean_connection = mean(Gene_Metabolite_Connection_Score),
      median_connection = median(Gene_Metabolite_Connection_Score),
      max_connection = max(Gene_Metabolite_Connection_Score),
      min_connection = min(Gene_Metabolite_Connection_Score),
      .groups = "drop"
    ) %>%
    arrange(desc(mean_connection))
  
  cat("\n=== Summary by Circadian Gene (TOM, Cutoff 0.1) ===\n")
  print(gene_summary_tom)
  
  write.csv(gene_summary_tom,
            "Jan11_2026/data/wgcna/Circadian_Gene_TOM_Summary_Cutoff0.1.csv",
            row.names = FALSE)
  
  # ----- Create Gene-Specific Tables (Only Metabolites Above Cutoff) -----
  for(gene in circadian_genes_in_turquoise) {
    gene_metabolites <- filtered_connections %>%
      filter(Gene == gene) %>%
      left_join(metabolite_total_scores %>% 
                  select(Metabolite, Connection_Score_to_Circadian_Rhythm_Genes),
                by = "Metabolite") %>%
      arrange(desc(Gene_Metabolite_Connection_Score))
    
    if(nrow(gene_metabolites) > 0) {
      write.csv(gene_metabolites,
                paste0("Jan11_2026/data/wgcna/", gene, "_Metabolites_Cutoff0.1.csv"),
                row.names = FALSE)
      
      cat("\n", gene, "- metabolites above cutoff:", nrow(gene_metabolites), "\n")
    } else {
      cat("\n", gene, "- NO metabolites above cutoff\n")
    }
  }
  
  # ----- Create Heatmap (Using Only Cutoff Metabolites) -----
  if(length(cutoff_metabolites) > 0) {
    # Select top 50 metabolites by total score (or all if fewer than 50)
    n_to_plot <- min(50, length(cutoff_metabolites))
    top_metabolites <- metabolite_total_scores$Metabolite[1:n_to_plot]
    
    # Create matrix for heatmap
    heatmap_data <- circadian_metabolite_TOM[, top_metabolites, drop = FALSE]
    
    # Shorten metabolite names for visualization if needed
    colnames(heatmap_data) <- substr(colnames(heatmap_data), 1, 50)
    
    library(pheatmap)
    
    pdf("Jan11_2026/plots/wgcna/Turquoise_Circadian_Metabolite_Heatmap_Cutoff0.1.pdf",
        width = 14, height = 6)
    
    pheatmap(heatmap_data,
             cluster_rows = TRUE,
             cluster_cols = TRUE,
             color = colorRampPalette(c("white", "yellow", "orange", "red"))(100),
             main = paste0("Top ", n_to_plot, " Metabolite-Circadian Gene Connections (TOM > 0.1, Turquoise)"),
             fontsize_row = 10,
             fontsize_col = 7,
             angle_col = 45,
             display_numbers = FALSE,
             border_color = NA,
             cellwidth = 10,
             cellheight = 15)
    
    dev.off()
    
    cat("\nHeatmap created with", n_to_plot, "metabolites\n")
  } else {
    cat("\nNo metabolites above cutoff - skipping heatmap\n")
  }
  
  # ----- Additional Summary: Metabolites per Gene -----
  cat("\n=== Metabolites per Circadian Gene (TOM Cutoff 0.1) ===\n")
  metabolites_per_gene <- gene_summary_tom %>%
    select(Gene, n_metabolites_above_cutoff, mean_connection, max_connection) %>%
    arrange(desc(n_metabolites_above_cutoff))
  
  print(metabolites_per_gene)
  
  write.csv(metabolites_per_gene,
            "Jan11_2026/data/wgcna/Metabolites_Per_Gene_Cutoff0.1.csv",
            row.names = FALSE)
  
  cat("\n=== TOM Analysis Complete ===\n")
  cat("Cutoff threshold:", cutoff_threshold, "\n")
  cat("Total circadian genes in turquoise:", length(circadian_genes_in_turquoise), "\n")
  cat("Total metabolites above cutoff:", length(cutoff_metabolites), "\n")
  cat("Total connections above cutoff:", nrow(filtered_connections), "\n")
}

# ----- 16.6: Create Summary Table for Publication -----
# Combine all metrics into one comprehensive table
if(length(circadian_in_data) > 0) {
  
  # Get MM and GS values for circadian genes in turquoise module
  turq_circadian <- f_turq %>%
    filter(gene %in% circadian_in_data) %>%
    select(gene, MM_turquoise = MM, GS = GS)
  
  # ----- Gene-Gene Correlations (TURQUOISE ONLY) -----
  # Calculate gene-gene correlations for circadian genes within turquoise
  circadian_genes_present <- circadian_in_data[circadian_in_data %in% colnames(gene_data_turq)]
  
  if(length(circadian_genes_present) > 0) {
    gene_gene_cor_turq <- cor(gene_data_turq[, circadian_genes_present], 
                              gene_data_turq, 
                              use = "pairwise.complete.obs")
    
    # Count significant gene-gene correlations
    gene_gene_summary <- data.frame()
    
    for(circ_gene in circadian_genes_present) {
      # Get correlations for this circadian gene (exclude self-correlation)
      correlations <- gene_gene_cor_turq[circ_gene, ]
      correlations <- correlations[names(correlations) != circ_gene]  # Remove self
      
      # Count significant correlations
      sig_positive_genes <- sum(correlations > 0.6, na.rm = TRUE)
      sig_negative_genes <- sum(correlations < -0.6, na.rm = TRUE)
      total_sig_genes <- sig_positive_genes + sig_negative_genes
      
      gene_gene_summary <- rbind(gene_gene_summary, data.frame(
        gene = circ_gene,
        n_genes = total_sig_genes,
        n_genes_positive = sig_positive_genes,
        n_genes_negative = sig_negative_genes,
        mean_gene_correlation = mean(abs(correlations[abs(correlations) > 0.6]), na.rm = TRUE)
      ))
    }
  }
  
  # ----- Gene-Metabolite Correlations -----
  # Calculate directional correlations for metabolites
  directional_summary <- all_circadian_met_links %>%
    group_by(gene, gene_group, module) %>%
    summarise(
      n_metabolites = n(),
      n_metabolites_positive = sum(correlation > 0),
      n_metabolites_negative = sum(correlation < 0),
      mean_metabolite_correlation = mean(abs(correlation)),
      mean_positive_met_cor = ifelse(sum(correlation > 0) > 0, 
                                     mean(correlation[correlation > 0]), NA),
      mean_negative_met_cor = ifelse(sum(correlation < 0) > 0, 
                                     mean(correlation[correlation < 0]), NA),
      .groups = "drop"
    )
  
  # ----- Combine All Metrics -----
  final_summary <- circadian_connectivity %>%
    select(gene, module, group, kWithin, kOut, kTotal) %>%
    left_join(turq_circadian, by = "gene") %>%
    left_join(gene_gene_summary, by = "gene") %>%
    left_join(directional_summary %>% 
                select(gene, n_metabolites, n_metabolites_positive, n_metabolites_negative, 
                       mean_metabolite_correlation,
                       mean_positive_met_cor, mean_negative_met_cor), 
              by = "gene") %>%
    left_join(circadian_topology %>% 
                select(gene, betweenness, fold_vs_module_avg), 
              by = "gene") %>%
    arrange(group, desc(kTotal))
  
  print("\n=== Final Circadian Gene Summary Table ===")
  print(final_summary)
  
  write.csv(final_summary,
            "Jan11_2026/data/wgcna/circadian_comprehensive_summary.csv",
            row.names = FALSE)
  
  # ----- Create Publication-Ready Table -----
  final_summary_pub <- final_summary %>%
    select(gene, group, module, 
           kWithin, kOut, kTotal, 
           MM_turquoise, GS, 
           n_genes, n_genes_positive, n_genes_negative,
           n_metabolites, n_metabolites_positive, n_metabolites_negative,
           mean_gene_correlation, mean_metabolite_correlation,
           betweenness, fold_vs_module_avg)
  
  print("\n=== Publication-Ready Summary Table ===")
  print(final_summary_pub)
  
  write.csv(final_summary_pub,
            "Jan11_2026/data/wgcna/circadian_summary_publication.csv",
            row.names = FALSE)
  
  # ----- Summary Statistics by Group -----
  group_comparison <- final_summary %>%
    group_by(group) %>%
    summarise(
      n_circadian_genes = n(),
      avg_kTotal = round(mean(kTotal, na.rm = TRUE), 1),
      avg_n_genes = round(mean(n_genes, na.rm = TRUE), 1),
      avg_n_metabolites = round(mean(n_metabolites, na.rm = TRUE), 1),
      avg_n_genes_positive = round(mean(n_genes_positive, na.rm = TRUE), 1),
      avg_n_metabolites_positive = round(mean(n_metabolites_positive, na.rm = TRUE), 1),
      avg_betweenness = round(mean(betweenness, na.rm = TRUE), 0),
      avg_fold_vs_module = round(mean(fold_vs_module_avg, na.rm = TRUE), 2),
      .groups = "drop"
    )
  
  print("\n=== Group Comparison (Red vs Blue) ===")
  print(group_comparison)
  
  write.csv(group_comparison,
            "Jan11_2026/data/wgcna/circadian_group_comparison.csv",
            row.names = FALSE)
  
  # ----- Create Summary Visualization -----
  library(gridExtra)
  
  # Plot 1: Gene vs Metabolite connections
  p1 <- final_summary %>%
    select(gene, group, n_genes, n_metabolites) %>%
    pivot_longer(cols = c(n_genes, n_metabolites),
                 names_to = "connection_type",
                 values_to = "count") %>%
    mutate(connection_type = recode(connection_type,
                                    "n_genes" = "Genes",
                                    "n_metabolites" = "Metabolites")) %>%
    ggplot(aes(x = reorder(gene, count), y = count, fill = connection_type)) +
    geom_col(position = "dodge") +
    coord_flip() +
    facet_wrap(~group, scales = "free_y") +
    labs(title = "Circadian Gene Connectivity (Turquoise Module)",
         x = "Gene",
         y = "Number of Significant Connections (|r| > 0.6)",
         fill = "Connection Type") +
    theme_bw() +
    theme(legend.position = "bottom")
  
  # Plot 2: Directional correlations
  p2 <- final_summary %>%
    select(gene, group, n_genes_positive, n_genes_negative,
           n_metabolites_positive, n_metabolites_negative) %>%
    mutate(genes_positive = n_genes_positive,
           genes_negative = -n_genes_negative,
           metabolites_positive = n_metabolites_positive,
           metabolites_negative = -n_metabolites_negative) %>%
    select(gene, group, genes_positive, genes_negative, 
           metabolites_positive, metabolites_negative) %>%
    pivot_longer(cols = c(genes_positive, genes_negative, 
                          metabolites_positive, metabolites_negative),
                 names_to = "type",
                 values_to = "count") %>%
    mutate(molecule = ifelse(grepl("genes", type), "Genes", "Metabolites"),
           direction = ifelse(grepl("positive", type), "Positive", "Negative")) %>%
    ggplot(aes(x = reorder(gene, abs(count)), y = count, 
               fill = interaction(molecule, direction))) +
    geom_col(position = "stack") +
    coord_flip() +
    facet_wrap(~group, scales = "free_y") +
    geom_hline(yintercept = 0, linetype = "solid", color = "black") +
    labs(title = "Directional Correlations (Turquoise Module)",
         x = "Gene",
         y = "Number of Correlations (Positive up, Negative down)",
         fill = "Type") +
    scale_fill_manual(values = c("Genes.Positive" = "#FF6B6B",
                                 "Genes.Negative" = "#4ECDC4",
                                 "Metabolites.Positive" = "#FFE66D",
                                 "Metabolites.Negative" = "#95E1D3")) +
    theme_bw() +
    theme(legend.position = "bottom")
  
  # Save plots
  ggsave("Jan11_2026/plots/wgcna/circadian_connectivity_comparison_turquoise.pdf",
         plot = p1, width = 8, height = 6)
  
  ggsave("Jan11_2026/plots/wgcna/circadian_directional_correlations_turquoise.pdf",
         plot = p2, width = 10, height = 6)
  
  # Combined plot
  p_combined <- grid.arrange(p1, p2, ncol = 2)
  ggsave("Jan11_2026/plots/wgcna/circadian_comprehensive_plots_turquoise.pdf",
         plot = p_combined, width = 14, height = 6)
}

cat("\n=== ALL ANALYSES COMPLETE ===\n")
cat("All analyses performed on TURQUOISE MODULE ONLY\n")
cat("TOM calculated exclusively for turquoise module features\n")

