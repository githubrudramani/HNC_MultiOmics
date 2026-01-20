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

