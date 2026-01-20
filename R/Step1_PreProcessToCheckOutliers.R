# Importing library
library(tidyverse) 
library(limma) 
library(edgeR)
library(plotly)
library(ggplot2)
library(pheatmap)
rm(list=ls())
#path <- getwd()
setwd("~/work/essential/Limesand_multiomics/Reproducible/")
####1.  For hilic ####
counts <- read.csv("data/hilic.csv",  row.names = 1)
dim(counts)
meta <- data.frame(counts["sample",])
counts = counts[2:1245 ,1:32]


counts[] <- apply(counts, 2, as.numeric)



colnames(counts)
counts[1:5,1:4]
#meta = read.csv("data/meta.csv", row.names = 1)
sample = factor(meta, levels = c("UT", "D3",
                                 "D14", "D30"))
sample


### PCA plot
counts[1:10,1:10]
pca.res <- prcomp(t(counts), scale.=TRUE, retx=T, center = TRUE)
#pca.res <- prcomp(t(norm), scale.=TRUE, retx=T, center = TRUE)
pca.res.df <- as_tibble(pca.res$x)
dim(pca.res.df)
#view(pca.res.df)
dim(pca.res.df)
pc.var <- pca.res$sdev^2 # sdev^2 captures these eigenvalues from the PCA result
pc.per <- round(pc.var/sum(pc.var)*100, 1) 

ggplot(pca.res.df) +
  aes(x=PC1, y=PC2, color = sample) +
  geom_point(size=4) +
  stat_ellipse(level = 0.95, geom = "polygon", alpha = 0.1)  +
  geom_text(aes(label = names(meta)), vjust = 2) +
  xlab(paste0("PC1 (",pc.per[1],"%",")")) + 
  ylab(paste0("PC2 (",pc.per[2],"%",")")) +
  labs(title="               PCA Plot",
       caption=paste0("produced on ", Sys.time())) +
  #coord_fixed() +
  theme_bw()
ggsave("exploratory/hilic_pca.pdf", width = 6, height = 5)
# we can clearly see D3IR_4 as outlier
#"D3IR_4"
colnames(counts)
counts <- counts %>% 
  select(-D3IR_4)
dim(counts)
write.csv(counts, "data/hilic_removed_outlier.csv")

####2.  For RP ####
counts <- read.csv("data/rp.csv",  row.names = 1)
dim(counts)
meta <- data.frame(counts["sample",])
counts = counts[2:3669 ,1:32]
#view(counts)

counts[] <- apply(counts, 2, as.numeric)



colnames(counts)
counts[1:5,1:4]
#meta = read.csv("data/meta.csv", row.names = 1)
sample = factor(meta, levels = c("UT", "D3",
                                 "D14", "D30"))
sample


### PCA plot
counts[1:10,1:10]
pca.res <- prcomp(t(counts), scale.=TRUE, retx=T, center = TRUE)
#pca.res <- prcomp(t(norm), scale.=TRUE, retx=T, center = TRUE)
pca.res.df <- as_tibble(pca.res$x)
dim(pca.res.df)
#view(pca.res.df)
dim(pca.res.df)
pc.var <- pca.res$sdev^2 # sdev^2 captures these eigenvalues from the PCA result
pc.per <- round(pc.var/sum(pc.var)*100, 1) 

ggplot(pca.res.df) +
  aes(x=PC1, y=PC2, color = sample) +
  geom_point(size=4) +
  stat_ellipse(level = 0.95, geom = "polygon", alpha = 0.1)  +
  geom_text(aes(label = names(meta)), vjust = -1) +
  xlab(paste0("PC1 (",pc.per[1],"%",")")) + 
  ylab(paste0("PC2 (",pc.per[2],"%",")")) +
  labs(title="               PCA Plot",
       caption=paste0("produced on ", Sys.time())) +
  coord_fixed() +
  theme_bw()
ggsave("exploratory/RP_pca.pdf", width = 6, height = 5)
# we can clearly see UT_1 as outlier
counts <- counts %>% 
  select(-UT_1)
dim(counts)
write.csv(counts, "data/rp_removed_outlier.csv")

### 3. Transcriptomic data ##########

counts <- read.csv("data/rawCount.csv",  row.names = 1)
dim(counts)
meta = read.csv("data/meta.csv", row.names = 1)
meta
counts = counts[, rownames(meta)]

# Filter low count genes
dim(counts)
keep <- rowSums(counts>5)>5
f <- counts[keep,]  # Changed 'rna' to 'counts'
dim(f)

# Keep the original rownames before subsetting
sample_names <- rownames(meta)[rownames(meta) %in% colnames(f)]
meta <- meta[colnames(f),]

sample = factor(meta, levels = c("UT", "D3", "D14", "D30"))

# Design matrix
design <- model.matrix( ~ 0 +  sample)
colnames(design) <- levels(sample)

myDGEList <- DGEList(f)
myDGEList.norm <- calcNormFactors(myDGEList, method = "TMM")
v.DEGList.norm <- voom(myDGEList.norm, design, plot = TRUE)

# Get voom normalized data
norm <- v.DEGList.norm$E

# Plot PCA
pca.res <- prcomp(t(norm), scale.=TRUE, retx=T, center = TRUE)
pca.res.df <- as_tibble(pca.res$x)
pc.var <- pca.res$sdev^2
pc.per <- round(pc.var/sum(pc.var)*100, 1) 

ggplot(pca.res.df) +
  aes(x=PC1, y=PC2, color = sample) +
  geom_point(size=4) +
  stat_ellipse(level = 0.95, geom = "polygon", alpha = 0.1)  +
  geom_text(aes(label = sample_names), vjust = 2) +  # Use sample_names
  xlab(paste0("PC1 (",pc.per[1],"%",")")) + 
  ylab(paste0("PC2 (",pc.per[2],"%",")")) +
  labs(title="               PCA Plot",
       caption=paste0("produced on ", Sys.time())) +
  theme_bw()

ggsave("exploratory/RNA_pca.pdf", width = 6, height = 5)


# D14 IR_23 is outlier
norm <- data.frame(norm) %>% 
  select(-D14IR_23)
dim(norm)
write.csv(norm, "data/rna_normalized_removed_outlier.csv")
write.csv(counts[,colnames(norm)], "data/rawCount_removed_outlier.csv")
