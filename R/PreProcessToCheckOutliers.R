# Importing library
library(tidyverse) 
library(limma) 
library(edgeR)
library(plotly)
library(ggplot2)
library(pheatmap)

#path <- getwd()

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
  coord_fixed() +
  theme_bw()
# we can clearly see D3IR_4 as outlier


####2.  For RP ####
counts <- read.csv("data/rp.csv",  row.names = 1)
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
  geom_text(aes(label = names(meta)), vjust = -1) +
  xlab(paste0("PC1 (",pc.per[1],"%",")")) + 
  ylab(paste0("PC2 (",pc.per[2],"%",")")) +
  labs(title="               PCA Plot",
       caption=paste0("produced on ", Sys.time())) +
  coord_fixed() +
  theme_bw()
# we can clearly see UT_1 as outlier

### 3. Transcriptomic data ##########

counts <- read.csv("data/rawCount.csv",  row.names = 1)
dim(counts)
view(counts[1:4,1:32])
meta = read.csv("data/meta.csv", row.names = 1)
meta
counts = counts[, rownames(meta)]

summary(counts)
colnames(counts)
counts[1:5,1:4]

sample = factor(meta$sample, levels = c("UT", "D3",
                                 "D14", "D30"))




# Filter low count genes
dim(counts)
keep <- rowSums(counts>5)>5  ## at least 2 sample with positive count
f <- rna[keep,]
dim(f)

# Design matrix

design <- model.matrix( ~ 0 +  sample)
colnames(design)
colnames(design) <- levels(sample)
colnames(design)

myDGEList <- DGEList(f)
myDGEList.norm <- calcNormFactors(myDGEList, method = "TMM")
v.DEGList.norm <- voom(myDGEList.norm, design, plot = TRUE)

# Get voom normalized data
norm <- v.DEGList.norm$E

# Plot PCA


pca.res <- prcomp(t(norm), scale.=TRUE, retx=T, center = TRUE)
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
  geom_text(aes(label = rownames(meta)), vjust = 2) +
  xlab(paste0("PC1 (",pc.per[1],"%",")")) + 
  ylab(paste0("PC2 (",pc.per[2],"%",")")) +
  labs(title="               PCA Plot",
       caption=paste0("produced on ", Sys.time())) +
  #coord_fixed() +
  theme_bw()
# D14 IR_23 is outlier

