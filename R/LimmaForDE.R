library("Hmisc")
library(tidyverse)
library(limma) 
library(edgeR)
library(plotly) 
library(cowplot)
library(ggplot2)
library(ggpubr)
library(ggplot2)
library(tidyverse)
library(lme4)
library(car) # For Anova

# Read the data gene data ####
rna = read.csv("data/rawCount_removed_outlier.csv", row.names = 1)

meta = read.csv("data/meta_removed_outlier.csv", row.names = 1)
meta
any(colnames(rna) == row.names(meta))
identical(colnames(rna), rownames(meta))

# Filter low count genes
dim(rna)
keep <- rowSums(rna>5)>5  ## at least 2 sample with positive count
f <- rna[keep,]
dim(f)

# Design matrix
sample <- factor(meta$sample, levels = c("UT", "D3", "D14", "D30"))
design <- model.matrix( ~ 0 +  sample)
colnames(design)
colnames(design) <- levels(sample)
colnames(design)

myDGEList <- DGEList(f)
myDGEList.norm <- calcNormFactors(myDGEList, method = "TMM")
v.DEGList.norm <- voom(myDGEList.norm, design, plot = FALSE)
fit <- lmFit(v.DEGList.norm, design)

contrast.matrix <- makeContrasts(
  Treatment_vs_UT = (D3+D14+D30)/3 -UT,
  D3vsUT = D3 - UT,
  D14vsUT = D14 - UT,
  D30vsUT = D30 - UT,
  D30vsD14 = D30 - D14,
  D30vsD3 = D30 - D3,
  D14vsD3 = D14 - D3,
  levels=design)


fits <- contrasts.fit(fit, contrast.matrix)
ebFit <- eBayes(fits)
colnames(ebFit$coefficients)
dim(f)
sig_genes = c()
for (cof in  colnames(ebFit$coefficients)) {
  print(cof)
  myTopHits <- topTable(ebFit, adjust ="BH", coef=cof, number=18000, sort.by="logFC")
  
  genes = myTopHits %>% filter(adj.P.Val <= 0.05 & abs(logFC) > 1) 
  write.csv(genes, paste0(cof,"_sig.csv"))
  genes = genes %>% rownames()
  sig_genes = append(sig_genes, genes)
  print(length(genes))
}

# length(sig_genes)
# genes
# sig_genes = unique(sig_genes)
# sig_rna = rna[sig_genes,]
# dim(sig_rna)
# 
# write.csv(sig_rna, "../gene_rp/count_with_sigRNA.csv")

norm = v.DEGList.norm$E
#write.csv(norm[sig_genes,],"../gene_rp/count_voom_normalized_with_sigRNA.csv")
write.csv(v.DEGList.norm$E, "rna_normalized.csv")

dim(f)
# Let's get all stat

for (cof in  colnames(ebFit$coefficients)) {
  print(cof)
  myTopHits <- topTable(ebFit, adjust ="BH", coef=cof, number=18000, sort.by="logFC")
  
  genes = myTopHits %>% filter(adj.P.Val <= 1 & abs(logFC) > 0) 
  write.csv(genes, paste0(cof,".csv"))
  genes = genes %>% rownames()
  sig_genes = append(sig_genes, genes)
  print(length(genes))
}

