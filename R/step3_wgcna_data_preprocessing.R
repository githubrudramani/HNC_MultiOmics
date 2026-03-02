## importing libraries ####
library("Hmisc")
library(tidyverse) # you know it well by now!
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
rm(list=ls())
setwd("~/work/essential/Limesand_multiomics/Reproducible/")
# Load all the data 
rna <- read.csv("data/rawCount_removed_outlier.csv", row.names = 1)
dim(rna)
hilic <- read.csv("data/hilic_removed_outlier.csv", row.names = 1)
dim(hilic)

rp <- read.csv("data/rp_removed_outlier.csv", row.names = 1)
dim(rp)

#### get common samples from three data
col <- intersect(colnames(rna), colnames(hilic))
col <- intersect(col, colnames(rp))
col
## Total 29 common samples
# Load the meta data
meta <- read.csv("data/meta.csv", row.names = 1)
meta <- meta[col, , drop = FALSE]
dim(meta)
write.csv(meta, "data/meta_for_wgcna.csv")
sample = factor(meta$sample, levels = c("UT", "D3",
                                 "D14", "D30"))
sample

rna <- rna[, rownames(meta)]
any(colnames(rna) == rownames(meta))
identical(colnames(rna), rownames(meta))

# Filter low count genes
dim(rna)
keep <- rowSums(rna>5)>5  ## at least 2 sample with positive count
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
fit <- lmFit(v.DEGList.norm, design)

contrast.matrix <- makeContrasts(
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
  
  genes = myTopHits %>% filter(adj.P.Val <= 0.05) # 0.01 give 856 genes in previous WGCNA
  #write.csv(genes, paste0(cof,"_sig.csv"))
  genes = genes %>% rownames()
  sig_genes = append(sig_genes, genes)
  print(length(genes))
}

length(sig_genes)
genes
sig_genes = unique(sig_genes)
length(sig_genes)
# 2237
#write.csv(sig_rna, "count_with_sigRNA.csv")

norm = v.DEGList.norm$E
dim(norm[sig_genes,])

write.csv(norm[sig_genes,],"data/count_voom_normalized_with_sigRNA.csv")



# Let's get significant Metabolites######
hilic <- hilic[, rownames(meta)]
any(colnames(hilic) == rownames(meta))
identical(colnames(hilic), rownames(meta))

rp <- rp[, rownames(meta)]
any(colnames(rp) == rownames(meta))
identical(colnames(rp), rownames(meta))
dim(rp)
dim(hilic)
# Combine the data frames, add row names as a new column
hilic <- hilic %>% mutate(anno = rownames(hilic))
rp <- rp %>% mutate(anno = rownames(rp))
colnames(rp)

# Bind rows and group by 'anno', retaining the maximum value for duplicates
merged_data <- bind_rows(hilic, rp) %>%
  group_by(anno) %>%
  summarise(across(everything(), max, na.rm = TRUE))
# Restore 'anno' as row names and remove the 'anno' column
merged_data <- data.frame(merged_data)
rownames(merged_data) <- merged_data$anno
counts <- merged_data %>% select(-anno)

dim(counts)
counts[1:5,1:5]
identical(colnames(counts), rownames(meta))
counts <- counts[, rownames(meta)]


combined = cbind(meta,t(counts))
combined[1:29,1:10]



### Apply the t-test
genes = colnames(t(counts))
genes <- genes[genes != "sample"]
df = combined
colnames(df)
p_thresh = 0.01
p_value =c()
fold_change = c()
for ( i in genes){
  print(i)
  df[i] <- as.numeric(df[,i])
  t_test = t.test(df[i][df$sample=="UT",], df[i][df$sample=="D3",])
  p = t_test$p.value
  f1 = df[i][df$sample=="UT",]
  f2 = df[i][df$sample=="D3",]
  fc = mean(f2)/mean(f1)
  p_value = append(p_value,p)
  fold_change = append(fold_change,fc)
}
sig.df2 = data.frame(p_value,fold_change, row.names = genes)
sig.df2 = sig.df2[(sig.df2$p_value <= p_thresh),]

dim(sig.df2)

# third sample
p_value =c()
fold_change = c()
for ( i in genes){
  t_test = t.test(df[i][df$sample=="UT",], df[i][df$sample=="D14",])
  p = t_test$p.value
  f1 = df[i][df$sample=="UT",]
  f2 = df[i][df$sample=="D14",]
  fc = mean(f2)/mean(f1)
  p_value = append(p_value,p)
  fold_change = append(fold_change,fc)
}
sig.df3 = data.frame(p_value,fold_change, row.names = genes)
sig.df3 = sig.df3[(sig.df3$p_value <= p_thresh),]

dim(sig.df3)

# forth sample
p_value =c()
fold_change = c()
for ( i in genes){
  t_test = t.test(df[i][df$sample=="UT",], df[i][df$sample=="D30",])
  p = t_test$p.value
  f1 = df[i][df$sample=="UT",]
  f2 = df[i][df$sample=="D30",]
  fc = mean(f2)/mean(f1)
  p_value = append(p_value,p)
  fold_change = append(fold_change,fc)
}
sig.df4 = data.frame(p_value,fold_change, row.names = genes)
sig.df4 = sig.df4[(sig.df4$p_value <= p_thresh),]
dim(sig.df4)

# fifth sample
p_value =c()
fold_change = c()
for ( i in genes){
  t_test = t.test(df[i][df$sample=="D3",], df[i][df$sample=="D14",])
  p = t_test$p.value
  f1 = df[i][df$sample=="D3",]
  f2 = df[i][df$sample=="D14",]
  fc = mean(f2)/mean(f1)
  p_value = append(p_value,p)
  fold_change = append(fold_change,fc)
}
sig.df5 = data.frame(p_value,fold_change, row.names = genes)
sig.df5 = sig.df5[(sig.df5$p_value <= 0.05),]
dim(sig.df5)

# sixth sample
p_value =c()
fold_change = c()
for ( i in genes){
  t_test = t.test(df[i][df$sample=="D3",], df[i][df$sample=="D30",])
  p = t_test$p.value
  f1 = df[i][df$sample=="D3",]
  f2 = df[i][df$sample=="D30",]
  fc = mean(f2)/mean(f1)
  p_value = append(p_value,p)
  fold_change = append(fold_change,fc)
}
sig.df6 = data.frame(p_value,fold_change, row.names = genes)
sig.df6 = sig.df6[(sig.df6$p_value <= p_thresh),]

dim(sig.df6)
# seventh sample
p_value =c()
fold_change = c()
for ( i in genes){
  t_test = t.test(df[i][df$sample=="D14",], df[i][df$sample=="D30",])
  p = t_test$p.value
  f1 = df[i][df$sample=="D14",]
  f2 = df[i][df$sample=="D30",]
  fc = mean(f2)/mean(f1)
  p_value = append(p_value,p)
  fold_change = append(fold_change,fc)
}
sig.df7 = data.frame(p_value,fold_change, row.names = genes)
sig.df7 = sig.df7[(sig.df7$p_value <= p_thresh),]

dim(sig.df7)

sig_genes = c(rownames(sig.df2), rownames(sig.df3), rownames(sig.df4),
              rownames(sig.df5), rownames(sig.df6), rownames(sig.df7))
sig_genes = unique(sig_genes)
counts.sig = counts[sig_genes,]
dim(counts.sig)
view(counts.sig)
#1772
write.csv(counts.sig,"data/hilic_rp_with_sig_metabolite.csv")



