
library(ggplot2)
library(dplyr)
library(tidyverse)
setwd("~/work/essential/Limesand_multiomics/Reproducible/")

### Part 1 barplot for the WGCNA pathways #####
# Load turquoise module
df1 = read.csv("Jan11_2026/data/wgcna/pathways/Turquoise_module_sig_hub_RED_molecules/MetaboAnalyst_result_pathway.csv")
dim(df1)
df1$color = rep("red", dim(df1)[1])
head(df1)

df2 = read.csv("Jan11_2026/data/wgcna/pathways/Turquoise_module_sig_hub_BLUE_molecules/MetaboAnalyst_result_pathway.csv")
dim(df2)
dim(df2)[1]
df2$color = rep("blue", dim(df2)[1])
df2

# merge 
f = rbind(df1, df2)
colnames(f)
f[1:4,1:4]
f$`-log10(FDR)` = -log10(f$FDR)

f = f[,c("X", "-log10(FDR)", "color")]
colnames(f)  = c("Pathways", "-log10(FDR)", "color")
head(f)
f = f[order(f$`-log10(FDR)`),]
f = f[f$`-log10(FDR)` > 1,]

f
log10(0.01)

ggplot(f, aes(x = `-log10(FDR)`, y = reorder(Pathways,`-log10(FDR)` ), 
              fill = color )) +
  geom_bar(stat="identity") +
  scale_fill_manual(breaks = c("blue", "red"), 
                    values=c("blue", "red")) +
  theme(
    text = element_text(size=15)
  ) + 
  ylab("Pathways") + 
  geom_vline(xintercept = 1,linetype = "dashed")

ggsave("Jan11_2026/plots/wgcna/significant_pathways_turquoise.pdf", width = 7, height = 4)

# Combined the matched featured
# Load annotation file
df1 = read.csv("Jan11_2026/data/wgcna/pathways/Turquoise_module_sig_hub_RED_molecules/MetaboAnalyst_result_pathway.csv")
## mapped file
a1 = read.csv("Jan11_2026/data/wgcna/pathways/Turquoise_module_sig_hub_RED_molecules/jointpa_matched_features.csv")
# Match and add the matched_features column
matched_features <- a1$matched_features[match(df1$X, a1$X)]
# Insert matched_features right after X column
# Find the position of X column
x_pos <- which(names(df1) == "X")

# Create new df1 with matched_features after X
df1_ <- data.frame(
  df1[, 1:x_pos, drop = FALSE],
  matched_features = matched_features,
  df1[, (x_pos + 1):ncol(df1), drop = FALSE]
)
write.csv(df1_, "Jan11_2026/data/wgcna/pathways/Turquoise_module_sig_hub_RED_molecules/MetaboAnalyst_result_pathway_withMatchedFeature.csv")

# Now Turquoise Blue modue
df2 = read.csv("Jan11_2026/data/wgcna/pathways/Turquoise_module_sig_hub_BLUE_molecules/MetaboAnalyst_result_pathway.csv")
## mapped file
a2 = read.csv("Jan11_2026/data/wgcna/pathways/Turquoise_module_sig_hub_BLUE_molecules/jointpa_matched_features.csv")
# Match and add the matched_features column
matched_features <- a2$matched_features[match(df2$X, a2$X)]
# Insert matched_features right after X column
# Find the position of X column
x_pos <- which(names(df2) == "X")

# Create new df1 with matched_features after X
df2_ <- data.frame(
  df2[, 1:x_pos, drop = FALSE],
  matched_features = matched_features,
  df2[, (x_pos + 1):ncol(df2), drop = FALSE]
)

write.csv(df2_, "Jan11_2026/data/wgcna/pathways/Turquoise_module_sig_hub_BLUE_molecules/MetaboAnalyst_result_pathway_withMatchedFeature.csv")


# Load blue module
df1 = read.csv("Jan11_2026/data/wgcna/pathways/Blue_Module_significant_hub_molecules/MetaboAnalyst_result_pathway.csv")
## mapped file
a1 = read.csv("Jan11_2026/data/wgcna/pathways/Blue_Module_significant_hub_molecules/jointpa_matched_features.csv")
# Match and add the matched_features column
matched_features <- a1$matched_features[match(df1$X, a1$X)]
# Insert matched_features right after X column
# Find the position of X column
x_pos <- which(names(df1) == "X")

# Create new df1 with matched_features after X
df1_ <- data.frame(
  df1[, 1:x_pos, drop = FALSE],
  matched_features = matched_features,
  df1[, (x_pos + 1):ncol(df1), drop = FALSE]
)

write.csv(df1_, "Jan11_2026/data/wgcna/pathways/Blue_Module_significant_hub_molecules/MetaboAnalyst_result_pathway_withMatchedFeature.csv")

dim(df1)
dim(df1)[1]
df1$color = rep("red", dim(df1)[1])
head(df1)


# merge 
f = df1
colnames(f)
f[1:4,1:4]
f$`-log10(FDR)` = -log10(f$FDR)

f = f[,c("X", "-log10(FDR)", "color")]
colnames(f)  = c("Pathways", "-log10(FDR)", "color")
head(f)
f = f[order(f$`-log10(FDR)`),]
#f = f[f$`-log10(FDR)` > 1,]

f

ggplot(tail(f,2), aes(x = `-log10(FDR)`, y = reorder(Pathways,`-log10(FDR)` ), 
              fill = color )) +
  geom_bar(stat="identity") +
  scale_fill_manual(breaks = c("blue", "red"), 
                    values=c("blue", "red")) +
  theme(
    text = element_text(size=15)
  ) + 
  ylab("Pathways") + 
  geom_vline(xintercept = 1,linetype = "dashed")

ggsave("Jan11_2026/plots/wgcna/significant_pathways_blue.pdf", width = 7, height = 2)

##### Step 2 Barplot for heatmap clustering ###########
library(ggplot2)
library(dplyr)
library(ggplot2)
library(dplyr)

# =============================================================================
# DEFINE COMPARISONS AND METHODS
# =============================================================================
rm(list=ls())
comparisons <- c("D3_vs_UT", "D14_vs_UT", "D30_vs_UT")
methods <- c("HILIC", "RP")

# Create output directory if it doesn't exist
dir.create("Jan11_2026/plots/metabolite/pathways", showWarnings = FALSE, recursive = TRUE)
l = -log10(0.1)
# =============================================================================
# LOOP THROUGH ALL COMPARISONS AND METHODS
# =============================================================================
for (comp in comparisons) {
  for (method in methods) {
    
    cat("\n", rep("=", 80), "\n", sep = "")
    cat("Processing:", comp, "-", method, "\n")
    cat(rep("=", 80), "\n\n", sep = "")
    
    # -------------------------------------------------------------------------
    # 1. READ UPREGULATED PATHWAYS
    # -------------------------------------------------------------------------
    up_file <- paste0("Jan11_2026/data/metabolite/clusters/", comp, "_UP_", method, "/pathway_results.csv")
    
    if (file.exists(up_file)) {
      df1 <- read.csv(up_file)
      cat("Upregulated pathways:", nrow(df1), "\n")
      df1$color <- rep("red", nrow(df1))
      df1$direction <- rep("Up", nrow(df1))
    } else {
      cat("Warning: Upregulated file not found:", up_file, "\n")
      df1 <- data.frame(X = character(), Raw.p = numeric(), color = character(), direction = character())
    }
    
    # -------------------------------------------------------------------------
    # 2. READ DOWNREGULATED PATHWAYS
    # -------------------------------------------------------------------------
    down_file <- paste0("Jan11_2026/data/metabolite/clusters/", comp, "_DOWN_", method, "/pathway_results.csv")
    
    if (file.exists(down_file)) {
      df2 <- read.csv(down_file)
      cat("Downregulated pathways:", nrow(df2), "\n")
      df2$color <- rep("blue", nrow(df2))
      df2$direction <- rep("Down", nrow(df2))
    } else {
      cat("Warning: Downregulated file not found:", down_file, "\n")
      df2 <- data.frame(X = character(), Raw.p = numeric(), color = character(), direction = character())
    }
    
    # -------------------------------------------------------------------------
    # 3. MERGE AND PROCESS
    # -------------------------------------------------------------------------
    f <- rbind(df1, df2)
    
    if (nrow(f) == 0) {
      cat("No pathway data found for", comp, "-", method, "\n")
      next
    }
    
    # Calculate -log10(p-value)
    f$`-log10(p.value)` <- -log10(f$Raw.p)
    
    # Select relevant columns
    f <- f[, c("X", "-log10(p.value)", "color", "direction")]
    colnames(f) <- c("Pathways", "-log10(p.value)", "color", "direction")
    
    # Filter and sort
    f <- f[order(f$`-log10(p.value)`), ]
    f <- f[f$`-log10(p.value)` > l, ]
    
    cat("Significant pathways (p < 0.1):", nrow(f), "\n")
    
    if (nrow(f) == 0) {
      cat("No significant pathways found for", comp, "-", method, "\n")
      next
    }
    
    # -------------------------------------------------------------------------
    # 4. CREATE PLOT
    # -------------------------------------------------------------------------
    p <- ggplot(f, aes(x = `-log10(p.value)`, 
                       y = reorder(Pathways, `-log10(p.value)`), 
                       fill = color)) +
      geom_bar(stat = "identity") +
      scale_fill_manual(
        name = "Direction",
        breaks = c("blue", "red"), 
        values = c("blue", "red"),
        labels = c("Down", "Up")
      ) +
      theme_bw() +
      theme(
        text = element_text(size = 15),
        legend.position = "right"
      ) + 
      ylab("Pathways") + 
      xlab("-log10(p-value)") +
      ggtitle(paste( comp, "-", method)) +
      geom_vline(xintercept = l, linetype = "dashed", color = "gray50")
    
    # Save plot
    output_file <- paste0("Jan11_2026/plots/metabolite/pathways/", comp, "_", method, ".pdf")
    ggsave(output_file, plot = p, width = 7, height = 4)
    
    cat("Plot saved to:", output_file, "\n")
    
    # Display plot
    print(p)
  }
}

# =============================================================================
# SUMMARY REPORT
# =============================================================================
cat("\n", rep("=", 80), "\n", sep = "")
cat("SUMMARY OF ALL COMPARISONS\n")
cat(rep("=", 80), "\n\n", sep = "")

for (comp in comparisons) {
  for (method in methods) {
    cat(comp, "-", method, ":\n")
    
    # Count upregulated
    up_file <- paste0("Jan11_2026/data/metabolite/clusters/", comp, "_UP_", method, "/pathway_results.csv")
    if (file.exists(up_file)) {
      df_up <- read.csv(up_file)
      df_up$`-log10(p.value)` <- -log10(df_up$Raw.p)
      n_up_sig <- sum(df_up$`-log10(p.value)` > 1)
      cat("  Upregulated (significant):", n_up_sig, "/", nrow(df_up), "\n")
    } else {
      cat("  Upregulated: File not found\n")
    }
    
    # Count downregulated
    down_file <- paste0("Jan11_2026/data/metabolite/clusters/", comp, "_DOWN_", method, "/pathway_results.csv")
    if (file.exists(down_file)) {
      df_down <- read.csv(down_file)
      df_down$`-log10(p.value)` <- -log10(df_down$Raw.p)
      n_down_sig <- sum(df_down$`-log10(p.value)` > l)
      cat("  Downregulated (significant):", n_down_sig, "/", nrow(df_down), "\n")
    } else {
      cat("  Downregulated: File not found\n")
    }
    
    cat("\n")
  }
}

cat("All plots saved in Jan11_2026/plots/metabolite/pathways/\n")