library(clusterProfiler)
library(org.Mm.eg.db)  # Mouse annotation database
library(enrichplot)
library(DOSE)
library(ggplot2)
library(dplyr)

rm(list = ls())
setwd("~/work/essential/Limesand_multiomics/Reproducible/")
organism <- "org.Mm.eg.db"
width = 5
height = 6

# =============================================================================
# DEFINE COMPARISONS
# =============================================================================
comparisons <- c("D3vsUT", "D14vsUT", "D30vsUT")

# Create output directories if they don't exist
dir.create("Jan11_2026/data/RNA/GSEA", showWarnings = FALSE, recursive = TRUE)
dir.create("Jan11_2026/plots/RNA/GSEA", showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# LOOP THROUGH ALL COMPARISONS
# =============================================================================
for (comp in comparisons) {
  
  cat("\n", rep("=", 80), "\n", sep = "")
  cat("Processing:", comp, "\n")
  cat(rep("=", 80), "\n\n", sep = "")
  
  # ---------------------------------------------------------------------------
  # 1. LOAD DATA AND PREPARE GENE LIST
  # ---------------------------------------------------------------------------
  df <- read.csv(paste0("Jan11_2026/data/RNA/", comp, ".csv"))
  cat("Dimensions:", paste(dim(df), collapse = " x "), "\n")
  
  gene_list <- df$logFC
  names(gene_list) <- df$X
  gene_list <- gene_list[!is.na(gene_list)]
  gene_list <- sort(gene_list, decreasing = TRUE)
  
  cat("Gene list length:", length(gene_list), "\n")
  cat("Range of logFC:", round(range(gene_list), 2), "\n\n")
  
  # ---------------------------------------------------------------------------
  # 2. RUN GSEA
  # ---------------------------------------------------------------------------
  cat("Running GSEA...\n")
  gse <- gseGO(
    geneList = gene_list,
    ont = "ALL",
    OrgDb = org.Mm.eg.db,
    keyType = "SYMBOL",
    minGSSize = 10,
    maxGSSize = 500,
    pvalueCutoff = 0.05,
    pAdjustMethod = "none",
    eps = 0,
    verbose = TRUE
  )
  
  # Save full GSEA results
  write.csv(gse@result, 
            paste0("Jan11_2026/data/RNA/GSEA/", comp, "_gseaGO_full.csv"),
            row.names = FALSE)
  
  cat("Total enriched terms:", nrow(gse@result), "\n\n")
  
  # ---------------------------------------------------------------------------
  # 3. UPREGULATED PATHWAYS (NES > 0)
  # ---------------------------------------------------------------------------
  gse_pos <- filter(gse, NES > 0)
  cat("Upregulated pathways:", nrow(gse_pos), "\n")
  
  if (nrow(gse_pos) > 0) {
    p_up <- dotplot(gse_pos, showCategory = 15) + 
      facet_grid(. ~ "Upregulated") + 
      scale_color_continuous(low = "red", high = "blue", name = "p.adjust", 
                             guide = guide_colorbar(reverse = TRUE)) +
      ggtitle(comp) +
      theme_bw() +
      theme(
        strip.background = element_rect(fill = "lightgrey"),
        strip.text = element_text(face = "bold", size = 14),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
      )
    
    # Save plot
    ggsave(paste0("Jan11_2026/plots/RNA/GSEA/", comp, "_upregulated.pdf"),
           plot = p_up, width = width, height = height)
    
    # Save results
    write.csv(gse_pos@result, 
              paste0("Jan11_2026/data/RNA/GSEA/", comp, "_gseaGO_upregulated.csv"),
              row.names = FALSE)
    
    print(p_up)
  } else {
    cat("No significant upregulated pathways found.\n")
  }
  
  # ---------------------------------------------------------------------------
  # 4. DOWNREGULATED PATHWAYS (NES < 0)
  # ---------------------------------------------------------------------------
  gse_neg <- filter(gse, NES < 0)
  cat("Downregulated pathways:", nrow(gse_neg), "\n")
  
  if (nrow(gse_neg) > 0) {
    p_down <- dotplot(gse_neg, showCategory = 15) + 
      facet_grid(. ~ "Downregulated") + 
      scale_color_continuous(low = "red", high = "blue", name = "p.adjust", 
                             guide = guide_colorbar(reverse = TRUE)) +
      ggtitle(comp) +
      theme_bw() +
      theme(
        strip.background = element_rect(fill = "lightgrey"),
        strip.text = element_text(face = "bold", size = 14),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
      )
    
    # Save plot
    ggsave(paste0("Jan11_2026/plots/RNA/GSEA/", comp, "_downregulated.pdf"),
           plot = p_down, width = width, height = height)
    
    # Save results
    write.csv(gse_neg@result, 
              paste0("Jan11_2026/data/RNA/GSEA/", comp, "_gseaGO_downregulated.csv"),
              row.names = FALSE)
    
    print(p_down)
  } else {
    cat("No significant downregulated pathways found.\n")
  }
  
  # ---------------------------------------------------------------------------
  # 5. COMBINED PLOT (Optional - both up and down)
  # ---------------------------------------------------------------------------
  if (nrow(gse) > 0) {
    p_combined <- dotplot(gse, showCategory = 15, split = ".sign") + 
      facet_grid(.~.sign) +
      scale_color_continuous(low = "red", high = "blue", name = "p.adjust", 
                             guide = guide_colorbar(reverse = TRUE)) +
      ggtitle(paste(comp, "- GSEA Results")) +
      theme_bw() +
      theme(
        strip.background = element_rect(fill = "lightgrey"),
        strip.text = element_text(face = "bold", size = 12),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
      )
    
    ggsave(paste0("Jan11_2026/plots/RNA/GSEA/", comp, "_combined.pdf"),
           plot = p_combined, width = 10, height = height)
  }
  
  cat("\nCompleted:", comp, "\n")
}

# =============================================================================
# SUMMARY REPORT
# =============================================================================
cat("\n", rep("=", 80), "\n", sep = "")
cat("SUMMARY OF ALL COMPARISONS\n")
cat(rep("=", 80), "\n\n", sep = "")

for (comp in comparisons) {
  cat(comp, ":\n")
  full_results <- read.csv(paste0("Jan11_2026/data/RNA/GSEA/", comp, "_gseaGO_full.csv"))
  cat("  Total pathways:", nrow(full_results), "\n")
  cat("  Upregulated:", sum(full_results$NES > 0), "\n")
  cat("  Downregulated:", sum(full_results$NES < 0), "\n\n")
}
