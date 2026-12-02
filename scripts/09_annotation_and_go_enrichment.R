# ==============================================================================
# Ensembl-to-Symbol Annotation & clusterProfiler GO Enrichment Analysis
# Input:  "C:/Users/gmont/Desktop/RNASeqData/DESeq2Contrast"
# Output: "C:/Users/gmont/Desktop/RNASeqData/go_enrichment"
# ==============================================================================

# Install required packages once if missing (keep commented out after installing):
# install.packages(c("dplyr", "ggplot2", "stringr", "ggrepel"))
# if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install(c("AnnotationDbi", "org.Mm.eg.db", "clusterProfiler", "enrichplot"))

library(AnnotationDbi)
library(org.Mm.eg.db)
library(clusterProfiler)
library(enrichplot)
library(dplyr)
library(ggplot2)
library(stringr)

# ---- 1. Paths & Thresholds (Use forward slashes "/" on Windows & Linux) ----
deseq_dir <- "C:/Users/gmont/Desktop/RNASeqData/DESeq2Contrast"
out_dir   <- "C:/Users/gmont/Desktop/RNASeqData/go_enrichment"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

padj_cutoff <- 0.05
lfc_cutoff  <- 1.0

# Contrast suffixes (without the "deseq2_all_" prefix or ".csv" extension)
contrasts <- c(
  "WT_Case_vs_WT_Control",
  "DKO_Case_vs_DKO_Control",
  "DKO_Control_vs_WT_Control",
  "DKO_Case_vs_WT_Case",
  "interaction_genotypeDKO_x_statusCase"
)

# ---- 2. Helper: Annotate Ensembl IDs with Mouse Gene Symbols ----
annotate_deseq_table <- function(df) {
  # Strip Ensembl version suffix if present (e.g., ENSMUSG00000000001.5 -> ENSMUSG00000000001)
  df$ensembl_id <- sub("\\..*$", "", df$gene_id)
  
  df$symbol <- AnnotationDbi::mapIds(
    x         = org.Mm.eg.db,
    keys      = df$ensembl_id,
    column    = "SYMBOL",
    keytype   = "ENSEMBL",
    multiVals = "first"
  )
  
  df$gene_name <- AnnotationDbi::mapIds(
    x         = org.Mm.eg.db,
    keys      = df$ensembl_id,
    column    = "GENENAME",
    keytype   = "ENSEMBL",
    multiVals = "first"
  )
  
  df$entrez_id <- AnnotationDbi::mapIds(
    x         = org.Mm.eg.db,
    keys      = df$ensembl_id,
    column    = "ENTREZID",
    keytype   = "ENSEMBL",
    multiVals = "first"
  )
  
  # Reorder columns so gene identifiers appear first
  df %>%
    dplyr::relocate(gene_id, ensembl_id, symbol, gene_name, entrez_id)
}

# ---- 3. Helper: Run enrichGO and Save Table + Dotplot ----
run_go_bp <- function(gene_vec, universe_vec, label, out_folder) {
  gene_vec <- unique(na.omit(gene_vec))
  universe_vec <- unique(na.omit(universe_vec))
  
  if (length(gene_vec) < 5) {
    message(sprintf("Skipping GO for %s (only %d genes).", label, length(gene_vec)))
    return(NULL)
  }
  
  ego <- enrichGO(
    gene          = gene_vec,
    universe      = universe_vec,
    OrgDb         = org.Mm.eg.db,
    keyType       = "ENSEMBL",
    ont           = "BP",            # Biological Process (can also use "MF", "CC", or "ALL")
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.05,
    readable      = TRUE             # Converts Ensembl IDs in geneID column to gene symbols
  )
  
  if (is.null(ego) || nrow(as.data.frame(ego)) == 0) {
    message(sprintf("No significant GO BP terms enriched for %s.", label))
    return(NULL)
  }
  
  # Save full enrichment table
  ego_df <- as.data.frame(ego)
  write.csv(ego_df, file.path(out_folder, paste0("GO_BP_", label, ".csv")), row.names = FALSE)
  
  # Reduce semantic redundancy for cleaner visualization
  ego_simp <- clusterProfiler::simplify(ego, cutoff = 0.7, by = "p.adjust", select_fun = min)
  write.csv(as.data.frame(ego_simp), file.path(out_folder, paste0("GO_BP_", label, "_simplified.csv")), row.names = FALSE)
  
  # Dotplot of top 15 non-redundant GO terms
  p_dot <- dotplot(ego_simp, showCategory = 15) +
    scale_y_discrete(labels = function(x) str_wrap(x, width = 45)) +
    ggtitle(paste("GO Biological Process:", gsub("_", " ", label))) +
    theme_bw(base_size = 10) +
    theme(plot.title = element_text(face = "bold", size = 11))
  
  ggsave(
    filename = file.path(out_folder, paste0("dotplot_GO_BP_", label, ".png")),
    plot     = p_dot,
    width    = 8.5,
    height   = 6.5,
    dpi      = 300
  )
  
  invisible(ego_simp)
}

# ---- 4. Helper: Labeled Volcano Plot with Top Gene Symbols ----
plot_annotated_volcano <- function(annot_df, contrast_name, out_folder, top_n = 15) {
  vdf <- annot_df %>%
    dplyr::mutate(
      neg_log10_padj = -log10(ifelse(is.na(padj) | padj == 0, 1e-300, padj)),
      label_name     = ifelse(!is.na(symbol) & symbol != "", symbol, ensembl_id),
      regulation     = dplyr::case_when(
        !is.na(padj) & padj < padj_cutoff & log2FoldChange >  lfc_cutoff ~ "Up",
        !is.na(padj) & padj < padj_cutoff & log2FoldChange < -lfc_cutoff ~ "Down",
        TRUE                                                             ~ "Not Significant"
      )
    )
  
  top_labels <- vdf %>%
    dplyr::filter(regulation != "Not Significant") %>%
    dplyr::arrange(padj) %>%
    head(top_n)
  
  p_vol <- ggplot(vdf, aes(x = log2FoldChange, y = neg_log10_padj, color = regulation)) +
    geom_point(alpha = 0.6, size = 1.4) +
    scale_color_manual(values = c("Up" = "#D95F02", "Down" = "#2B5C8F", "Not Significant" = "#BDBDBD")) +
    geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = -log10(padj_cutoff), linetype = "dashed", color = "grey40") +
    labs(
      title = paste("Annotated Volcano:", gsub("_", " ", contrast_name)),
      x     = expression(log[2] ~ "Fold Change"),
      y     = expression(-log[10] ~ "(adjusted p-value)"),
      color = "Direction"
    ) +
    theme_bw(base_size = 11)
  
  if (nrow(top_labels) > 0) {
    if (requireNamespace("ggrepel", quietly = TRUE)) {
      p_vol <- p_vol + ggrepel::geom_text_repel(
        data         = top_labels,
        aes(label    = label_name),
        size         = 3,
        max.overlaps = 20,
        show.legend  = FALSE
      )
    } else {
      p_vol <- p_vol + geom_text(
        data        = top_labels,
        aes(label   = label_name),
        vjust       = -0.6,
        size        = 2.8,
        show.legend = FALSE
      )
    }
  }
  
  ggsave(
    filename = file.path(out_folder, paste0("volcano_annotated_", contrast_name, ".png")),
    plot     = p_vol,
    width    = 8.5,
    height   = 6.5,
    dpi      = 300
  )
}

# ---- 5. Main Loop Over All Contrasts ----
compare_gene_lists <- list()
common_universe    <- NULL

for (cname in contrasts) {
  in_file <- file.path(deseq_dir, paste0("deseq2_all_", cname, ".csv"))
  if (!file.exists(in_file)) {
    warning("File not found, skipping: ", in_file)
    next
  }
  
  message("\n==================================================")
  message("Processing contrast: ", cname)
  message("==================================================")
  
  res_raw   <- read.csv(in_file, stringsAsFactors = FALSE)
  res_annot <- annotate_deseq_table(res_raw)
  
  # Save annotated full and significant tables
  sig_all <- res_annot %>%
    dplyr::filter(!is.na(padj), padj < padj_cutoff, abs(log2FoldChange) > lfc_cutoff)
  
  sig_up   <- sig_all %>% dplyr::filter(log2FoldChange >  lfc_cutoff)
  sig_down <- sig_all %>% dplyr::filter(log2FoldChange < -lfc_cutoff)
  
  write.csv(res_annot, file.path(out_dir, paste0("annotated_all_", cname, ".csv")), row.names = FALSE)
  write.csv(sig_all,   file.path(out_dir, paste0("annotated_sig_", cname, ".csv")), row.names = FALSE)
  
  cat(sprintf(
    "  Total tested: %d | Sig total: %d (Up: %d, Down: %d)\n",
    nrow(res_annot), nrow(sig_all), nrow(sig_up), nrow(sig_down)
  ))
  
  # Save annotated volcano plot
  plot_annotated_volcano(res_annot, cname, out_dir, top_n = 15)
  
  # Background universe = all genes tested in this contrast
  universe_genes <- unique(res_annot$ensembl_id)
  if (is.null(common_universe)) {
    common_universe <- universe_genes
  }
  
  # Run GO BP enrichment for Up, Down, and Combined DEGs
  run_go_bp(sig_up$ensembl_id,   universe_genes, paste0(cname, "_UP"),   out_dir)
  run_go_bp(sig_down$ensembl_id, universe_genes, paste0(cname, "_DOWN"), out_dir)
  run_go_bp(sig_all$ensembl_id,  universe_genes, paste0(cname, "_ALL"),  out_dir)
  
  # Store key infection & interaction sets for side-by-side comparison
  if (cname %in% c("WT_Case_vs_WT_Control", "DKO_Case_vs_DKO_Control")) {
    short_lbl <- ifelse(grepl("^WT_", cname), "WT_Infection", "DKO_Infection")
    compare_gene_lists[[paste0(short_lbl, "_Up")]]   <- sig_up$ensembl_id
    compare_gene_lists[[paste0(short_lbl, "_Down")]] <- sig_down$ensembl_id
  } else if (cname == "interaction_genotypeDKO_x_statusCase") {
    compare_gene_lists[["Interaction_Pos"]] <- sig_up$ensembl_id
    compare_gene_lists[["Interaction_Neg"]] <- sig_down$ensembl_id
  }
}

# ---- 6. Side-by-Side Pathway Comparison Across WT, DKO, and Interaction ----
compare_gene_lists <- compare_gene_lists[lengths(compare_gene_lists) >= 5]

if (length(compare_gene_lists) >= 2) {
  message("\nRunning compareCluster across WT infection, DKO infection, and Interaction...")
  
  ck <- compareCluster(
    geneClusters  = compare_gene_lists,
    fun           = "enrichGO",
    OrgDb         = org.Mm.eg.db,
    keyType       = "ENSEMBL",
    ont           = "BP",
    universe      = common_universe,
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.05,
    readable      = TRUE
  )
  
  if (!is.null(ck) && nrow(as.data.frame(ck)) > 0) {
    ck_simp <- clusterProfiler::simplify(ck, cutoff = 0.7, by = "p.adjust", select_fun = min)
    write.csv(as.data.frame(ck_simp), file.path(out_dir, "GO_BP_compareCluster_WT_vs_DKO.csv"), row.names = FALSE)
    
    p_cmp <- dotplot(ck_simp, showCategory = 8) +
      scale_y_discrete(labels = function(x) str_wrap(x, width = 45)) +
      ggtitle("GO Biological Process Comparison: WT vs. DKO Infection Response") +
      theme_bw(base_size = 10) +
      theme(
        axis.text.x = element_text(angle = 35, hjust = 1),
        plot.title  = element_text(face = "bold", size = 11)
      )
    
    ggsave(
      filename = file.path(out_dir, "dotplot_compareCluster_WT_vs_DKO.png"),
      plot     = p_cmp,
      width    = 10.5,
      height   = 8,
      dpi      = 300
    )
  }
}

message("\nAnnotation and GO enrichment finished! Results saved to: ", out_dir)

