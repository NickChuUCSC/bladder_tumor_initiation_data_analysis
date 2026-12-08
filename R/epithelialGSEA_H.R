levels(epithelial)

cluster.ids <- levels(epithelial)

plot_list <- list()

seuratGSEA <- function(data, cluster, cat, rank_by = c("signed_pval", 
                                                       "logFC", 
                                                       "auc_centered")) {
     
  rank_by <- match.arg(rank_by)
  coll <- msigdbr_collections()
  m_df <- msigdbr(species = "Mus musculus", category = cat)
  fgsea_sets<- m_df %>% split(x = .$gene_symbol, f = .$gs_name)
  
  if (typeof(data) == "S4") {
    data.genes <- wilcoxauc(data, seurat_assay = "SCT")
  } else {
    data.genes <- data
  }
  
  cluster.genes <- data.genes %>%
    dplyr::filter(group %in% cluster)
  
  cluster.genes <- switch(
    rank_by,
    "signed_pval" = {
      cluster.genes %>%
        mutate(pval_adj = replace(padj, padj == 0, .Machine$double.xmin),
               stat = -sign(logFC) * log10(pval_adj)) %>%
        dplyr::select(feature, stat)
    },
    "logFC" = {
      cluster.genes %>%
        dplyr::select(feature, stat = logFC)
    },
    "auc_centered" = {
      cluster.genes %>%
        mutate(stat = auc - 0.5) %>%
        dplyr::select(feature, stat)
    }
  )
  
  ranks <- deframe(cluster.genes %>% arrange(desc(stat)))
  
  fgseaRes<- fgsea(fgsea_sets, stats = ranks, nproc = 1)
  
  fgseaResTidy <- fgseaRes %>%
    as_tibble() %>%
    arrange(desc(NES))
  fgseaResTidy %>%
    dplyr::select(-leadingEdge, -ES) %>%
    arrange(padj) %>%
    head()
  
  gsea <- list("ResTidy" = fgseaResTidy, "sets" = fgsea_sets)
}

for (i in 1:length(cluster.ids)) {
  gsea <- seuratGSEA(epithelial, c(cluster.ids[i]), "H", "signed_pval")
  gsea$ResTidy$Enrichment <- ifelse(gsea$ResTidy$NES > 0, "Upregulated", "Downregulated")
  
  plot <- ggplot(gsea$ResTidy %>% 
                   filter(padj < 0.05) %>% 
                   head(n= 50), aes(reorder(pathway, NES), NES, fill = Enrichment)) +
    geom_col() +
    scale_fill_manual(values = c("Upregulated" = "#f7756d", 
                                 "Downregulated" = "#0d8992")) +
    coord_flip() +
    labs(x="Pathway", y="Normalized Enrichment Score",
         title=paste("Hallmark gene sets", cluster.ids[i])) + 
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5))
  
  print(plot)
  
  plot_list[[as.character(cluster.ids[i])]] <- plot 
}
