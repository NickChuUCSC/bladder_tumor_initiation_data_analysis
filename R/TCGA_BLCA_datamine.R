# Load packages
library(TCGAbiolinks, 
        limma, 
        edgeR, 
        glmnet, 
        SummarizedExperiment, 
        tidyverse, 
        biomaRt, 
        org.Hs.eg.db,
        AnnotationDbi)

TCGAbiolinks:::getProjectSummary("TCGA-BLCA")

query <- GDCquery(project = "TCGA-BLCA", 
                  data.category = "Transcriptome Profiling",
                  data.type = "Gene Expression Quantification")

GDCdownload(query = query,
            method = "api",
            files.per.chunk = 20
            )

blca <- GDCprepare(query = query, summarizedExperiment = T)

limma_pipeline = function(
    tcga_data,
    condition_variable,
    reference_group=NULL){
  
  design_factor = colData(tcga_data)[, condition_variable, drop=T]
  
  group = factor(design_factor)
  if(!is.null(reference_group)){group = relevel(group, ref=reference_group)}
  
  design = model.matrix(~ group)
  
  dge = DGEList(counts=assay(tcga_data),
                samples=colData(tcga_data),
                genes=as.data.frame(rowData(tcga_data)))
  
  # filtering
  keep = filterByExpr(dge,design)
  dge = dge[keep,,keep.lib.sizes=FALSE]
  rm(keep)
  
  # Normalization (TMM followed by voom)
  dge = calcNormFactors(dge)
  v = voom(dge, design, plot=TRUE)
  
  # Fit model to data given design
  fit = lmFit(v, design)
  fit = eBayes(fit)
  
  # Show top genes
  topGenes = topTable(fit, coef=ncol(design), number = 28087, sort.by="p")
  
  return(
    list(
      voomObj=v, # normalized data
      fit=fit, # fitted model and statistics
      topGenes=topGenes # the 100 most differentially expressed genes
    )
  )
}

limma_res <- limma_pipeline(tcga_data = blca,
                           condition_variable = "definition",
                           reference_group = "Solid Tissue Normal"
                           )

expr_df = limma_res$topGenes

clinical = (blca@colData)
clin_df <- clinical

clin_df = clinical[clinical$definition == "Primary solid Tumor",
                   c("patient",
                     "vital_status",
                     "days_to_death",
                     "days_to_last_follow_up",
                     "tumor_grade")]

clin_df$deceased = clin_df$vital_status == "Dead"
rna <- as.data.frame(SummarizedExperiment::assay(blca))
clinical <- data.frame(blca@colData)

# Filter out low/no-expression genes
fif <- ncol(rna) / 2
no_exp_genes <- rownames(rna)[rowSums(rna == 0) > fif]
rna <- rna[!rownames(rna) %in% no_exp_genes, ]
# Separate tumor vs normal
normal_index <- grep("^.{13}1", colnames(rna))
tumor_index  <- grep("^.{13}0", colnames(rna))

# Normalize counts using voom (limma)
vm <- function(x) {
  cond <- factor(ifelse(seq_len(ncol(x)) %in% tumor_index, "tumor", "normal"))
  design <- model.matrix(~1 + cond)
  v <- voom(as.matrix(x), design = design, plot = FALSE)
  v$E
}
rna_vm <- vm(rna)
colnames(rna_vm) <- colnames(rna)

# Z‑score against normal
zscore_norm <- function(tumor, normal) {
  mean_n <- rowMeans(normal)
  sd_n   <- apply(normal, 1, sd)
  sweep(tumor, 1, mean_n, "-") / sd_n
}

z_rna <- zscore_norm(rna_vm[, tumor_index], rna_vm[, normal_index])

clinical <- clinical %>% 
  mutate(time = ifelse(!is.na(days_to_death),
                       days_to_death,
                       days_to_last_follow_up),
         status = ifelse(vital_status == "Dead" & !is.na(days_to_death),1,0))

# Replace zeros in time with NA to avoid zero-time issues
clinical$time[clinical$time == 0] <- NA

convert_human_ensembl_to_symbol <- function(df, species = "hsapiens_gene_ensembl") {
  
  ens <- sub("\\.[0-9]+$", "", rownames(df))
  
  mart <- useEnsembl(biomart = "genes", dataset = species)
  bm <- getBM(
    attributes = c("ensembl_gene_id", "hgnc_symbol"),
    filters    = "ensembl_gene_id",
    values     = ens,
    mart       = mart
  )
  bm_map <- setNames(bm$hgnc_symbol, bm$ensembl_gene_id)
  symbols <- bm_map[ens]
  
  missing <- is.na(symbols) | symbols == ""
  if (any(missing)) {
    fb <- mapIds(
      org.Hs.eg.db,
      keys = ens[missing],
      column = "SYMBOL",
      keytype = "ENSEMBL",
      multiVals = "first"
    )
    symbols[missing] <- fb
  }
  
  new_names <- ifelse(!is.na(symbols) & symbols != "", symbols, ens)
  unique_names <- make.names(new_names, unique = TRUE)
  rownames(df) <- unique_names
  
  return(as.data.frame(df))
}

z_rna <- convert_human_ensembl_to_symbol(z_rna)

View(z_rna)

df <- t(z_rna)
df <- merge(clinical, df, by = 'row.names', all = T) %>% 
  column_to_rownames(var = "Row.names")
df_1 <- as.data.frame(df)


clinical <- clinical %>% 
  mutate(time = ifelse(!is.na(days_to_death),
                       days_to_death,
                       days_to_last_follow_up),
         status = ifelse(vital_status == "Dead" & !is.na(days_to_death),1,0))

df_2 <- df_1 %>% mutate(new_death = if_else(!is.na(age_at_diagnosis) & !is.na(days_to_birth),
                             age_at_diagnosis - days_to_birth, NA_real_))


df_2 <- df_2 %>% filter(!is.na(new_death))

basal <- c("Basal_squamous")
luminal <- c("Luminal", "Luminal_infiltrated", "Luminal_papillary")

df_2 <- df_2 %>%
  mutate(status_bin_tumor = case_when(
    paper_mRNA.cluster %in% basal ~ 0,
    paper_mRNA.cluster %in% luminal ~ 1))

df_2 <- df_2 %>% filter(!is.na(status_bin_tumor))
df_2 <- df_2 %>% drop_na(TSPAN6)

table(df_2$paper_mRNA.cluster)
