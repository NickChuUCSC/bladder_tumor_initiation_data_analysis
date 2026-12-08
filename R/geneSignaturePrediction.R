# ROC ----
library(tidyverse, Seurat, pROC, glmnet, caret)

# Generating Gene Signatures
bas_sig <- c("Proliferative Basal", "SCC")
lum_sig <- c("Type I", "Type II")

bulk.lum <- FindMarkers(object = epithelial, 
                        ident.1 = lum_sig,
                        test.use = "wilcox", 
                        min.cells.group = 10,
                        min.pct = 0.5,
                        logfc.threshold = 0.5,
                        only.pos = T)

bulk.lum <- bulk.lum %>% 
  rownames_to_column("gene" ) %>%
  mutate(gene = toupper(gene)) %>%
  arrange(desc(avg_log2FC)) %>% 
  slice_head(n = 20)

bulk.bas <- FindMarkers(object = epithelial, 
                        ident.1 = bas_sig,
                        test.use = "wilcox", 
                        min.cells.group = 10,
                        min.pct = 0.5,
                        logfc.threshold = 0.5,
                        only.pos = T)

bulk.bas <- bulk.bas %>% 
  rownames_to_column("gene") %>% 
  mutate(gene = toupper(gene)) %>%
  arrange(desc(avg_log2FC)) %>% 
  slice_head(n = 20)

lum <- read.csv("Luminal_signature_results.csv")
bas <- read.csv("Basal_signature_results.csv")

baylor <- c("KRT5", "KRT6A", "KRT6B", "KRT6C", "KRT14", 
            "KRT17", "CD44", "ITGA6", "EGFR", "JAK2", "STAT3", 
            "GATA3", "FOXA1", "PPARG", "UPK1A", "UPK1B", "UPK2", "UPK3A")

bas_baylor <- (Gene = c(baylor, bas$Gene))

lasso_logistic_split <- function(df, gene_sig, outcome_col = "subtype_status", 
                                 train_frac = 0.7, seed = 100) {
  set.seed(seed)
  
  # 1. Validate gene signature against available columns
  valid_genes <- intersect(gene_sig, colnames(df))
  missing_genes <- setdiff(gene_sig, colnames(df))
  if (length(missing_genes) > 0) {
    message("Missing genes dropped: ", paste(missing_genes, collapse = ", "))
  }
  
  X <- df[, valid_genes, drop = FALSE]
  y <- as.factor(df[["status_bin_tumor"]])
  
  if (nlevels(y) != 2) stop("Outcome column must have exactly 2 levels (Basal/Luminal).")
  
  # 2. Check for missing data before doing anything else
  if (anyNA(X)) stop("NAs present in predictor matrix — impute or remove before proceeding.")
  
  # 3. Stratified train/test split on the OUTCOME (not survival time)
  train_idx <- createDataPartition(y, p = train_frac, list = FALSE)
  X_train <- X[train_idx, , drop = FALSE]; y_train <- y[train_idx]
  X_test  <- X[-train_idx, , drop = FALSE]; y_test  <- y[-train_idx]
  
  # 4. Remove near-zero variance predictors — fit on TRAIN only, apply to both
  nzv <- nearZeroVar(X_train)
  if (length(nzv) > 0) {
    message("Removing near-zero variance predictors: ", paste(colnames(X_train)[nzv], collapse = ", "))
    X_train <- X_train[, -nzv, drop = FALSE]
    X_test  <- X_test[, colnames(X_train), drop = FALSE]
  }
  
  # 5. Fit LASSO-logistic with cross-validated lambda, optimizing AUC
  lasso_mod <- cv.glmnet(
    x = as.matrix(X_train), y = y_train,
    family = "binomial", alpha = 1, type.measure = "auc"
  )
  
  # 6. Extract selected genes at lambda.min
  coef_lasso <- coef(lasso_mod, s = "lambda.min")
  selected_vars <- rownames(coef_lasso)[coef_lasso[, 1] != 0]
  selected_vars <- setdiff(selected_vars, "(Intercept)")
  
  if (length(selected_vars) == 0) {
    warning("No genes selected at lambda.min; falling back to lambda.1se.")
    coef_lasso <- coef(lasso_mod, s = "lambda.1se")
    selected_vars <- setdiff(rownames(coef_lasso)[coef_lasso[, 1] != 0], "(Intercept)")
  }
  if (length(selected_vars) == 0) {
    warning("No genes selected at either lambda — signature may have no discriminative signal here.")
    return(NULL)
  }
  message("Selected genes: ", paste(selected_vars, collapse = ", "))
  
  # 7. Predict on test set, compute ROC/AUC
  pred_probs <- predict(lasso_mod, newx = as.matrix(X_test), s = "lambda.min", type = "response")
  
  roc_obj <- roc(response = y_test, predictor = as.numeric(pred_probs), quiet = TRUE)
  auc_val <- auc(roc_obj)
  message("Test AUC: ", round(auc_val, 3))
  
  return(list(
    lasso_model    = lasso_mod,
    selected_genes = selected_vars,
    roc            = roc_obj,
    auc            = auc_val,
    test_labels    = y_test,
    test_probs     = as.numeric(pred_probs)
  ))
}

df_bas_split <- lasso_logistic_split(df_2, bas$Gene)
df_lum_split <- lasso_logistic_split(df_2, lum$Gene)
df_baylor_split <- lasso_logistic_split(df_2, baylor$Gene)
df_merge_split <- lasso_logistic_split(df_2, bas_baylor$Gene)

plot(df_bas_split$roc, col = "#2c7fb8", print.auc = T, 
     print.auc.y = 0.5, 
     print.auc.x = 0.20,
     print.auc.cex = 1.25)
plot(df_lum_split$roc, add = T, col = "#f03b20", print.auc = T, 
     print.auc.y = 0.45,
     print.auc.x = 0.2,
     print.auc.cex = 1.25)
plot(df_baylor_split$roc, add = T, col = "#5c62d6", print.auc = T, 
     print.auc.y = 0.40,
     print.auc.x = 0.2,
     print.auc.cex = 1.25)
plot(df_merge_split$roc, add = T, col = "#F6BD60", print.auc = T, 
     print.auc.y = 0.35,
     print.auc.x = 0.2,
     print.auc.cex = 1.25)

legend("bottomright", 
       legend = c("Basal Signature", "Luminal Signature", "Baylor 18-gene classifier", "Baylor-Basal Merge"),
       col = c("#2c7fb8", "#f03b20", "#5c62d6", "#F6BD60"), 
       lwd = 4,
       cex = 1.25)


# Proliferative ----
saveRDS(df_prolif, "prolif_roc_v2.rds")
prolif <- FindMarkers(object = epithelial, 
                        ident.1 = "Proliferative Basal",
                        test.use = "wilcox", 
                        min.cells.group = 10,
                        min.pct = 0.5,
                        logfc.threshold = 0.5,
                        only.pos = T)

prolif_mark <- prolif %>% 
  rownames_to_column("gene") %>%
  mutate(gene = toupper(gene)) %>%
  arrange(desc(avg_log2FC)) %>% 
  slice_head(n = 20)

df_prolif <- lasso_logistic_split(df_2, prolif_mark$gene)

plot(df_prolif$roc, 
    plot = T, 
    print.auc = T, 
    print.auc.y = 0.45,
    print.auc.x = 0.2,
    print.auc.cex = 1.5,
    col = "#2c7fb8", 
    lwd = 4,
    legacy.axes = T)

legend("bottomright", 
       legend = c("Proliferative Basal"),
       col = c("#2c7fb8"), 
       lwd = 4,
       cex = 1.5)

# SCC ----
saveRDS(df_scc, "scc_roc_v2.rds")
scc <- FindMarkers(object = epithelial, 
                      ident.1 = "SCC",
                      test.use = "wilcox", 
                      min.cells.group = 10,
                      min.pct = 0.5,
                      logfc.threshold = 0.5,
                      only.pos = T)

scc_mark <- scc %>% 
  rownames_to_column("gene") %>%
  mutate(gene = toupper(gene)) %>%
  arrange(desc(avg_log2FC)) %>% 
  slice_head(n = 20)

df_scc <- lasso_logistic_split(df_2, scc_mark$gene)

plot(df_scc$roc, 
     plot = T, 
     print.auc = T, 
     print.auc.y = 0.45,
     print.auc.x = 0.2,
     print.auc.cex = 1.5,
     col = "#2c7fb8", 
     lwd = 4,
     legacy.axes = T)

legend("bottomright", 
       legend = c("SC"),
       col = c("#2c7fb8"), 
       lwd = 4,
       cex = 1.5)

# Type I ----
saveRDS(df_t1, "t1_roc_v2.rds")
t1 <- FindMarkers(object = epithelial, 
                   ident.1 = "Type I",
                   test.use = "wilcox", 
                   min.cells.group = 10,
                   min.pct = 0.5,
                   logfc.threshold = 0.5,
                   only.pos = T)

t1_mark <- t1 %>% 
  rownames_to_column("gene") %>%
  mutate(gene = toupper(gene)) %>%
  arrange(desc(avg_log2FC)) %>% 
  slice_head(n = 20)

df_t1 <- lasso_logistic_split(df_2, t1_mark$gene)

plot(df_t1$roc, 
     plot = T, 
     print.auc = T, 
     print.auc.y = 0.45,
     print.auc.x = 0.2,
     print.auc.cex = 1.5,
     col = "#f03b20", 
     lwd = 4,
     legacy.axes = T)

legend("bottomright", 
       legend = c("Type I"),
       col = c("#f03b20"), 
       lwd = 4,
       cex = 1.5)

# Type II ----
saveRDS(df_t2, "t2_roc_v2.rds")
t2 <- FindMarkers(object = epithelial, 
                  ident.1 = "Type II",
                  test.use = "wilcox", 
                  min.cells.group = 10,
                  min.pct = 0.5,
                  logfc.threshold = 0.5,
                  only.pos = T)

t2_mark <- t2 %>% 
  rownames_to_column("gene") %>%
  mutate(gene = toupper(gene)) %>%
  arrange(desc(avg_log2FC)) %>% 
  slice_head(n = 20)

df_t2 <- lasso_logistic_split(df_2, t2_mark$gene)

plot(df_t2$roc, 
     plot = T, 
     print.auc = T, 
     print.auc.y = 0.45,
     print.auc.x = 0.2,
     print.auc.cex = 1.5,
     col = "#f03b20", 
     lwd = 4,
     legacy.axes = T)

legend("bottomright", 
       legend = c("Type II"),
       col = c("#f03b20"), 
       lwd = 4,
       cex = 1.5)



# Statistics ---- 
export_lasso_cox_results <- function(lasso_split_result, signature_name = "Signature", file_path = "lasso_cox_results.xlsx") {
  
  # Extract models and data
  cox_mod <- lasso_split_result$cox_model
  test_data <- lasso_split_result$test_data
  
  # 1. Extract Cox model stats (HR, CI, p-values)
  cox_sum <- summary(cox_mod)
  cox_stats <- data.frame(
    Gene = rownames(cox_sum$coef),
    HR = round(cox_sum$coef[, "exp(coef)"], 3),
    CI_lower = round(cox_sum$conf.int[, "lower .95"], 3),
    CI_upper = round(cox_sum$conf.int[, "upper .95"], 3),
    p_value = signif(cox_sum$coef[, "Pr(>|z|)"], 3),
    stringsAsFactors = FALSE
  )
  
  # 2. Concordance index from Cox model
  c_index <- cox_sum$concordance[1]
  
  # 3. ROC and 95% CI on test risk scores
  roc_obj <- roc(response = test_data$event, predictor = as.numeric(test_data$risk_score))
  auc_val <- as.numeric(auc(roc_obj))
  auc_ci <- ci.auc(roc_obj)
  
  # 4. Create model summary table
  model_summary <- data.frame(
    Signature = signature_name,
    Concordance_Index = round(c_index, 3),
    AUC = round(auc_val, 3),
    AUC_CI_lower = round(auc_ci[1], 3),
    AUC_CI_upper = round(auc_ci[3], 3),
    stringsAsFactors = FALSE
  )
  
  # 5. Export to Excel
  wb <- createWorkbook()
  
  addWorksheet(wb, "Cox_Model_Stats")
  writeData(wb, "Cox_Model_Stats", cox_stats)
  
  addWorksheet(wb, "Model_Performance")
  writeData(wb, "Model_Performance", model_summary)
  
  addWorksheet(wb, "Test_Data_RiskScores")
  writeData(wb, "Test_Data_RiskScores", test_data)
  
  saveWorkbook(wb, file_path, overwrite = TRUE)
  
  message("Results exported to ", file_path)
  
  # Also return the tables invisibly
  invisible(list(
    cox_stats = cox_stats,
    model_summary = model_summary,
    test_data = test_data
  ))
}

# For basal signature
export_lasso_cox_results(df_bas_split, signature_name = "Basal", file_path = "Basal_signature_results.xlsx")

# For luminal signature
export_lasso_cox_results(df_lum_split, signature_name = "Luminal", file_path = "Luminal_signature_results.xlsx")

# For prolif
export_lasso_cox_results(df_prolif, signature_name = "Proliferative Basal", file_path = "Proliferative_Basal_signature_results.xlsx")

# For scc
export_lasso_cox_results(df_scc, signature_name = "SCC", file_path = "SCC_signature_results.xlsx")

# For Type 1
export_lasso_cox_results(df_t1, signature_name = "Type I", file_path = "T1_signature_results.xlsx")

# For Type II
export_lasso_cox_results(df_t2, signature_name = "Type II", file_path = "TII_signature_results.xlsx")

extract_stats <- function(result, sig_name = NULL) {
  if (is.null(result)) {
    return(data.frame(
      signature = sig_name, n_genes_input = NA, n_genes_selected = 0,
      auc = NA, ci_lower = NA, ci_upper = NA,
      sensitivity = NA, specificity = NA, threshold = NA,
      n_test = NA, n_test_mibc = NA, n_test_nmibc = NA,
      selected_genes = NA
    ))
  }
  
  # AUC + 95% CI (DeLong method, pROC default)
  ci_vals <- ci.auc(result$roc, method = "bootstrap", boot.n = 2000)
  
  # Youden's J optimal threshold, with sens/spec at that point
  best_coords <- coords(result$roc, x = "best", best.method = "youden",
                        ret = c("threshold", "sensitivity", "specificity"),
                        transpose = FALSE)
  
  data.frame(
    signature        = sig_name,
    n_genes_selected = length(result$selected_genes),
    auc              = as.numeric(result$auc),
    ci_lower         = as.numeric(ci_vals[1]),
    ci_upper         = as.numeric(ci_vals[3]),
    sensitivity      = best_coords$sensitivity,
    specificity      = best_coords$specificity,
    threshold        = best_coords$threshold,
    n_test           = length(result$test_labels),
    n_test_basal      = sum(result$test_labels == levels(result$test_labels)[2]),
    n_test_luminal     = sum(result$test_labels == levels(result$test_labels)[1]),
    selected_genes   = paste(result$selected_genes, collapse = ", ")
  )
}

bas_stats <- extract_stats(df_bas_split, sig_name = "Basal_signature")
lum_stats <- extract_stats(df_lum_split, sig_name = "Luminal_signature")
bay_stats <- extract_stats(df_baylor_split, sig_name = "Baylor_signature")
merg_stats <- extract_stats(df_merge_split, sig_name = "Merge_signature")
