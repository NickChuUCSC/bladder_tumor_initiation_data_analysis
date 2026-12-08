library(survival)
library(survminer)
library(openxlsx)
library(dplyr)

###### Subsetting data for DGE #####
Bulk <- AggregateExpression(epithelial,
                            assays = "SCT",
                            return.seurat = T, 
                            slot = "data")

bas_sig <- c("Proliferative Basal", "SCC")
lum_sig <- c("Type I", "Type II")


# days to months ---- 

bulk.lum <- FindMarkers(object = Bulk, 
                        ident.1 = lum_sig,
                        test.use = "wilcox", 
                        min.cells.group = 1,
                        min.pct = 0.25,
                        logfc.threshold = 0.25,
                        only.pos = T)

# bulk.lum <- bulk.lum %>% arrange(desc(avg_log2FC))
rownames_lum <- rownames(bulk.lum)
lum_markers_bulk <- rownames_lum[1:60] %>% toupper()

bulk.bas <- FindMarkers(object = Bulk, 
                        ident.1 = bas_sig,
                        test.use = "wilcox", 
                        min.cells.group = 1,
                        min.pct = 0.25,
                        logfc.threshold = 0.25,
                        only.pos = T)

# bulk.bas <- bulk.bas %>% arrange(desc(avg_log2FC))
rownames_bas <- rownames(bulk.bas)
bas_markers_bulk <- rownames_bas[1:60] %>% toupper()

lasso_cox_surv <- function(df, gene_sig) {
  
  # Prepare survival object
  surv_object <- Surv(time = df$new_death, event = df$status_bin_tumor)
  df_sub <- df %>% dplyr::select(any_of(gene_sig))
  
  # Complete cases only
  x_matrix <- as.matrix(df_sub)
  cc_idx <- complete.cases(x_matrix)
  x_matrix <- x_matrix[cc_idx, ]
  surv_object <- surv_object[cc_idx]
  
  # LASSO-Cox with cross-validation
  lasso_model <- cv.glmnet(
    x = x_matrix,
    y = surv_object,
    family = "cox",
    alpha = 1,
    type.measure = "C",
    cox.ties = "breslow"
  )
  
  # Selected variables
  coef_lasso <- coef(lasso_model, s = "lambda.min")
  selected_vars <- rownames(coef_lasso)[which(coef_lasso != 0)]
  
  # Cox model on selected variables
  df_selected <- df[cc_idx, c("new_death", "status_bin_tumor", selected_vars)]
  cox_model_selected <- coxph(Surv(new_death, status_bin_tumor) ~ ., data = df_selected)
  cox_summary <- summary(cox_model_selected)
  
  # Extract LASSO coefficients for selected vars
  lasso_coefs_vec <- as.numeric(coef_lasso[selected_vars, ])
  names(lasso_coefs_vec) <- selected_vars
  
  # Risk scores
  df$risk_score <- NA
  df$risk_score[cc_idx] <- predict(cox_model_selected, type = "risk")
  
  # Variable-level stats from coxph summary
  var_stats <- data.frame(
    term     = rownames(cox_summary$coef),
    lasso_coef = round(lasso_coefs_vec[rownames(cox_summary$coef)], 4),
    HR       = round(cox_summary$coef[, "exp(coef)"], 3),
    CI_lower = round(cox_summary$conf.int[, "lower .95"], 3),
    CI_upper = round(cox_summary$conf.int[, "upper .95"], 3),
    p_val    = signif(cox_summary$coef[, "Pr(>|z|)"], 3),
    row.names = NULL
  )
  
  # Overall model stats
  model_stats <- list(
    n_genes_input    = length(gene_sig),
    n_genes_selected = length(selected_vars),
    selected_genes   = selected_vars,
    lambda_min       = lasso_model$lambda.min,
    cv_cindex        = max(1 - lasso_model$cvm),  # Cross-validated C-index
    concordance      = cox_summary$concordance[1],
    concordance_se   = cox_summary$concordance[2],
    likelihood_ratio = cox_summary$logtest[1],
    likelihood_p     = cox_summary$logtest[3],
    wald_test        = cox_summary$waldtest[1],
    wald_p           = cox_summary$waldtest[3],
    score_test       = cox_summary$sctest[1],
    score_p          = cox_summary$sctest[3]
  )
  
  return(list(
    data           = df,
    lasso_model    = lasso_model,
    cox_model      = cox_model_selected,
    variable_stats = var_stats,
    model_stats    = model_stats
  ))
}

df_2 <- df_2 %>% filter(!is.na(new_death))

surv_bas <- lasso_cox_surv(df_2, bas_markers_bulk)

write.csv(surv_bas$variable_stats, "bas_sig_cox_regression.csv")

# Survival Analysis

cut <- surv_cutpoint(
  data = surv_bas$data,
  time = "new_death",
  event = "status_bin_tumor",
  variables = "risk_score",
  minprop = 0.1
)

surv_bas$data$grp <- surv_categorize(cut)$risk_score
surv_bas$data$grp_bin <- ifelse(surv_bas$data$grp == "high", 1, 0)
surv_bas$data$grp_bin <- factor(surv_bas$data$grp_bin, levels = c(0, 1))

# Luminal ----
surv_lum <- lasso_cox_surv(df_2, lum_markers_bulk)

write.csv(surv_lum$variable_stats, "lum_sig_cox_regression.csv")

# Survival Analysis

cut <- surv_cutpoint(
  data = surv_lum$data,
  time = "new_death",
  event = "status_bin_tumor",
  variables = "risk_score",
  minprop = 0.1
)


surv_lum$data$grp <- surv_categorize(cut)$risk_score
surv_lum$data$grp_bin <- ifelse(surv_lum$data$grp == "high", 1, 0)
surv_lum$data$grp_bin <- factor(surv_lum$data$grp_bin, levels = c(0, 1))

surv_all <- surv_bas$data
surv_all$risk_score_l <- surv_lum$data$risk_score
surv_all$grp_l <- surv_lum$data$grp
surv_all$grp_bin_l <- surv_lum$data$grp_bin


surv_data <- surv_all %>%
  mutate(
    group = case_when(
      grp_bin == 1 & grp_bin_l == 1 ~ "Both Signatures",
      grp_bin == 1 & grp_bin_l == 0 ~ "Basal Signature",
      grp_bin == 0 & grp_bin_l == 1 ~ "Luminal Signature",
      TRUE                    ~ "No Signature"
    ),
    group = factor(group, levels = c("No Signature", 
                                     "Basal Signature", 
                                     "Luminal Signature", 
                                     "Both Signatures"))
  )


fit <- survfit(Surv(new_death, status_bin_tumor) ~ group, data = surv_data)

export_combined_km_stats <- function(surv_data, time_col = "new_death", event_col = "status_bin", group_col = "group", file_path = "combined_km_stats.xlsx") {
  
  # Ensure group is factor
  surv_data[[group_col]] <- factor(surv_data[[group_col]])
  groups <- levels(surv_data[[group_col]])
  
  # 1. Group summary: N, events
  group_summary <- surv_data %>%
    group_by(.data[[group_col]]) %>%
    summarise(
      N = n(),
      Events = sum(.data[[event_col]]),
      .groups = "drop"
    )
  
  # Median survival + 95% CI per group
  medians_list <- lapply(groups, function(g) {
    df_sub <- surv_data[surv_data[[group_col]] == g, ]
    fit <- survfit(Surv(df_sub[[time_col]], df_sub[[event_col]]) ~ 1)
    med <- summary(fit)$table["median"]
    lower <- summary(fit)$table["0.95LCL"]
    upper <- summary(fit)$table["0.95UCL"]
    tibble(
      group = g,
      Median_Survival = as.numeric(med),
      CI_Lower = as.numeric(lower),
      CI_Upper = as.numeric(upper)
    )
  })
  
  median_surv_df <- bind_rows(medians_list)
  median_surv_df <- median_surv_df %>% rename(!!group_col := group)
  
  # Join median survival to group summary
  group_summary <- left_join(group_summary, median_surv_df, by = group_col)
  
  # 2. Overall log-rank p-value
  logrank_test <- survdiff(as.formula(paste0("Surv(", time_col, ", ", event_col, ") ~ ", group_col)), data = surv_data)
  p_val_overall <- 1 - pchisq(logrank_test$chisq, df = length(groups) - 1)
  overall_logrank <- tibble(
    Metric = "Overall Log-Rank Test p-value",
    Value = p_val_overall
  )
  
  # 3. Pairwise log-rank p-values
  pairwise_res <- pairwise_survdiff(
    formula = as.formula(paste0("Surv(", time_col, ", ", event_col, ") ~ ", group_col)),
    data = surv_data,
    p.adjust.method = "BH"
  )
  
  # Convert pairwise p-values matrix to long format for export
  pairwise_pvals <- as.data.frame(pairwise_res$p.value) %>%
    tibble::rownames_to_column(var = "Group1") %>%
    pivot_longer(-Group1, names_to = "Group2", values_to = "Adjusted_p_value") %>%
    filter(!is.na(Adjusted_p_value))
  
  # 4. Cox model for hazard ratios (optional)
  cox_fit <- coxph(as.formula(paste0("Surv(", time_col, ", ", event_col, ") ~ ", group_col)), data = surv_data)
  cox_sum <- summary(cox_fit)
  
  hr_df <- data.frame(
    Group = rownames(cox_sum$conf.int),
    HR = round(cox_sum$conf.int[, "exp(coef)"], 3),
    CI_Lower = round(cox_sum$conf.int[, "lower .95"], 3),
    CI_Upper = round(cox_sum$conf.int[, "upper .95"], 3),
    p_value = signif(cox_sum$coefficients[, "Pr(>|z|)"], 3),
    row.names = NULL
  )
  
  # Write to Excel
  wb <- createWorkbook()
  
  addWorksheet(wb, "Group_Summary")
  writeData(wb, "Group_Summary", group_summary)
  setColWidths(wb, "Group_Summary", cols = 1:ncol(group_summary), widths = 20)
  
  addWorksheet(wb, "Overall_Stats")
  writeData(wb, "Overall_Stats", overall_logrank)
  setColWidths(wb, "Overall_Stats", cols = 1:2, widths = 30)
  
  addWorksheet(wb, "Pairwise_pvalues")
  writeData(wb, "Pairwise_pvalues", pairwise_pvals)
  setColWidths(wb, "Pairwise_pvalues", cols = 1:ncol(pairwise_pvals), widths = 20)
  
  addWorksheet(wb, "Cox_HRs")
  writeData(wb, "Cox_HRs", hr_df)
  setColWidths(wb, "Cox_HRs", cols = 1:ncol(hr_df), widths = 20)
  
  saveWorkbook(wb, file_path, overwrite = TRUE)
}

export_combined_km_stats(surv_data, time_col = "new_death", event_col = "status_bin_tumor", group_col = "group", file_path = "combined_km_report.xlsx")

ggsurvplot(
  fit,
  data = surv_data,
  risk.table = TRUE,
  xscale = 'd_y',
  pval = TRUE,
  pval.coord = c(0.5, 0.2),
  conf.int = TRUE,
  legend.title = "Risk Group",
  legend.labs = c("No Signature", "Basal Signature", "Luminal Signature", "Both Signatures"),
  xlab = "Years",
  ylab = "Overall Survival",
  title = "Kaplan-Meier survival curves by tumor signature",
  break.time.by = 365,
  xlim = c(0,1825)
)