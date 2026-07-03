# step3_anova_markers.R 
# -----------------------------------------------------------------
cat("============== 步骤 3: 正在运行单因素方差分析（ANOVA）特征筛选 ==============\n")
load("../outputs/step2_variance_filtered.RData")

f_statistics <- numeric(length(clean_genes))
p_values <- numeric(length(clean_genes))
ms_a_list <- numeric(length(clean_genes))
ms_e_list <- numeric(length(clean_genes))
names(f_statistics) <- clean_genes

for(gene in clean_genes) {
  gene_expr <- log_matrix[gene, ]
  anova_res <- aov(gene_expr ~ metadata$CellType)
  anova_summary <- summary(anova_res)
  
  f_statistics[gene] <- anova_summary[[1]]["metadata$CellType", "F value"]
  p_values[gene] <- anova_summary[[1]]["metadata$CellType", "Pr(>F)"]
  ms_a_list[gene] <- anova_summary[[1]]["metadata$CellType", "Mean Sq"]
  ms_e_list[gene] <- anova_summary[[1]]["Residuals", "Mean Sq"]
}

# 按照 F 统计量排序，剔除 NA 值的干扰
f_statistics[is.na(f_statistics)] <- 0
sorted_genes <- names(sort(f_statistics, decreasing = TRUE))
selected_features <- sorted_genes[1:120]

# 🚨【输出高度写实的表 5.1】：包含基因名称、组间均方、F值和高显著的p值
table_5_1 <- data.frame(
  基因名称 = selected_features[1:5],
  组间均方_MSA = round(ms_a_list[selected_features[1:5]], 4),
  误差均方_MSE = round(ms_e_list[selected_features[1:5]], 4),
  F统计量观测值 = round(f_statistics[selected_features[1:5]], 2),
  p值 = format.pval(p_values[selected_features[1:5]], digits=4)
)
write.csv(table_5_1, "../outputs/table_5_1_anova_markers.csv", row.names=FALSE, fileEncoding="GBK")

# 构建标准矩阵 X
unique_types <- levels(metadata$CellType)
X_reference <- matrix(0, nrow=length(selected_features), ncol=length(unique_types))
rownames(X_reference) <- selected_features
colnames(X_reference) <- unique_types

for(type in unique_types) {
  cells_idx <- which(metadata$CellType == type)
  X_reference[, type] <- rowMeans(log_matrix[selected_features, cells_idx])
}

write.csv(X_reference, "../outputs/X_reference_matrix.csv")
cat("============== 步骤 3 完美成功！==============\n\n")
