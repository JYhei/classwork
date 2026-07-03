library(DESeq2)
library(ggplot2)
# --- 第三章：均值-方差关系散点图（过度离散统计诊断） ---
raw_counts <- read.table(
  "D:/桌面/XTU2026/试验设计-研一下/GSE183204_raw_counts_GRCh38.p13_NCBI.tsv/GSE183204_raw_counts_GRCh38.p13_NCBI.tsv",
  header = TRUE,    
  row.names = 1,      
  sep = "\t",         
  check.names = FALSE
)

# 计算每个基因在所有样本中的均值与方差
gene_means <- rowMeans(raw_counts, na.rm = TRUE)
gene_vars  <- apply(raw_counts, 1, var, na.rm = TRUE)

#数据清洗
valid_idx <- gene_means > 1 & gene_vars > 0

plot_data <- data.frame(
  Log2_Mean = log2(gene_means[valid_idx] + 1),  # +1 防止取log时出现0值
  Log2_Var  = log2(gene_vars[valid_idx] + 1)
)

#绘制散点图 + 平滑趋势线 + 泊松基准线
p <- ggplot(plot_data, aes(x = Log2_Mean, y = Log2_Var)) +
  # 半透明散点，减少重叠干扰
  geom_point(alpha = 0.15, size = 0.8, color = "#3D5A80") +
  # 局部加权回归平滑线
  geom_smooth(method = "loess", se = TRUE, color = "#EE6C4D", fill = "#EE6C4D", alpha = 0.2) +
  # 泊松分布理论基准线 (Var = Mean, 即 log2(Var) = log2(Mean)，斜率为1)
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey40", alpha = 0.7) +
  # 坐标轴与标题设置
  labs(
    title = "GSE183204数据集的均值-方差关系",
    x = expression(log[2]("基因表达均值 (Mean)")),
    y = expression(log[2]("基因表达方差 (Variance)"))
  ) +
  # 添加参考文本标注
  annotate("text", x = 10, y = 2.5, 
           label = "泊松分布期望 (Var = Mean)", 
           size = 3.5, color = "grey30", hjust = 0) +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5)
  )
print(p)
# 第4章 差异表达分析方法对比：limma-voom vs edgeR vs DESeq2
# 数据集：GSE183204（18例ALS患者 vs 12例健康对照）
# 1. 加载所需R包
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
packages <- c("tidyverse", "edgeR", "DESeq2", "limma", "patchwork", 
              "ggvenn", "pheatmap", "RColorBrewer")
for (pkg in packages) {
  if (!require(pkg, character.only = TRUE)) {
    BiocManager::install(pkg, update = FALSE)
    library(pkg, character.only = TRUE)
  }
}

# 2. 读取原始计数数据
raw_counts <- read.table(
  "D:/桌面/XTU2026/试验设计-研一下/GSE183204_raw_counts_GRCh38.p13_NCBI.tsv/GSE183204_raw_counts_GRCh38.p13_NCBI.tsv",
  header = TRUE,
  row.names = 1,
  sep = "\t",
  check.names = FALSE
)

cat("\n=== 数据加载成功 ===")
cat("\n基因数（行）: ", nrow(raw_counts))
cat("\n样本数（列）: ", ncol(raw_counts))
cat("\n样本名称: ", colnames(raw_counts), "\n")

# 查看前12个样本名称
print(colnames(raw_counts)[1:12])

# 查看后18个样本名称
print(colnames(raw_counts)[13:30])

# 3. 确认样本分组（GSE183204标准顺序：前12个对照，后18个ALS）
group <- factor(c(rep("CTRL", 12), rep("sALS", 18)), levels = c("CTRL", "sALS"))
sample_metadata <- data.frame(Sample = colnames(raw_counts), Group = group)
cat("\n样本分组确认：")
print(table(sample_metadata$Group))

# 检查是否有缺失值，若有则用0填充
raw_counts[is.na(raw_counts)] <- 0

# 4. 低表达基因过滤）
# 保留在至少3个样本中计数 > 10 的基因
keep <- rowSums(raw_counts > 10) >= 3
filtered_counts <- raw_counts[keep, ]
cat("\n过滤后保留基因数: ", nrow(filtered_counts))

# 5. 方法一：limma-voom
dge_voom <- DGEList(counts = filtered_counts, group = group)
dge_voom <- calcNormFactors(dge_voom, method = "TMM")  # edgeR的TMM标准化
# voom变换 + 权重计算
design_voom <- model.matrix(~ group)
v <- voom(dge_voom, design_voom, plot = FALSE)
# 线性模型拟合 + 经验贝叶斯收缩
fit_voom <- lmFit(v, design_voom)
fit_voom <- eBayes(fit_voom)
res_voom <- topTable(fit_voom, coef = "groupsALS", number = Inf, sort.by = "none")
res_voom <- res_voom %>%
  rownames_to_column("Gene") %>%
  mutate(Method = "limma-voom")

# 6. 方法二：edgeR（拟似然F检验 QLF）
dge_edger <- DGEList(counts = filtered_counts, group = group)
dge_edger <- calcNormFactors(dge_edger, method = "TMM")
# 设计矩阵（同limma）
design_edger <- model.matrix(~ group)
# 估计离散度（趋势 + 经验贝叶斯收缩）
dge_edger <- estimateDisp(dge_edger, design_edger, robust = TRUE)
# 拟合拟似然模型 + QLF检验
fit_edger <- glmQLFit(dge_edger, design_edger, robust = TRUE)
qlf_edger <- glmQLFTest(fit_edger, coef = "groupsALS")
res_edger <- qlf_edger$table %>%
  rownames_to_column("Gene") %>%
  mutate(logFC = logFC, PValue = PValue) %>%
  left_join(
    data.frame(Gene = rownames(dge_edger$counts), 
               padj = p.adjust(qlf_edger$table$PValue, method = "BH")),
    by = "Gene"
  ) %>%
  mutate(Method = "edgeR")

# 7. 方法三：DESeq2
# 构建 DESeq2 数据对象
dds <- DESeqDataSetFromMatrix(
  countData = filtered_counts,
  colData = sample_metadata,
  design = ~ Group
)
# 执行差异表达分析（自动包含标准化、离散度估计、Wald检验）
dds <- DESeq(dds, quiet = TRUE)
# 提取结果（对比：sALS vs CTRL）
res_deseq2 <- results(dds, contrast = c("Group", "sALS", "CTRL"), 
                      alpha = 0.05, tidy = TRUE) %>%
  dplyr::rename(Gene = row, logFC = log2FoldChange, 
                PValue = pvalue, padj = padj) %>%
  mutate(Method = "DESeq2")

# 8. 合并三种方法的结果并标记显著基因（|logFC| > 0.58, padj < 0.05）
threshold_logFC <- 0.58  # 约等于 log2(1.5)
threshold_padj <- 0.05
res_voom_sig <- res_voom %>%
  mutate(Significant = (abs(logFC) > threshold_logFC & adj.P.Val < threshold_padj))
res_edger_sig <- res_edger %>%
  mutate(Significant = (abs(logFC) > threshold_logFC & padj < threshold_padj))
res_deseq2_sig <- res_deseq2 %>%
  mutate(Significant = (abs(logFC) > threshold_logFC & padj < threshold_padj))
# 统计各方法的显著基因数量
cat("\n=== 各方法鉴定出的显著差异基因数 ===")
cat("\nlimma-voom: ", sum(res_voom_sig$Significant))
cat("\nedgeR: ", sum(res_edger_sig$Significant))
cat("\nDESeq2: ", sum(res_deseq2_sig$Significant))

# 9. 绘制对比图
# ---- 图1：三种方法显著基因的维恩图 ----
# 提取显著基因列表
gene_sets <- list(
  "limma-voom" = res_voom_sig$Gene[res_voom_sig$Significant],
  "edgeR" = res_edger_sig$Gene[res_edger_sig$Significant],
  "DESeq2" = res_deseq2_sig$Gene[res_deseq2_sig$Significant]
)

p1_venn <- ggvenn(gene_sets, 
                  fill_color = c("#2E86AB", "#A23B72", "#F18F01"),
                  stroke_size = 0.5, set_name_size = 4) +
  labs(title = "三种方法显著差异表达基因的交集",
       subtitle = paste0("阈值: |log₂FC| > 0.58, padj < 0.05"))

# ---- 图2：两两方法间 logFC 的相关性散点图 ----
# 合并 logFC 数据
logfc_merge <- res_voom_sig %>%
  select(Gene, logFC_voom = logFC) %>%
  inner_join(res_edger_sig %>% select(Gene, logFC_edger = logFC), by = "Gene") %>%
  inner_join(res_deseq2_sig %>% select(Gene, logFC_deseq2 = logFC), by = "Gene")

# 修改三个子图的坐标轴标签
p2_scatter <- ggplot(logfc_merge, aes(x = logFC_voom, y = logFC_edger)) +
  geom_point(alpha = 0.2, size = 0.8, color = "#3D5A80") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "red", alpha = 0.7) +
  labs(x = "limma-voom log2(FC)", y = "edgeR log2(FC)",   
       title = "(a) limma-voom vs edgeR") +
  theme_bw() +
  theme(panel.border = element_blank(),
        panel.grid.major = element_line(color = "grey90"),
        panel.grid.minor = element_blank()) +
  xlim(-10, 10) + ylim(-10, 10)

p3_scatter <- ggplot(logfc_merge, aes(x = logFC_voom, y = logFC_deseq2)) +
  geom_point(alpha = 0.2, size = 0.8, color = "#3D5A80") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "red", alpha = 0.7) +
  labs(x = "limma-voom log2(FC)", y = "DESeq2 log2(FC)",
       title = "(b) limma-voom vs DESeq2") +
  theme_bw() +
  theme(panel.border = element_blank(),
        panel.grid.major = element_line(color = "grey90"),
        panel.grid.minor = element_blank()) +
  xlim(-10, 10) + ylim(-10, 10)

p4_scatter <- ggplot(logfc_merge, aes(x = logFC_edger, y = logFC_deseq2)) +
  geom_point(alpha = 0.2, size = 0.8, color = "#3D5A80") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "red", alpha = 0.7) +
  labs(x = "edgeR log2(FC)", y = "DESeq2 log2(FC)",
       title = "(c) edgeR vs DESeq2") +
  theme_bw() +
  theme(panel.border = element_blank(),
        panel.grid.major = element_line(color = "grey90"),
        panel.grid.minor = element_blank()) +
  xlim(-10, 10) + ylim(-10, 10)

# 组合相关性散点图
p_scatter_combined <- (p2_scatter | p3_scatter | p4_scatter) +
  plot_annotation(title = "三种方法间效应量（log₂FC）的一致性比较") &
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# ---- 图3：三种方法的火山图 ----
plot_volcano <- function(data, method_name, logFC_cut = 0.58, p_cut = 0.05) {
  data <- data %>%
    mutate(Significant = abs(logFC) > logFC_cut & padj < p_cut,
           Regulation = case_when(
             logFC > logFC_cut & padj < p_cut ~ "Upregulated",
             logFC < -logFC_cut & padj < p_cut ~ "Downregulated",
             TRUE ~ "Not Significant"
           ))
  
  data$padj[data$padj == 0] <- min(data$padj[data$padj > 0], na.rm = TRUE)
  
  ggplot(data, aes(x = logFC, y = -log10(padj), color = Regulation)) +
    geom_point(alpha = 0.6, size = 0.8) +
    scale_color_manual(values = c("Upregulated" = "#D95F02", 
                                  "Downregulated" = "#1B9E77", 
                                  "Not Significant" = "grey80")) +
    geom_vline(xintercept = c(-logFC_cut, logFC_cut), linetype = "dashed", alpha = 0.5) +
    geom_hline(yintercept = -log10(p_cut), linetype = "dashed", alpha = 0.5) +
    labs(x = expression(log[2]("Fold Change")), 
         y = expression(-log[10]("adj. P-value")),
         title = method_name) +
    theme_bw() +
    theme(legend.position = "none")
}

p_volcano_voom <- plot_volcano(res_voom_sig, "limma-voom")
p_volcano_edger <- plot_volcano(res_edger_sig, "edgeR")
p_volcano_deseq2 <- plot_volcano(res_deseq2_sig, "DESeq2")

p_volcano_combined <- (p_volcano_voom | p_volcano_edger | p_volcano_deseq2) +
  plot_annotation(title = "三种差异表达分析方法的火山图对比") &
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# ---- 图4：三种方法 p 值分布的密度图 ----
pval_merge <- res_voom_sig %>%
  select(Gene, PValue_voom = P.Value) %>%
  inner_join(res_edger_sig %>% select(Gene, PValue_edger = PValue), by = "Gene") %>%
  inner_join(res_deseq2_sig %>% select(Gene, PValue_deseq2 = PValue), by = "Gene") %>%
  pivot_longer(-Gene, names_to = "Method", values_to = "PValue") %>%
  mutate(Method = str_remove(Method, "PValue_"))

p4_density <- ggplot(pval_merge, aes(x = PValue, fill = Method)) +
  geom_density(alpha = 0.35, color = NA) +
  scale_fill_manual(values = c("voom" = "#2E86AB", "edger" = "#A23B72", "deseq2" = "#F18F01")) +
  labs(title = "三种方法P值分布密度对比",
       x = "原始 P 值", y = "密度") +
  theme_bw() +
  theme(legend.position = "bottom")


print(p1_venn)
print(p_scatter_combined)
print(p_volcano_combined)
print(p4_density)

