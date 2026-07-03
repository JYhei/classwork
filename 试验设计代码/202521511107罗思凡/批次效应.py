import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.decomposition import PCA

# =====================================================================
# 1. 高维组学数据模拟 (含生物学信号与强批次技术噪声)
# =====================================================================
np.random.seed(42)
n_features = 1000  # 特征数 (如基因数)
n_samples = 40     # 样本总数

# 生物学处理组划分 (0-19为对照组 Group 0，20-39为处理组 Group 1)
groups = np.array([0]*20 + [1]*20)
# 测序批次划分 (混杂设计：确保生物学分组与批次并非100%完全重合)
batches = np.array([0]*10 + [1]*10 + [0]*10 + [1]*10)

# 生成高斯分布的基础表达矩阵
X = np.random.randn(n_samples, n_features)

# 注入真实的客观生物学信号 (前100个特征在Group 1中表达量上调)
X[groups == 1, :100] += 1.8 

# 注入位置与尺度批次效应 (Batch 1引入系统性均值漂移与方差膨胀)
X[batches == 1, :] = X[batches == 1, :] * 1.6 + 3.5

# =====================================================================
# 2. 统计校正核心算法实现 (位置-尺度参数归一化回归模型)
# =====================================================================
def parametric_batch_correct(data, batch_labels):
    corrected = np.zeros_like(data)
    global_mean = np.mean(data, axis=0)
    global_std = np.std(data, axis=0) + 1e-8
    
    for b in np.unique(batch_labels):
        b_idx = (batch_labels == b)
        b_data = data[b_idx]
        b_mean = np.mean(b_data, axis=0)
        b_std = np.std(b_data, axis=0) + 1e-8
        # 执行位置-尺度标准化变换
        corrected[b_idx] = (b_data - b_mean) / b_std * global_std + global_mean
    return corrected

X_corrected = parametric_batch_correct(X, batches)

# =====================================================================
# 3. 统计可视化与结果展示 (直接在界面中显示图5-1、图5-2、图5-3)
# =====================================================================
sns.set_theme(style="ticks")

# 【图5-1：主成分分析(PCA)空间降维对比图】
pca = PCA(n_components=2)
pca_raw = pca.fit_transform(X)
pca_cor = pca.fit_transform(X_corrected)

fig1, axes1 = plt.subplots(1, 2, figsize=(13, 5.5))
sns.scatterplot(x=pca_raw[:,0], y=pca_raw[:,1], hue=groups, style=batches, palette="Set1", s=70, ax=axes1[0])
axes1[0].set_title('PCA Profile: Before Correction\n(Technical Batch Variance Dominates)', fontsize=11, fontweight='bold')
axes1[0].set_xlabel('PC1')
axes1[0].set_ylabel('PC2')

sns.scatterplot(x=pca_cor[:,0], y=pca_cor[:,1], hue=groups, style=batches, palette="Set1", s=70, ax=axes1[1])
axes1[1].set_title('PCA Profile: After Correction\n(Biological Groups Correctly Re-clustered)', fontsize=11, fontweight='bold')
axes1[1].set_xlabel('PC1')
axes1[1].set_ylabel('PC2')
plt.tight_layout()
plt.show()  # 直接在界面中弹窗或嵌入显示图像，不保存为文件

# 【图5-2：典型分子特征在校正前后表达丰度的盒形图对比】
df_box = pd.DataFrame({
    'Value': np.concatenate([X[:, 0], X_corrected[:, 0]]),
    'Pipeline': ['Raw Data']*n_samples + ['Corrected Data']*n_samples,
    'Batch': np.concatenate([batches, batches])
})
fig2, ax2 = plt.subplots(figsize=(7.5, 5.5))
sns.boxplot(data=df_box, x='Pipeline', y='Value', hue='Batch', palette="pastel", width=0.5, ax=ax2)
sns.stripplot(data=df_box, x='Pipeline', y='Value', hue='Batch', dodge=True, alpha=0.6, palette="dark:gray", ax=ax2)
ax2.set_title('Individual Feature 0 Expression Across Batches', fontsize=12, fontweight='bold')
ax2.set_ylabel('Normalized Intensity')
plt.tight_layout()
plt.show()  # 直接在界面中弹窗或嵌入显示图像，不保存为文件

# 【图5-3：第一主成分(PC1)得分的概率密度对齐曲线】
df_dense = pd.DataFrame({
    'PC1_Score': np.concatenate([pca_raw[:, 0], pca_cor[:, 0]]),
    'Pipeline': ['Before Correction']*n_samples + ['After Correction']*n_samples,
    'Batch_Group': [f'Batch {b}' for b in np.concatenate([batches, batches])]
})
fig3, axes3 = plt.subplots(1, 2, figsize=(12, 5))
sns.kdeplot(data=df_dense[df_dense['Pipeline']=='Before Correction'], x='PC1_Score', hue='Batch_Group', fill=True, common_norm=False, palette="muted", ax=axes3[0])
axes3[0].set_title('PC1 Score Distribution: Raw', fontsize=11, fontweight='bold')

sns.kdeplot(data=df_dense[df_dense['Pipeline']=='After Correction'], x='PC1_Score', hue='Batch_Group', fill=True, common_norm=False, palette="muted", ax=axes3[1])
axes3[1].set_title('PC1 Score Distribution: Corrected', fontsize=11, fontweight='bold')
plt.tight_layout()
plt.show()  # 直接在界面中弹窗或嵌入显示图像，不保存为文件

print("Three analysis plots successfully displayed on screen.")


# 将生成的原始数据和校正后的数据导出为 CSV 文件
pd.DataFrame(X).to_csv('Raw_Data.csv', index=False)
pd.DataFrame(X_corrected).to_csv('Corrected_Data.csv', index=False)
print("数据文件已成功导出为CSV格式！")