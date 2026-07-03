import scanpy as sc
import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.formula.api import mixedlm
from scipy import stats
import matplotlib.pyplot as plt
import seaborn as sns
import warnings

warnings.filterwarnings("ignore")

plt.rcParams['font.sans-serif'] = ['SimHei']
plt.rcParams['axes.unicode_minus'] = False
#1.加载数据 + 添加批次
adata = sc.datasets.paul15()
batch_labels = []
for i in range(adata.n_obs):
    if i < 910:
        batch_labels.append("batch1")
    elif i < 1820:
        batch_labels.append("batch2")
    else:
        batch_labels.append("batch3")
adata.obs["batch"] = batch_labels
adata.obs['pseudotime'] = np.nan

#2. 质控过滤
sc.pp.filter_genes(adata, min_cells=3)
sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_cells(adata, max_genes=5000)

#3. 方差稳定化
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
adata.raw = adata.copy()

sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)
adata = adata[:, adata.var.highly_variable]
sc.pp.scale(adata, max_value=10)

#4. ComBat 批次校正
sc.pp.combat(adata, key='batch', inplace=True)
print("ComBat 批次校正完成")
# 稀疏矩阵转普通数组，构建表达表格
expr_df = pd.DataFrame(
    adata.X,
    index=adata.obs_names,    # 行索引：细胞ID
    columns=adata.var_names    # 列索引：基因名称
)
print("校正后表达矩阵表格预览：")
print(expr_df.iloc[:5, :5])
#5. PCA + 聚类 + PAGA
sc.tl.pca(adata, svd_solver='arpack')
sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30)
sc.tl.leiden(adata, resolution=0.4, key_added='leiden')

sc.tl.paga(adata, groups='leiden')
sc.pl.paga(adata, plot=False)
sc.tl.umap(adata, init_pos='paga')

#6. 伪时间计算(DPT)
sc.tl.diffmap(adata)
adata.uns['iroot'] = 0
sc.tl.dpt(adata)
adata.obs['pseudotime'] = adata.obs['dpt_pseudotime']

pseudo = adata.obs['pseudotime']
pseudo_norm = (pseudo - pseudo.min()) / (pseudo.max() - pseudo.min())
adata.obs['pseudotime'] = pseudo_norm

sc.pl.umap(adata, color=['pseudotime', 'batch', 'leiden'], save="_pseudotime_umap.pdf")

#7. 方差分解（REML)
gene_select = adata.var_names[:30]
expr_mat = pd.DataFrame(adata.X[:, :30].copy())
expr_mat.columns = [f"gene_{i}" for i in range(expr_mat.shape[1])]

df_var = pd.DataFrame()
df_var['pseudotime'] = adata.obs['pseudotime'].values
df_var['batch'] = adata.obs['batch'].astype('category').values
df_var['cell_id'] = adata.obs.index
df_var = pd.concat([df_var, expr_mat], axis=1)

def var_decomp(gene_name, df):
    formula = f"{gene_name} ~ C(batch) + pseudotime"
    mod = mixedlm(formula, df, groups=df['cell_id'], re_formula="1")
    res = mod.fit(reml=True, disp=0)
    var_cell = res.cov_re.iloc[0, 0]
    var_res = res.scale
    pred = res.predict(df)
    var_fixed = np.var(pred)
    var_pseudo = np.var(res.params['pseudotime'] * df['pseudotime'])
    var_batch = var_fixed - var_pseudo
    all_var = var_pseudo + var_batch + var_cell + var_res

    return {
        "gene": gene_name,
        "pseudo_ratio": var_pseudo / all_var,
        "batch_ratio": var_batch / all_var,
        "cell_ratio": var_cell / all_var,
        "err_ratio": var_res / all_var
    }

var_result = [var_decomp(g, df_var) for g in expr_mat.columns]
var_df = pd.DataFrame(var_result)
print("\n 方差分解结果（均值）：")
print(var_df[['pseudo_ratio', 'batch_ratio', 'cell_ratio', 'err_ratio']].mean())

var_df.to_csv("gene_variance_decomp.csv", index=False)

#8. 伪时间 ANOVA
def pseudo_anova(gene_name, df):
    groups = pd.qcut(df['pseudotime'], 5, labels=False)
    f_stat, p_val = stats.f_oneway(*[df[gene_name][groups == i] for i in range(5)])
    return {"gene": gene_name, "F": f_stat, "pvalue": p_val}

anova_res = [pseudo_anova(g, df_var) for g in expr_mat.columns]
anova_df = pd.DataFrame(anova_res)

from statsmodels.stats.multitest import multipletests

_, anova_df['padj'], _, _ = multipletests(anova_df['pvalue'], method='fdr_bh')
sig_gene = anova_df[anova_df['padj'] < 0.05]['gene'].tolist()
print(f"\n 显著分化基因数：{len(sig_gene)}")
anova_df.to_csv("pseudotime_ANOVA_result.csv", index=False)

#9. 绘图
fig, axes = plt.subplots(2, 2, figsize=(16, 12))
mean_ratio = var_df[['pseudo_ratio', 'batch_ratio', 'cell_ratio', 'err_ratio']].mean()
axes[0, 0].bar(["伪时间", "批次", "细胞随机", "残差"], mean_ratio.values,
               color=['#e74c3c', '#3498db', '#2ecc71', '#95a5a6'])
axes[0, 0].set_title('变异来源占比')

if len(sig_gene) > 0:
    top3 = sig_gene[:3]
    for g in top3:
        idx = np.argsort(df_var['pseudotime'])
        axes[0, 1].plot(df_var['pseudotime'].iloc[idx], df_var[g].iloc[idx], label=g)
    axes[0, 1].legend()
    axes[0, 1].set_title('分化基因表达趋势')

axes[1, 0].hist(anova_df['padj'], bins=20, color='orange', alpha=0.7)
axes[1, 0].axvline(0.05, c='red', linestyle='--')
axes[1, 0].set_title('ANOVA 校正P值')

sns.scatterplot(x=var_df['pseudo_ratio'], y=var_df['batch_ratio'], ax=axes[1, 1])
axes[1, 1].set_title('生物学 vs 技术变异')

plt.tight_layout()
plt.savefig("all_result.png", dpi=300)
plt.show()