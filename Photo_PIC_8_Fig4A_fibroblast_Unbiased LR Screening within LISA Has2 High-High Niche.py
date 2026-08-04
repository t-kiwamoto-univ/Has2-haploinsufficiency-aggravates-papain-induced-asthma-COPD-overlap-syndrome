# ==========================================
# Data-Driven Niche-Specific Signal Discovery (Robust n=2 Version)
# Target: alveolar adventitial fibroblast
# Method: Unbiased LR Screening within LISA Has2 High-High Niche
# Objective: Rank candidate Ligands/Receptors without Pseudoreplication P-values
# ==========================================
import os
import scanpy as sc
import squidpy as sq
import numpy as np
import pandas as pd
import scipy.sparse as sp
import matplotlib.pyplot as plt
import seaborn as sns
import urllib.request
import json

# ==========================================
# 1. Path setup and data loading (Universal paths)
# ==========================================
# Generalizing local path to a relative path for universal execution
root_dir = "./data/DataDriven_Niche_Signals"
os.makedirs(root_dir, exist_ok=True)

# Using replace to prevent OS-specific slash conflicts (Windows \ vs Linux /)
data_path = "./data/038-1_annotated_final.h5ad" 
if 'adata' not in locals():
    print(f"Loading data from: {data_path}")
    adata = sc.read_h5ad(data_path)

# ==========================================
# 2. Configuration & Hyperparameters
# ==========================================
LISA_GENE = 'Has2'
CELL_TYPE_COL = 'cell_type_individual'
SAMPLE_COL = 'sample'
GROUPS = ['WP', 'HP']

# Target cell type within the niche (Set to alveolar adventitial fibroblast)
TARGET_CELL_TYPE = "alveolar adventitial fibroblast"

# Mathematical constants for robust calculations (preventing magic numbers)
EPSILON_Z = 1e-9          # Prevents zero-division in Z-score calculation
EPSILON_LOG2FC = 1e-3     # Prevents infinite values in Log2 Fold Change calculation
MIN_EXPR_THRESHOLD = 0.05 # Filters out low-expression background noise/artifacts
N_NEIGHBORS = 6           # Standard 6-neighbor configuration for hexagonal spatial grids

# ==========================================
# 3. Fetch Ligand & Receptor Database from OmniPath
# ==========================================
print("\n--- Fetching Ligand & Receptor Database from OmniPath ---")
try:
    url = "[https://omnipathdb.org/interactions?datasets=ligrecextra&genesymbols=1&format=json](https://omnipathdb.org/interactions?datasets=ligrecextra&genesymbols=1&format=json)"
    req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
    with urllib.request.urlopen(req) as response:
        data = json.loads(response.read().decode())
    
    lr_genes = set()
    for item in data:
        # Convert to mouse gene symbols (Capitalized first letter)
        lr_genes.add(item['source_genesymbol'].capitalize())
        lr_genes.add(item['target_genesymbol'].capitalize())
    print(f"✅ Loaded {len(lr_genes)} unique LR genes from OmniPath.")
except Exception as e:
    print(f"⚠️ Warning: Failed to fetch online DB ({e}). Using adata var_names fallback.")
    lr_genes = set([g.capitalize() for g in adata.var_names])

# ==========================================
# 4. Robust LISA Mask Function
# ==========================================
def calculate_lisa_mask(adata_subset, gene, n_neighbors=N_NEIGHBORS):
    """Calculates High-High spatial hotspots using LISA."""
    if adata_subset.raw is not None:
        raw_vars = adata_subset.raw.var_names
        matches = [g for g in raw_vars if g.upper() == gene.upper()]
        if not matches: return np.zeros(adata_subset.n_obs, dtype=bool)
        expr = adata_subset.raw[:, matches[0]].X
    else:
        matches = [g for g in adata_subset.var_names if g.upper() == gene.upper()]
        if not matches: return np.zeros(adata_subset.n_obs, dtype=bool)
        expr = adata_subset[:, matches[0]].X
        
    if sp.issparse(expr): expr = expr.toarray().flatten()
    else: expr = expr.flatten()
    
    expr = np.maximum(expr, 0)
    
    # Explicitly defining n_neighs ensures reproducibility across Squidpy versions
    if 'spatial_connectivities' not in adata_subset.obsp:
        sq.gr.spatial_neighbors(adata_subset, coord_type="generic", n_neighs=n_neighbors)
        
    W = adata_subset.obsp['spatial_connectivities'].copy()
    row_sums = W.sum(axis=1).A1
    row_sums[row_sums == 0] = 1.0 
    W_norm = W.multiply(1.0 / row_sums[:, np.newaxis])
    
    spatial_lag = W_norm.dot(expr)
    with np.errstate(invalid='ignore', divide='ignore'):
        z_y = (expr - np.mean(expr)) / (np.std(expr) + EPSILON_Z)
        z_lag = (spatial_lag - np.mean(spatial_lag)) / (np.std(spatial_lag) + EPSILON_Z)
    
    return (z_y > 0) & (z_lag > 0) & (expr > 0)

# ==========================================
# 5. Calculate Mean Expression of Target Cells in Niche per Sample
# ==========================================
adata_sub = adata[adata.obs['Group'].isin(GROUPS)].copy()
valid_samples = adata_sub.obs[SAMPLE_COL].unique()

# Identify target LR genes present in the dataset
all_vars = adata_sub.raw.var_names if adata_sub.raw is not None else adata_sub.var_names
target_lr_in_data = [g for g in all_vars if g in lr_genes or g.capitalize() in lr_genes]

print(f"\n--- Screening {len(target_lr_in_data)} LR Genes in '{TARGET_CELL_TYPE}' within {LISA_GENE} Niche ---")

sample_expr_dict = {}

for smp in valid_samples:
    adata_smp = adata_sub[adata_sub.obs[SAMPLE_COL] == smp].copy()
    group_name = "WP" if "WP" in smp else "HP" if "HP" in smp else "Other"
    
    # 1. Has2 High-High Niche Mask
    hh_mask = calculate_lisa_mask(adata_smp, LISA_GENE)
    
    # 2. Target cell type within the niche
    target_cell_mask = (adata_smp.obs[CELL_TYPE_COL] == TARGET_CELL_TYPE).values
    final_mask = hh_mask & target_cell_mask
    
    n_cells = final_mask.sum()
    print(f"[{smp}] ({group_name}): Found {n_cells} {TARGET_CELL_TYPE} cells in {LISA_GENE} HH niche.")
    
    if n_cells == 0:
        sample_expr_dict[smp] = pd.Series(0.0, index=target_lr_in_data)
        continue
        
    # Extract mean expression
    sub_target = adata_smp[final_mask]
    expr_matrix = sub_target.raw[:, target_lr_in_data].X if sub_target.raw is not None else sub_target[:, target_lr_in_data].X
    
    if sp.issparse(expr_matrix):
        mean_expr = np.array(expr_matrix.mean(axis=0)).flatten()
    else:
        mean_expr = expr_matrix.mean(axis=0)
        
    sample_expr_dict[smp] = pd.Series(mean_expr, index=target_lr_in_data)

df_summary = pd.DataFrame(sample_expr_dict)

# ==========================================
# 6. Rank Top 10 by Replicate Consistency & Fold Change
# ==========================================
wp_cols = [c for c in df_summary.columns if 'WP' in c]
hp_cols = [c for c in df_summary.columns if 'HP' in c]

df_summary['HP_Mean'] = df_summary[hp_cols].mean(axis=1)
df_summary['WP_Mean'] = df_summary[wp_cols].mean(axis=1)

# Filter out low expression background noise
df_filtered = df_summary[df_summary['HP_Mean'] > MIN_EXPR_THRESHOLD].copy()

# Calculate Log2 Fold Change utilizing epsilon to prevent infinite values
df_filtered['Log2_FC'] = np.log2((df_filtered['HP_Mean'] + EPSILON_LOG2FC) / (df_filtered['WP_Mean'] + EPSILON_LOG2FC))

# Replicate Consistency Check: HP minimum must be strictly greater than WP maximum
df_filtered['HP_Min'] = df_filtered[hp_cols].min(axis=1)
df_filtered['WP_Max'] = df_filtered[wp_cols].max(axis=1)
df_filtered['Consistent_Up'] = df_filtered['HP_Min'] > df_filtered['WP_Max']

# Sort primarily by consistency, then by effect size (Log2FC)
df_top10 = df_filtered.sort_values(by=['Consistent_Up', 'Log2_FC'], ascending=[False, False]).head(10)

# Save results to CSV
csv_filename = f"Top10_LR_Signals_{TARGET_CELL_TYPE.replace(' ', '_')}.csv"
csv_path = os.path.join(root_dir, csv_filename).replace("\\", "/")
df_top10.to_csv(csv_path, encoding='utf-8-sig')
print(f"\n📁 Top 10 candidates saved to: {csv_path}")

# ==========================================
# 7. Visualization: Individual Dot Plots for Top 10 Molecules (n=2)
# ==========================================
plot_genes = df_top10.index.tolist()

# Restructure data for plotting
plot_data = []
for g in plot_genes:
    for smp in valid_samples:
        grp = "WP" if "WP" in smp else "HP"
        plot_data.append({
            'Gene': g,
            'Sample': smp,
            'Group': grp,
            'Expression': df_summary.loc[g, smp]
        })
df_plot = pd.DataFrame(plot_data)
df_plot['Group'] = pd.Categorical(df_plot['Group'], categories=["WP", "HP"], ordered=True)

fig, axes = plt.subplots(2, 5, figsize=(18, 8), sharey=False)
axes = axes.flatten()
fig.suptitle(f'Top 10 Upregulated LR Signals in {TARGET_CELL_TYPE}\n({LISA_GENE} High-High Niche)', fontsize=16, fontweight='bold', y=1.02)

palette = {"WP": "#1f77b4", "HP": "#d62728"}

for i, g in enumerate(plot_genes):
    ax = axes[i]
    sub = df_plot[df_plot['Gene'] == g]
    
    # Bar plot without error bars (to prevent pseudoreplication interpretation)
    sns.barplot(
        data=sub, x='Group', y='Expression',
        color='whitesmoke', edgecolor='black', linewidth=1.2,
        errorbar=None, ax=ax, zorder=1
    )
    
    # Overlay actual data points (n=2 per group)
    sns.stripplot(
        data=sub, x='Group', y='Expression',
        hue='Group', palette=palette, size=8, jitter=0.1,
        edgecolor='black', linewidth=1, ax=ax, zorder=2, legend=False
    )
    
    ax.set_title(g, fontsize=12, fontweight='bold')
    ax.set_xlabel('')
    ax.set_ylabel('Mean Expression' if i % 5 == 0 else '')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

plt.tight_layout()

png_filename = f"Top10_LR_Plot_{TARGET_CELL_TYPE.replace(' ', '_')}.png"
pdf_filename = f"Top10_LR_Plot_{TARGET_CELL_TYPE.replace(' ', '_')}.pdf"
png_path = os.path.join(root_dir, png_filename).replace("\\", "/")
pdf_path = os.path.join(root_dir, pdf_filename).replace("\\", "/")

plt.savefig(png_path, dpi=300, bbox_inches="tight", facecolor='white')
plt.savefig(pdf_path, format='pdf', bbox_inches="tight")
print(f"📁 Plots saved to: {png_path}")

plt.show()