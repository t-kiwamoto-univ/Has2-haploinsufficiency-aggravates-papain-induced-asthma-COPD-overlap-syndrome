# ==========================================
# Spatial Codetection Proof for Target Genes
# Map spatial RNA co-detection across the left and right lung sections from each mouse.
# Sections are ordered by group: WT-PBS, WT-papain and Has2+/−-papain (one mouse per group).
# ==========================================
import os
from spatial_inputs import sample_column
import scanpy as sc
import squidpy as sq
import numpy as np
import pandas as pd
import scipy.sparse as sp
import matplotlib.pyplot as plt

# ==========================================
# 1. Path setup and data loading
# ==========================================
# Define relative paths for cross-platform reproducibility
root_dir = "./data/"
out_dir = os.path.join(root_dir, "Spatial_Feature_Plots")
os.makedirs(out_dir, exist_ok=True)

# Specify data path
data_path = os.path.join(root_dir, "038-1_annotated_final.h5ad")

if 'adata' not in locals():
    print(f"Loading data from: {data_path}")
    adata = sc.read_h5ad(data_path)

# --- FAILSAFE: Clear unstructured metadata to prevent anndata version conflicts ---
if hasattr(adata, 'uns'):
    adata.uns.clear()
    print("Cleared .uns metadata to prevent version compatibility issues.")

# ==========================================
# 2. Parameter setup (Core genes and visuals)
# ==========================================
LISA_GENE = 'Has2'
SAMPLE_COL = sample_column(adata.obs)
DOT_SIZE = 20  # Point size for spatial scatter plots

# Select core genes based on top signals
TARGET_FEATURES = ['S100a9', 'Mmp9', 'Clec10a'] 

# [IMPORTANT] Strict sample ordering to ensure objectivity and reproducibility
TARGET_ORDER = [
    '250603WC1L', '250603WC1R',
    '250603WP1L', '250603WP1R',
    '250603HP1L', '250603HP1R'
]

# ==========================================
# 3. Define LISA Mask function (Robust calculation of spatial autocorrelation)
# ==========================================
def calculate_lisa_mask(adata_subset, gene):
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
    if 'spatial_connectivities' not in adata_subset.obsp:
        sq.gr.spatial_neighbors(adata_subset, coord_type="generic")
        
    W = adata_subset.obsp['spatial_connectivities'].copy()
    row_sums = W.sum(axis=1).A1
    row_sums[row_sums == 0] = 1.0 
    W_norm = W.multiply(1.0 / row_sums[:, np.newaxis])
    
    spatial_lag = W_norm.dot(expr)
    
    # 1e-9 added to standard deviation to prevent zero-division errors
    with np.errstate(invalid='ignore', divide='ignore'):
        z_y = (expr - np.mean(expr)) / (np.std(expr) + 1e-9)
        z_lag = (spatial_lag - np.mean(spatial_lag)) / (np.std(spatial_lag) + 1e-9)
    
    return (z_y > 0) & (z_lag > 0) & (expr > 0)

# ==========================================
# 4. Strict LISA annotation for all 6 samples
# ==========================================
print(f"--- Calculating {LISA_GENE} High-High Cluster for 6 anatomically ordered samples ---")
adata.obs[f'{LISA_GENE}_Cluster'] = 'Non-Cluster'

# Verify target samples in dataset and list in specified order
available_samples = set(adata.obs[SAMPLE_COL].unique())
valid_samples = [smp for smp in TARGET_ORDER if smp in available_samples]

if len(valid_samples) != len(TARGET_ORDER):
    missing = set(TARGET_ORDER) - set(valid_samples)
    print(f"⚠️ Warning: Missing samples in dataset: {missing}")

for smp in valid_samples:
    smp_mask = adata.obs[SAMPLE_COL] == smp
    adata_smp = adata[smp_mask].copy()
    hh_mask = calculate_lisa_mask(adata_smp, LISA_GENE)
    
    # Apply results to original adata (Changed Niche to Cluster)
    adata.obs.loc[smp_mask, f'{LISA_GENE}_Cluster'] = np.where(hh_mask, 'High-High Cluster', 'Non-Cluster')

# Convert to categorical variable for plotting
adata.obs[f'{LISA_GENE}_Cluster'] = pd.Categorical(
    adata.obs[f'{LISA_GENE}_Cluster'], 
    categories=['Non-Cluster', 'High-High Cluster'], 
    ordered=True
)

# Determine columns to plot (Cluster + core gene + target genes)
var_names = adata.raw.var_names if adata.raw is not None else adata.var_names
features_to_plot = [f'{LISA_GENE}_Cluster', LISA_GENE.capitalize()]
for g in TARGET_FEATURES:
    matches = [v for v in var_names if v.upper() == g.upper()]
    if matches:
        features_to_plot.append(matches[0])
    else:
        print(f"⚠️ Gene {g} not found in dataset. Skipping.")

# ==========================================
# 5. Multi-panel spatial plot per sample (Comprehensive mapping)
# ==========================================
print(f"--- Plotting Spatial Features: {features_to_plot} ---")

n_samples = len(valid_samples)
n_features = len(features_to_plot)

# Build canvas (Rows: 6 Samples, Columns: Genes/Cluster)
fig, axes = plt.subplots(n_samples, n_features, figsize=(4 * n_features, 4 * n_samples))
section_label = "Six lung sections from three mice (one mouse per group, left and right lungs)"
if n_samples != len(TARGET_ORDER):
    section_label = f"{n_samples} of the six planned lung sections shown"
fig.suptitle(f"Spatial RNA co-detection within the ${LISA_GENE}$-associated microenvironment\n{section_label}",
             fontsize=22, fontweight='bold', y=1.01)

for i, smp in enumerate(valid_samples):
    adata_smp = adata[adata.obs[SAMPLE_COL] == smp]
    
    # Automatically determine group name from sample ID and format with Italics
    if "WC" in smp:
        group_name = "WT-PBS"
    elif "WP" in smp:
        group_name = "WT-Papain"
    elif "HP" in smp:
        group_name = "$Has2^{+/-}$-Papain"
    else:
        group_name = "Unknown"
    
    for j, feature in enumerate(features_to_plot):
        ax = axes[i, j]
        
        # Force size application using sc.pl.embedding
        if feature == f'{LISA_GENE}_Cluster':
            palette = {'Non-Cluster': '#e0e0e0', 'High-High Cluster': '#d62728'}
            sc.pl.embedding(adata_smp, basis='spatial', color=feature, ax=ax, show=False, title='', 
                            palette=palette, size=DOT_SIZE, frameon=False, legend_loc=None)
        else:
            sc.pl.embedding(adata_smp, basis='spatial', color=feature, ax=ax, show=False, title='', 
                            cmap='Reds', size=DOT_SIZE, frameon=False, vmin=0, colorbar_loc=None)
            
        # Set titles (Top row only) with Italics
        if i == 0:
            if feature == f'{LISA_GENE}_Cluster':
                title_text = f"${LISA_GENE}$ LISA Cluster"
            else:
                title_text = f"${feature}$"
            ax.set_title(title_text, fontsize=16, fontweight='bold', pad=15)
            
        # Set row labels (Group and sample name on the leftmost column)
        if j == 0:
            ax.text(-0.15, 0.5, f"{group_name}\n({smp})", transform=ax.transAxes, 
                    fontsize=14, fontweight='bold', va='center', ha='right', rotation=90)
        
        # Note: ax.invert_yaxis() is omitted to prevent upside-down images

plt.tight_layout()

# Save plots (Renamed to remove 'Colocalization' and 'ProfibroticHub')
png_path = os.path.join(out_dir, "Spatial_Codetection_Proof_All6Samples.png")
pdf_path = os.path.join(out_dir, "Spatial_Codetection_Proof_All6Samples.pdf")
plt.savefig(png_path, dpi=300, bbox_inches="tight", facecolor='white')
plt.savefig(pdf_path, format='pdf', bbox_inches="tight")
print(f"📁 Plots successfully saved to: {png_path}")

plt.show()
