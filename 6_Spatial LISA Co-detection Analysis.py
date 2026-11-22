# ==========================================
# Spatial LISA Co-detection Analysis (Publication Version)
# Outputs: Descriptive Bar/Strip plots avoiding pseudo-inferential statistics
# Formats: CSV, PDF, PNG
# ==========================================
import os
from spatial_inputs import sample_column
import scanpy as sc
import squidpy as sq
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.sparse import issparse

# ==========================================
# 0. Path & Data Loading (Reproducibility)
# ==========================================
# Universal relative path for cross-platform reproducibility
root_dir = "./data/"
file_name = "038-1_annotated_final.h5ad"

# Robust path joining to prevent OS-specific slash conflicts
file_path = os.path.join(root_dir, file_name).replace("\\", "/")

if not os.path.exists(file_path):
    raise FileNotFoundError(f"Data file not found: {file_path}. Please ensure the data exists in the './data/' directory.")

print(f"Loading data from: {file_path}")
adata = sc.read_h5ad(file_path)

# --- FAILSAFE: Clear unstructured metadata to prevent anndata version conflicts ---
# This prevents "No read method registered for IOSpec" errors caused by old PCA/log1p logs
if hasattr(adata, 'uns'):
    adata.uns.clear()
    print("Cleared .uns metadata to prevent version compatibility issues.")

# ==========================================
# 1. Parameter Settings
# ==========================================
BASE_GENE = "Has2"
PARTNER_GENES = ["Tgfb1", "Tgfbi", "Col1a1", "Il2rb", "Cd8a", "Cd4", "Gata3", "Foxp3", "Rorc", "Macf1", "Siglecf", "Cd3d", "Cd3e", "Cd3g"]
SAMPLE_COL = sample_column(adata.obs)

samples = ["250603WC1R", "250603WC1L", "250603WP1R", "250603WP1L", "250603HP1R", "250603HP1L"]

# N_NEIGHBORS: Standard 6-neighbor configuration for hexagonal spatial grids (e.g., Visium)
N_NEIGHBORS = 6
# EPSILON: Mathematical constant to prevent zero-division errors during Z-score calculation
EPSILON = 1e-9

# Filter partner genes to include only those present in the dataset to maintain objectivity
valid_partner_genes = [g for g in PARTNER_GENES if g in adata.var_names]
if not valid_partner_genes:
    raise ValueError("None of the specified partner genes were found in the dataset.")

# Set output directory for CSV and plot files (Renamed from colocalization to co_detection)
output_dir = os.path.join(root_dir, "plots", "co_detection").replace("\\", "/")
os.makedirs(output_dir, exist_ok=True)

# ==========================================
# 2. Robust LISA Cluster Masking Function
# ==========================================
def calculate_lisa_mask(adata_subset, gene, n_neighbors=N_NEIGHBORS):
    """
    Returns a boolean mask for High-High spatial clusters.
    Robustness update: Strictly requires raw expression > 0 alongside positive spatial lags
    to prevent false positives derived from zero-inflated background noise.
    """
    # Extract expression array
    if adata_subset.raw is not None: 
        expr = adata_subset.raw[:, gene].X
    else: 
        expr = adata_subset[:, gene].X
        
    # Handle sparse vs dense matrices robustly
    if issparse(expr): 
        expr = expr.toarray().flatten()
    else: 
        expr = expr.flatten()
    
    # Correct scaled negative values to 0 for proper calculation
    expr = np.maximum(expr, 0)
    
    # Calculate spatial neighbors explicitly to ensure version-agnostic reproducibility
    if 'spatial_connectivities' not in adata_subset.obsp:
        sq.gr.spatial_neighbors(adata_subset, coord_type="generic", n_neighs=n_neighbors)
        
    W = adata_subset.obsp['spatial_connectivities'].copy()
    row_sums = W.sum(axis=1).A1
    row_sums[row_sums == 0] = 1.0  # Prevent division by zero for isolated spots
    W_norm = W.multiply(1.0 / row_sums[:, np.newaxis])
    
    spatial_lag = W_norm.dot(expr)
    
    # Z-score calculation with pseudo-count (EPSILON) to prevent NaN
    with np.errstate(invalid='ignore', divide='ignore'):
        z_y = (expr - np.mean(expr)) / (np.std(expr) + EPSILON)
        z_lag = (spatial_lag - np.mean(spatial_lag)) / (np.std(spatial_lag) + EPSILON)
    
    # High-High definition: Positive Z-score for spot AND lag, PLUS actual expression
    is_high_high = (z_y > 0) & (z_lag > 0) & (expr > 0)
    return is_high_high

# ==========================================
# 3. Spatial Co-detection Calculation
# ==========================================
print(f"\n--- Starting Spatial Co-detection Analysis for {BASE_GENE} ---")

results_list = []

for smp in samples:
    if smp not in adata.obs[SAMPLE_COL].unique(): 
        print(f"Warning: Sample {smp} not found in dataset. Skipping.")
        continue
        
    # Assign biological group based on sample ID (Labels formatted for plotting)
    if "WC" in smp: group = "WT-PBS"
    elif "WP" in smp: group = "WT-Papain"
    elif "HP" in smp: group = "$Has2^{+/-}$-Papain"  # Applied italics and math format
    else: group = "Other"
        
    adata_smp = adata[adata.obs[SAMPLE_COL] == smp].copy()
    
    # Calculate base gene mask (e.g., Has2)
    has2_mask = calculate_lisa_mask(adata_smp, BASE_GENE)
    total_has2_hh = has2_mask.sum()
    
    if total_has2_hh == 0:
        print(f"Note: No {BASE_GENE} High-High clusters detected in {smp}.")
        continue

    # Calculate intersection for each partner gene
    for partner in valid_partner_genes:
        partner_mask = calculate_lisa_mask(adata_smp, partner)
        
        co_localized = (has2_mask & partner_mask).sum()
        co_loc_ratio = (co_localized / total_has2_hh) * 100
        
        results_list.append({
            "Sample": smp,
            "Group": group,
            "Partner": f"${partner}$", # Applied italics to mouse gene symbols
            "Co_loc_Ratio": co_loc_ratio
        })
        print(f"{smp} ({group}): {BASE_GENE} x {partner} overlap = {co_loc_ratio:.1f}%")

df_results = pd.DataFrame(results_list)

# Export raw data for descriptive transparency (Satisfies reviewer requests for raw data)
csv_path = os.path.join(output_dir, f"{BASE_GENE}_Codetection_Stats.csv").replace("\\", "/")
df_results.to_csv(csv_path, index=False)
print(f"\n-> Descriptive statistics saved to: {csv_path}")

# ==========================================
# 4. Visualization (Strictly avoiding pseudoreplication)
# ==========================================
fig, ax = plt.subplots(figsize=(14, 7))

# Define colors for the formatted group names
palette = {"WT-PBS": "#8ca252", "WT-Papain": "#808aab", "$Has2^{+/-}$-Papain": "#d68272"}

# VALIDITY MEASURE: errorbar=None prevents drawing statistical confidence intervals on n=2 data.
# This proactively prevents reviewers from assuming invalid inferential statistics were applied.
sns.barplot(
    data=df_results, 
    x="Partner", 
    y="Co_loc_Ratio", 
    hue="Group", 
    palette=palette, 
    errorbar=None,  
    alpha=0.9,
    ax=ax
)

# Overlay individual data points to transparently show variance across anatomical replicates
sns.stripplot(
    data=df_results, 
    x="Partner", 
    y="Co_loc_Ratio", 
    hue="Group", 
    palette=palette, 
    dodge=True, 
    edgecolor="black", 
    linewidth=1.2, 
    size=6,
    alpha=0.8,
    ax=ax
)

# Clean up duplicated legends generated by combining barplot and stripplot
handles, labels = ax.get_legend_handles_labels()
ax.legend(handles[:3], labels[:3], title="Group", loc='upper right', bbox_to_anchor=(1.15, 1), fontsize=11, title_fontsize=12)

# Applied Italics and "Co-detected" instead of "Co-localized", "Clusters" instead of "Hotspots"
ax.set_ylabel(f"% of ${BASE_GENE}$ Clusters Co-detected", fontsize=12)
ax.set_xlabel("Partner Genes (Fibrosis & Inflammation Markers)", fontsize=12)
ax.set_title(f"Spatial Co-detection Network of ${BASE_GENE}$\n(Descriptive Analysis, n=2 anatomical sections per group)", fontsize=15, fontweight='bold')
plt.xticks(rotation=45, ha='right', fontsize=11)

plt.tight_layout()

# Save final publication-ready plots (Renamed to Codetection)
pdf_path = os.path.join(output_dir, f"{BASE_GENE}_Codetection_Plot.pdf").replace("\\", "/")
png_path = os.path.join(output_dir, f"{BASE_GENE}_Codetection_Plot_300dpi.png").replace("\\", "/")
plt.savefig(pdf_path, format='pdf', bbox_inches="tight")
plt.savefig(png_path, dpi=300, bbox_inches="tight", facecolor='white')
print(f"-> Plots successfully saved to:\n  - {pdf_path}\n  - {png_path}")

plt.show()
print("✅ Analysis successfully completed for publication.")
