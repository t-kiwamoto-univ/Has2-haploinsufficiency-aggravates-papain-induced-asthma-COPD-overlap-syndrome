# ==========================================
# Spatial LISA Co-detection Analysis (Publication Version)
# Outputs: Descriptive Bar/Strip plots avoiding pseudo-inferential statistics
# Formats: CSV, PDF, PNG
# ==========================================
import os
from spatial_inputs import expression_source, required_genes, require_sections, sample_column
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

require_sections(adata.obs[SAMPLE_COL], samples)
features = required_genes(expression_source(adata).var_names, [BASE_GENE, *PARTNER_GENES])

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
    # Assign biological group based on sample ID (Labels formatted for plotting)
    if "WC" in smp: group = "WT-PBS"
    elif "WP" in smp: group = "WT-Papain"
    elif "HP" in smp: group = "$Has2^{+/-}$-Papain"  # Applied italics and math format
    else: group = "Other"
        
    adata_smp = adata[adata.obs[SAMPLE_COL] == smp].copy()
    
    # Calculate base gene mask (e.g., Has2)
    has2_mask = calculate_lisa_mask(adata_smp, features[BASE_GENE])
    total_has2_hh = has2_mask.sum()
    
    for partner in PARTNER_GENES:
        if total_has2_hh:
            partner_mask = calculate_lisa_mask(adata_smp, features[partner])
            overlap = int((has2_mask & partner_mask).sum())
            ratio = overlap / total_has2_hh * 100
        else:
            overlap, ratio = 0, np.nan
        results_list.append(dict(Sample=smp, Group=group, Partner=f"${partner}$",
                                 Co_loc_Ratio=ratio, n_section=adata_smp.n_obs,
                                 n_region=int(total_has2_hh), n_overlap=overlap,
                                 status="observed" if total_has2_hh else "not_estimable",
                                 reason="" if total_has2_hh else "no_Has2_high_high_observations"))

df_results = pd.DataFrame(results_list)

# Export raw data for descriptive transparency (Satisfies reviewer requests for raw data)
csv_path = os.path.join(output_dir, f"{BASE_GENE}_Codetection_Stats.csv").replace("\\", "/")
df_results.to_csv(csv_path, index=False, na_rep="NA")
print(f"\n-> Descriptive statistics saved to: {csv_path}")

# ==========================================
# 4. Visualization (Strictly avoiding pseudoreplication)
# ==========================================
fig, ax = plt.subplots(figsize=(14, 7))

# Define colors for the formatted group names
palette = {"WT-PBS": "#8ca252", "WT-Papain": "#808aab", "$Has2^{+/-}$-Papain": "#d68272"}

# VALIDITY MEASURE: errorbar=None prevents drawing statistical confidence intervals on n=2 data.
# This proactively prevents reviewers from assuming invalid inferential statistics were applied.
observed = df_results[df_results["status"].eq("observed")]
# A group mean requires both sections. A valid section may still contribute a point.
both_sections = df_results.groupby(["Partner", "Group"])["Co_loc_Ratio"].transform("count").eq(2)
order = [f"${gene}$" for gene in PARTNER_GENES]
style = dict(x="Partner", y="Co_loc_Ratio", hue="Group", order=order,
             hue_order=list(palette), palette=palette, ax=ax)
if both_sections.any():
    sns.barplot(data=df_results[both_sections], errorbar=None, alpha=0.9, **style)
if not observed.empty:
    sns.stripplot(data=observed, dodge=True, edgecolor="black", linewidth=1.2,
                  size=6, alpha=0.8, **style)
if len(observed) < len(df_results):
    missing = ", ".join(df_results.loc[df_results["status"] != "observed", "Sample"].unique())
    ax.text(0.01, 0.98, f"Not estimable (empty Has2 region): {missing}",
            ha="left", va="top", transform=ax.transAxes)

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
