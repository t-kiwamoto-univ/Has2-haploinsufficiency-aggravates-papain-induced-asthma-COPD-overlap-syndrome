import os
import gc
from spatial_sections import coordinates_um
from spatial_inputs import read_marker_dictionary, required_genes, require_sections, sample_column
import warnings
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
from sklearn.mixture import GaussianMixture
from sklearn.neighbors import kneighbors_graph
from anndata import ImplicitModificationWarning

# =========================================================
# 1. Environment Setup & Warning Suppression
# =========================================================
# Suppress non-essential warnings for cleaner execution logs
warnings.filterwarnings("ignore", category=ImplicitModificationWarning)
warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=UserWarning, module="scanpy")

# Ensure reproducibility and record environment versions
sc.logging.print_header()

# Generalized relative directory structure
root_dir = "./data/"
sample_names = ["250603WC1R", "250603WC1L", "250603WP1R", "250603WP1L", "250603HP1R", "250603HP1L"]

sc.settings.figdir = root_dir
sc.settings.set_figure_params(dpi=300, facecolor='white', format='png')

# Global Parameters
SPOT_SIZE = 1.0
# SMOOTHING_SIGMA reflects the biological/physical distance scale (e.g., um) for local tissue neighborhood
SMOOTHING_SIGMA = 20 
RANDOM_SEED = 42

# =========================================================
# 2. Helper Functions
# =========================================================
def safe_zscore(series):
    """Calculate Z-score safely, handling cases where standard deviation is zero or NaN."""
    std = series.std()
    return pd.Series(0.0, index=series.index) if pd.isna(std) or std == 0 else (series - series.mean()) / std

def apply_spatial_smoothing_gaussian(adata, data_df, sigma=20, n_neighbors=15):
    """
    Apply spatial smoothing using a Gaussian kernel.
    Calculated independently for each sample to prevent cross-sample bleeding.
    """
    if 'spatial' not in adata.obsm:
        raise ValueError('Spatial coordinates required for marker-score smoothing')
    smoothed_df = pd.DataFrame(np.nan, index=data_df.index, columns=data_df.columns)
    sigma_sq = sigma ** 2
    
    for sample in adata.obs['sample_name'].unique():
        mask = adata.obs['sample_name'] == sample
        if mask.sum() == 0: continue
        
        coords = adata.obsm['spatial'][mask]
        sub_raw_values = data_df[mask].values
        actual_neighbors = min(n_neighbors, len(coords) - 1)
        
        if actual_neighbors <= 0:
            raise ValueError(f"{sample}: marker smoothing requires another observation in this section")
            
        knn_graph = kneighbors_graph(coords, n_neighbors=actual_neighbors, mode='distance', include_self=False)
        distances, indices, indptr = knn_graph.data, knn_graph.indices, knn_graph.indptr
        sub_smoothed_values = np.zeros_like(sub_raw_values)
        
        for i in range(len(sub_raw_values)):
            self_val = sub_raw_values[i]
            start, end = indptr[i], indptr[i+1]
            neighbor_weights = np.exp(-(distances[start:end]**2) / (2 * sigma_sq))
            total_val = self_val + np.sum(sub_raw_values[indices[start:end]] * neighbor_weights.reshape(-1, 1), axis=0)
            total_weight = 1.0 + np.sum(neighbor_weights)
            sub_smoothed_values[i] = total_val / total_weight
            
        smoothed_df.loc[mask] = sub_smoothed_values
    return smoothed_df

def extract_group_name(sample_name):
    """Extract experimental group ID from sample name."""
    if "WC" in sample_name: return "WC"
    if "WP" in sample_name: return "WP"
    if "HP" in sample_name: return "HP"
    return "Other"

def fit_gmm_on_smoothed(series, feature_name):
    """
    Fit a 2-component Gaussian Mixture Model (GMM) on 1D smoothed expression data
    to return objective, data-driven boolean positivity (True/False).
    """
    data = series.values.reshape(-1, 1)
    
    # Avoid calculation if expression is absent or variance is extremely low
    if np.std(data) < 1e-6:
        return pd.Series(False, index=series.index)
        
    gmm = GaussianMixture(n_components=2, random_state=RANDOM_SEED)
    try:
        gmm.fit(data)
        # Define the component with the higher mean as the 'Positive' cluster
        pos_idx = np.argmax(gmm.means_[:, 0])
        preds = gmm.predict(data)
        return pd.Series(preds == pos_idx, index=series.index)
    except Exception:
        # Robustness fallback for convergence failure: Use Mean + 1 Standard Deviation
        threshold = np.mean(data) + np.std(data)
        return pd.Series((series > threshold).values, index=series.index)

# =========================================================
# 3. Main Annotation Pipeline
# =========================================================
def main():
    marker_path = os.path.join(root_dir, "038-1_marker_genes.json")
    marker_genes_dict = read_marker_dictionary(marker_path)
    load_path = os.path.join(root_dir, "processed_adata_final.h5ad")
    print(f"Loading pre-processed data from {load_path}...")
    
    if not os.path.exists(load_path):
        raise FileNotFoundError(f"Processed data not found at {load_path}. Please run the preprocessing script first.")
        
    adata = sc.read_h5ad(load_path)
    coordinates_um(adata)
    
    adata.obs["sample_name"] = adata.obs[sample_column(adata.obs)]
    require_sections(adata.obs["sample_name"], sample_names)

    # ---------------------------------------------------------
    # 3-1. Marker Scoring & Spatial Smoothing
    # ---------------------------------------------------------
    print("Preprocessing (Module Scoring & Spatial Smoothing)...")
    scoring_names = adata.raw.var_names if adata.raw is not None else adata.var_names
    markers = required_genes(scoring_names, {g for genes in marker_genes_dict.values() for g in genes})
    scored_labels = []
    for cell_type, genes in marker_genes_dict.items():
        valid_genes = [markers[g] for g in genes]
        if valid_genes:
            # Note: n_bins=10 and ctrl_size=5 are optimized for the sparsity of spatial transcriptomics data
            sc.tl.score_genes(adata, gene_list=valid_genes, score_name=cell_type, 
                              random_state=RANDOM_SEED, n_bins=10, ctrl_size=5, ctrl_as_ref=False)

            scored_labels.append(cell_type)
    if not scored_labels:
        raise ValueError("No marker group has measured genes; inspect the original dictionary and feature names")
    raw_scores_df = adata.obs[scored_labels].copy()
    scores_df = apply_spatial_smoothing_gaussian(adata, raw_scores_df, sigma=SMOOTHING_SIGMA)

    # ---------------------------------------------------------
    # 3-2. Negative Selection for ILCs (Immunological Gating)
    # ---------------------------------------------------------
    # Exclude cells expressing T-cell lineage markers from being classified as Innate Lymphoid Cells
    valid_neg_genes = list(required_genes(adata.var_names, ["Cd4", "Cd3d", "Cd3g", "Cd8a"]).values())
    if "Cd8b" in adata.var_names:
        valid_neg_genes.append("Cd8b")
    if "Innate lymphoid cell" in scores_df.columns and valid_neg_genes:
        smoothed_neg_df = apply_spatial_smoothing_gaussian(adata, sc.get.obs_df(adata, keys=valid_neg_genes), sigma=SMOOTHING_SIGMA)
        is_expressing_neg = pd.concat([fit_gmm_on_smoothed(smoothed_neg_df[g], g) for g in valid_neg_genes], axis=1).any(axis=1)
        
        # Invalidate ILC scores for T-cell marker positive spots by setting them to NaN
        scores_df.loc[is_expressing_neg, "Innate lymphoid cell"] = np.nan

    # ---------------------------------------------------------
    # 3-3. Main Lineage Classification
    # ---------------------------------------------------------
    print("Executing Hierarchy-based main lineage assignment...")
    lineage_columns_map = {"Linage epithelial": "Epithelial", "Linage endothelial": "Endothelial", 
                           "Linage mesenchymal": "Mesenchymal", "Linage immune": "Immune"}
    dominant_group = pd.Series('unclassified', index=adata.obs_names)
    available_lineages = sorted([col for col in lineage_columns_map.keys() if col in scores_df.columns])

    if available_lineages:
        lineage_scores = scores_df[available_lineages].rename(columns=lineage_columns_map)
        valid_mask = lineage_scores.max(axis=1) > 0
        dominant_group.loc[valid_mask] = lineage_scores.apply(safe_zscore, axis=0).idxmax(axis=1)[valid_mask]

    # ---------------------------------------------------------
    # 3-4. Subtype Classification (Baseline)
    # ---------------------------------------------------------
    exclude_types = ["Housekeeping", "Linage endothelial", "Linage epithelial", "Linage immune", "Linage mesenchymal", "Hyaluronic acid synthesis"]
    valid_cols = sorted([c for c in scores_df.columns if c not in exclude_types])
    initial_labels = pd.Series('Unknown', index=adata.obs_names, dtype=str)

    allowed_dict = {
        "Epithelial": ["Aveolar type 1 cell", "Alveolar type 2 cell", "AT1/AT2", "Basal cell", "ciliated cell", "Deuterosomal cell", "Mesothelial cell", "Pulmonary neuroendocrine cell", "secretory cell"],
        "Endothelial": ["aveolar capillary type 1", "alveolar capillary type 2", "arterial endothelial", "capillary 1", "capillary 2", "vein endothelial"],
        "Mesenchymal": ["adventitial fibroblast", "Airway smooth muscle cell", "alveolar adventitial fibroblast", "Alveolar fibroblast 1", "alveolar type 1 fibroblast cell", "Pericyte", "Vascular smooth muscle cell"],
        "Immune": ["aveolar macrophage", "B cell", "Basophil cell", "CD4+ T cell", "CD8+ T cell", "Classical DC subset 1", "Classical DC subset 2", "Inflammatory monocyte", "Innate lymphoid cell", "Interstitial macrophage", "Mast cell", "natural killer cell", "neutrophil", "plasma cell", "T cell", "T regulatory cell", "Eosinophils"]
    }

    for group in dominant_group.unique():
        mask = dominant_group == group
        allowed = [c for c in allowed_dict.get(group, []) if c in valid_cols] or valid_cols
        # skipna=True (pandas default) ensures NaN-invalidated ILCs are ignored
        initial_labels[mask] = scores_df.loc[mask, allowed].idxmax(axis=1)

    # ---------------------------------------------------------
    # 3-5. Refinement of T cell Subsets (GMM & Z-score Tie-breaking)
    # ---------------------------------------------------------
    print("Refining Th cell subsets (Th1, Th2, Th17, Treg)...")
    th_marker_dict = {"Th2 cell": "Gata3", "Th1 cell": "Tnf", "Th17 cell": "Rorc", "T regulatory cell": "Foxp3", "CD4+ T cell": "Cd4", "CD8+ T cell": "Cd8a"}
    th_features = required_genes(adata.var_names, th_marker_dict.values())
    valid_th_markers = {k: th_features[v] for k, v in th_marker_dict.items()}

    if valid_th_markers:
        smoothed_th_df = apply_spatial_smoothing_gaussian(adata, sc.get.obs_df(adata, keys=list(valid_th_markers.values())), sigma=SMOOTHING_SIGMA)
        
        # Evaluate GMM positivity for each marker
        th_positivity = pd.DataFrame({ct: fit_gmm_on_smoothed(smoothed_th_df[g], g) for ct, g in valid_th_markers.items()})
        # Calculate Z-scores for tie-breaking multiple positive hits
        zscore_th_df = smoothed_th_df.apply(safe_zscore, axis=0)
        
        # Identify Doublets (CD4+ CD8+)
        if "CD4+ T cell" in th_positivity.columns and "CD8+ T cell" in th_positivity.columns:
            dp_mask = initial_labels.isin(["T cell", "CD4+ T cell", "CD8+ T cell"]) & th_positivity["CD4+ T cell"] & th_positivity["CD8+ T cell"]
            initial_labels.loc[dp_mask] = "Doublet (CD4+ CD8+)"

        # Assign specific Th subtypes based on single/multi-positivity
        t_mask = initial_labels.isin(["T cell", "CD4+ T cell"])
        for idx in adata.obs_names[t_mask]:
            pos_types = [ct for ct in ["Th1 cell", "Th2 cell", "Th17 cell", "T regulatory cell"] if ct in th_positivity.columns and th_positivity.loc[idx, ct]]
            
            if len(pos_types) == 1: 
                initial_labels[idx] = pos_types[0]
            elif len(pos_types) > 1: 
                # Tie-breaker: select subtype with the highest specific expression (Z-score)
                initial_labels[idx] = max(pos_types, key=lambda ct: zscore_th_df.loc[idx, valid_th_markers[ct]])

    adata.obs['cell_type_individual'] = pd.Categorical(initial_labels)
    adata.obs['Group'] = adata.obs['sample_name'].astype(str).apply(extract_group_name)
    adata.obs['Group'] = pd.Categorical(adata.obs['Group'], categories=["WC", "WP", "HP"], ordered=True)
    
    # =========================================================
    # 4. Visualization (Spatial Maps)
    # =========================================================
    print("\nGenerating Spatial Plots for Cell Types...")
    sns.set_style("white")
    cmap = plt.get_cmap('tab20')
    categories = adata.obs['cell_type_individual'].cat.categories
    colors = [cmap(i) for i in np.linspace(0, 1, len(categories))]
    adata.uns['cell_type_individual_colors'] = [mcolors.to_hex(c) for c in colors]

    fig, axes = plt.subplots(2, 3, figsize=(20, 12), gridspec_kw={'wspace': 0.1, 'hspace': 0.15})
    axes = axes.flatten()

    for i, sample_name in enumerate(sample_names):
        ax = axes[i]
        if sample_name in adata.obs["sample_name"].values:
            adata_sub = adata[adata.obs["sample_name"] == sample_name]
            sc.pl.embedding(
                adata_sub, basis='spatial', color='cell_type_individual', 
                ax=ax, show=False, title="", size=SPOT_SIZE * 8, legend_loc=None, frameon=True 
            )
            ax.set_aspect('equal', adjustable='box')
            ax.set_title(sample_name, fontsize=14, fontweight='bold', pad=10)
            ax.set_xlabel(""); ax.set_ylabel("")
            for spine in ax.spines.values(): spine.set_visible(True); spine.set_color('black')
            ax.set_facecolor('white')
        else:
            ax.axis('off')

    cats = adata.obs['cell_type_individual'].cat.categories
    clrs = adata.uns['cell_type_individual_colors']
    handles = [mpatches.Patch(color=clrs[i], label=cats[i]) for i in range(len(cats))]
    fig.legend(handles, list(cats), title="Cell Type", loc='center right', bbox_to_anchor=(1.15, 0.5), fontsize=11, frameon=False)
    plt.savefig(os.path.join(root_dir, "Fig_Spatial_Distribution_Annotated.png"), dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()
    
    # =========================================================
    # 5. Save Annotated Object
    # =========================================================
    save_path = os.path.join(root_dir, "038-1_annotated_final.h5ad")
    adata.write_h5ad(save_path)
    print(f"\n✅ Annotation Complete! Final annotated data saved to:\n  {save_path}")

if __name__ == "__main__":
    main()