# ==============================================================================
# Script: discover_microenvironment_signals_and_plot_Fig4.py
# Objective: Data-Driven Microenvironment-Specific Signal Discovery & Compact Visualization
# Strategy: 
# 1. Fetch Ligand/Receptor database dynamically from OmniPath to avoid hardcoding.
# 2. Extract expression directly from raw .h5ad to prevent data manipulation.
# 3. Output compact "Figure S8 style" grouped bar plots and summary CSVs.
# ==============================================================================

import os
import sys
import json
import urllib.request
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc
import squidpy as sq
import matplotlib.pyplot as plt

def calculate_lisa_mask(adata_subset, gene, epsilon_z):
    """
    Robust calculation of spatial autocorrelation (High-High cluster) using LISA.
    """
    var_names = adata_subset.raw.var_names if adata_subset.raw is not None else adata_subset.var_names
    matches = [g for g in var_names if g.upper() == gene.upper()]
    if not matches: 
        return np.zeros(adata_subset.n_obs, dtype=bool)
    
    expr = adata_subset.raw[:, matches[0]].X if adata_subset.raw is not None else adata_subset[:, matches[0]].X
    expr = expr.toarray().flatten() if sp.issparse(expr) else expr.flatten()
    expr = np.maximum(expr, 0)
    
    if 'spatial_connectivities' not in adata_subset.obsp:
        sq.gr.spatial_neighbors(adata_subset, coord_type="generic")
        
    W = adata_subset.obsp['spatial_connectivities'].copy()
    row_sums = W.sum(axis=1).A1
    row_sums[row_sums == 0] = 1.0 
    W_norm = W.multiply(1.0 / row_sums[:, np.newaxis])
    
    spatial_lag = W_norm.dot(expr)
    with np.errstate(invalid='ignore', divide='ignore'):
        z_y = (expr - np.mean(expr)) / (np.std(expr) + epsilon_z)
        z_lag = (spatial_lag - np.mean(spatial_lag)) / (np.std(spatial_lag) + epsilon_z)
    
    return (z_y > 0) & (z_lag > 0) & (expr > 0)


def main():
    # ==========================================
    # 1. Configuration and Path Setup
    # ==========================================
    root_dir = "./data"
    data_path = os.path.join(root_dir, "038-1_annotated_final.h5ad")
    out_dir = os.path.join(root_dir, "Spatial_Feature_Plots")
    os.makedirs(out_dir, exist_ok=True)

    LISA_GENE = 'Has2'
    SAMPLE_COL = 'sample'
    CELLTYPE_COL = 'cell_type' # Specify the column name for cell type annotations

    wp_samples = ['250603WP1L', '250603WP1R']
    hp_samples = ['250603HP1L', '250603HP1R']
    valid_samples = wp_samples + hp_samples

    # Hyperparameters for robust calculation
    EPSILON_Z = 1e-9          
    EPSILON_LOG2FC = 1e-3     
    MIN_EXPR_THRESHOLD = 0.05 

    print(f"Loading raw data from: {data_path} ...")
    try:
        adata = sc.read_h5ad(data_path)
        print("Loading complete.")
    except FileNotFoundError:
        print(f"Error: {data_path} not found. Ensure the dataset is located in the './data' directory.")
        sys.exit(1)

    # --- FAILSAFE: Clear unstructured metadata to prevent anndata version conflicts ---
    if hasattr(adata, 'uns'):
        adata.uns.clear()
        print("Cleared .uns metadata to prevent version compatibility issues.")

    # ==========================================
    # 2. Fetch Ligand & Receptor Database dynamically
    # ==========================================
    print("\n--- Fetching Ligand & Receptor Database from OmniPath ---")
    try:
        url = "https://omnipathdb.org/interactions?datasets=ligrecextra&genesymbols=1&format=json"
        req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
        with urllib.request.urlopen(req) as response:
            data_json = json.loads(response.read().decode())
        
        lr_genes = set()
        for item in data_json:
            lr_genes.add(item['source_genesymbol'].capitalize())
            lr_genes.add(item['target_genesymbol'].capitalize())
        print(f"Loaded {len(lr_genes)} unique LR genes from OmniPath.")
    except Exception as e:
        print(f"Warning: Failed to fetch online DB ({e}). Using adata var_names fallback.")
        lr_genes = set([g.capitalize() for g in adata.var_names])

    # Identify target LR genes present in the dataset
    all_vars = adata.raw.var_names if adata.raw is not None else adata.var_names
    target_lr_in_data = [g for g in all_vars if g in lr_genes or g.capitalize() in lr_genes]

    # ==========================================
    # 3. Discovery Pipeline Function
    # ==========================================
    def discover_top_microenvironment_signals(target_celltype):
        """Unbiased extraction and ranking of LR signals in the specified microenvironment"""
        print(f"\nExtracting signals for '{target_celltype}' within the {LISA_GENE} High-High cluster...")
        sample_expr_dict = {}
        
        for smp in valid_samples:
            adata_smp = adata[adata.obs[SAMPLE_COL] == smp].copy()
            
            hh_mask = calculate_lisa_mask(adata_smp, LISA_GENE, EPSILON_Z)
            celltype_mask = (adata_smp.obs[CELLTYPE_COL] == target_celltype).values
            final_mask = hh_mask & celltype_mask
            
            if final_mask.sum() == 0:
                sample_expr_dict[smp] = pd.Series(0.0, index=target_lr_in_data)
                continue
                
            sub_target = adata_smp[final_mask]
            expr_matrix = sub_target.raw[:, target_lr_in_data].X if sub_target.raw is not None else sub_target[:, target_lr_in_data].X
            
            if sp.issparse(expr_matrix): 
                mean_expr = np.array(expr_matrix.mean(axis=0)).flatten()
            else: 
                mean_expr = expr_matrix.mean(axis=0)
                
            sample_expr_dict[smp] = pd.Series(mean_expr, index=target_lr_in_data)

        df_summary = pd.DataFrame(sample_expr_dict)
        
        # Calculate group means
        df_summary['WP_Mean'] = df_summary[wp_samples].mean(axis=1)
        df_summary['HP_Mean'] = df_summary[hp_samples].mean(axis=1)

        # Filter & Rank
        df_filtered = df_summary[df_summary['HP_Mean'] > MIN_EXPR_THRESHOLD].copy()
        df_filtered['Log2_FC'] = np.log2((df_filtered['HP_Mean'] + EPSILON_LOG2FC) / (df_filtered['WP_Mean'] + EPSILON_LOG2FC))
        df_filtered['Consistent_Up'] = df_filtered[hp_samples].min(axis=1) > df_filtered[wp_samples].max(axis=1)
        
        df_top10 = df_filtered.sort_values(by=['Consistent_Up', 'Log2_FC'], ascending=[False, False]).head(10)
        
        # Export CSV for supplementary transparency
        csv_path = os.path.join(out_dir, f"Top10_LR_Signals_{target_celltype.replace(' ', '_')}.csv")
        df_top10.to_csv(csv_path, encoding='utf-8-sig')
        print(f"Top 10 candidates saved to: {csv_path}")
        
        return df_top10

    # Execute discovery pipeline
    df_top10_fibro = discover_top_microenvironment_signals('alveolar adventitial fibroblast')
    df_top10_treg = discover_top_microenvironment_signals('T regulatory cell')

    # ==========================================
    # 4. Compact Plotting Execution
    # ==========================================
    print("\n--- Generating Compact Figure 4 ---")
    fig, axes = plt.subplots(2, 1, figsize=(12, 10))
    fig.subplots_adjust(hspace=0.4)

    bar_width = 0.35
    colors = {'WP': '#8b9dc3', 'HP': '#d98880'}

    def plot_compact_panel(ax, df_top10, title):
        genes = df_top10.index.tolist()
        x = np.arange(len(genes))
        
        wp_m = df_top10['WP_Mean'].values
        hp_m = df_top10['HP_Mean'].values
        wp_r1 = df_top10[wp_samples[0]].values
        wp_r2 = df_top10[wp_samples[1]].values
        hp_r1 = df_top10[hp_samples[0]].values
        hp_r2 = df_top10[hp_samples[1]].values
        
        # Bar plots (Group Means)
        ax.bar(x - bar_width/2, wp_m, bar_width, label='WT-Papain', color=colors['WP'], alpha=0.9)
        # Applied italicized math format to the label
        ax.bar(x + bar_width/2, hp_m, bar_width, label='$Has2^{+/-}$-Papain', color=colors['HP'], alpha=0.9)
        
        # Scatter plots (Biological/Anatomical Replicates)
        dot_x_wp, dot_x_hp = x - bar_width/2, x + bar_width/2
        ax.scatter(dot_x_wp, wp_r1, color='gray', edgecolor='black', zorder=3, s=40)
        ax.scatter(dot_x_wp, wp_r2, color='gray', edgecolor='black', zorder=3, s=40)
        ax.scatter(dot_x_hp, hp_r1, color='gray', edgecolor='black', zorder=3, s=40)
        ax.scatter(dot_x_hp, hp_r2, color='gray', edgecolor='black', zorder=3, s=40)
        
        # Aesthetics formatting
        ax.set_title(title, fontsize=16, fontweight='bold', pad=15)
        ax.set_ylabel('Expression Level', fontsize=12, fontweight='bold')
        ax.set_xticks(x)
        ax.set_xticklabels(genes, rotation=45, ha='right', fontsize=12, fontstyle='italic')
        ax.grid(axis='y', linestyle='--', alpha=0.7)
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

    # Replaced 'Niche' with 'Microenvironment'
    plot_compact_panel(axes[0], df_top10_fibro, '(A) Alveolar Adventitial Fibroblast-Associated Microenvironment')
    axes[0].legend(loc='upper right', fontsize=11)
    plot_compact_panel(axes[1], df_top10_treg, '(B) T Regulatory Cell-Associated Microenvironment')

    # Save outputs
    png_out = os.path.join(out_dir, "Figure4_Compact_EndToEnd.png")
    pdf_out = os.path.join(out_dir, "Figure4_Compact_EndToEnd.pdf")
    plt.savefig(png_out, dpi=300, bbox_inches="tight", facecolor='white')
    plt.savefig(pdf_out, format='pdf', bbox_inches="tight")
    print(f"Plots successfully saved to: {out_dir}")

if __name__ == "__main__":
    main()
