#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# ==============================================================================
# Script Name: 1_analyze_rnaseqfish_spatial.py
# Description: Preprocessing, QC, Harmony batch integration, and multi-resolution 
#              clustering for RNA-seqFISH spatial transcriptomics data.
# 
# Prerequisites (Required Libraries):
# pip install numpy pandas scipy anndata scanpy harmonypy squidpy matplotlib
# ==============================================================================

import os

# =========================================================
# 0. Prevent deadlock and freeze by limiting thread counts
# Note: Must be set strictly before importing numpy or scanpy
# =========================================================
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import gc
from spatial_inputs import required_genes, require_sections
import numpy as np
import anndata as ad
import pandas as pd
import scanpy as sc
import harmonypy as hm
import squidpy as sq
from scipy.sparse import csr_matrix
import matplotlib.pyplot as plt

# =========================================================
# 1. Global Parameters
# Note: All hyperparameters were empirically determined and 
# validated as shown in Supplementary Figure S3.
# =========================================================
RANDOM_SEED = 42

# QC Parameters (Ref: Supplementary Figure S3A)
MIN_GENES = 10                  
MAX_COUNTS_QUANTILE = 0.98      

# Dimensionality Reduction Parameters (Ref: Supplementary Figure S3B)
SCALE_MAX_VALUE = 10.0          
N_PCS = 20                      
N_NEIGHBORS = 10                

# Integration & Clustering Parameters (Ref: Supplementary Figure S3D)
MAX_ITER_HARMONY = 20           
CLUSTERING_RESOLUTIONS = [0.4, 0.8, 1.2, 1.6]
OPTIMAL_RESOLUTION = 1.2        

# =========================================================
# 2. Environment Setup & Reproducibility Logging
# =========================================================
sc.logging.print_header()

# Generalized relative directory structure for cross-platform reproducibility
root_dir = "./data/"
sample_names = ["250603WC1R", "250603WC1L", "250603WP1R", "250603WP1L", "250603HP1R", "250603HP1L"]
adata_footer = "_rna_cnt_ith_dl10.h5ad"
os.makedirs(root_dir, exist_ok=True)

sc.settings.figdir = root_dir
sc.settings.set_figure_params(dpi=300, facecolor='white', format='png')

def main():
    # =========================================================
    # 3. Data Loading and Concatenation
    # =========================================================
    print("Loading and concatenating samples...")
    adatas = []
    for i, sample in enumerate(sample_names, start=1):
        file_path = os.path.join(root_dir, f"038-1_{i}{adata_footer}")
        
        # Verify file existence to prevent runtime errors and guide the user
        if not os.path.exists(file_path):
            error_msg = (
                f"\n[Error] Missing input file: {file_path}\n"
                f"Please download the raw spatial transcriptomics datasets (.h5ad files) "
                f"from the designated repository and place them in the "
                f"'{root_dir}' directory before running this script."
            )
            raise FileNotFoundError(error_msg)
            
        adata_tmp = sc.read_h5ad(file_path)
        if not adata_tmp.n_obs:
            raise ValueError(f"Required section {sample} has no input observations")

        
        centroid = ["centroid_x_um", "centroid_y_um"]
        if all(key in adata_tmp.obs for key in centroid):
            adata_tmp.obsm["spatial"] = adata_tmp.obs[centroid].to_numpy(dtype=float)
        if "spatial" not in adata_tmp.obsm or not np.isfinite(adata_tmp.obsm["spatial"]).all():
            raise ValueError(f"{sample}: finite spatial coordinates required for neighborhood analysis")

        adata_tmp.obs['sample_id'] = str(i)
        adata_tmp.obs['sample_name'] = sample
        adatas.append(adata_tmp)

    adata = ad.concat(adatas, join="inner")
    adata.obs_names_make_unique()
    adata.obs['sample_name'] = adata.obs['sample_name'].astype('category')
    
    # Memory optimization: release temporary list from RAM
    del adatas
    gc.collect()
    
    # Memory optimization: convert expression matrix to CSR sparse matrix
    if not isinstance(adata.X, csr_matrix):
        adata.X = csr_matrix(adata.X)
    
    total_cells_before = adata.n_obs
    print(f"Total cells before QC: {total_cells_before}")

    # =========================================================
    # 4. Quality Control (QC) - Lightweight Calculation
    # =========================================================
    print("Calculating QC metrics manually to minimize memory overhead...")
    hk_genes = ['Actb', 'Eif3a']
    hk_present = list(required_genes(adata.var_names, hk_genes).values())
    adata.var['hk'] = adata.var_names.isin(hk_present)
    
    # Compute QC metrics manually to save memory
    adata.obs['total_counts'] = np.ravel(adata.X.sum(axis=1))
    adata.obs['n_genes_by_counts'] = np.ravel((adata.X > 0).sum(axis=1))
    
    if hk_present:
        hk_counts = np.ravel(adata[:, adata.var['hk']].X.sum(axis=1))
        adata.obs['pct_counts_hk'] = np.where(
            adata.obs['total_counts'] > 0,
            (hk_counts / adata.obs['total_counts']) * 100,
            0.0
        )

    qc_cols = ['total_counts', 'n_genes_by_counts'] + (['pct_counts_hk'] if hk_present else [])
    adata.obs[qc_cols].describe().to_csv(os.path.join(root_dir, "Supp_Table_QC_before.csv"))
    sc.pl.violin(adata, qc_cols, jitter=0.4, groupby='sample_name', rotation=45, show=False, save="_Supp_QC_before.png")

    # Dynamic Thresholding based on Global Parameters
    MAX_COUNTS = adata.obs['total_counts'].quantile(MAX_COUNTS_QUANTILE) 
    
    sc.pp.filter_cells(adata, min_genes=MIN_GENES)
    adata = adata[adata.obs['total_counts'] < MAX_COUNTS].copy()
    
    # Memory cleanup after filtering
    gc.collect()
    
    if adata.n_obs == 0: 
        raise ValueError("QC Error: Cells reduced to 0 after filtering.")
    
    require_sections(adata.obs["sample_name"], sample_names)
    total_cells_after = adata.n_obs
    adata.obs[qc_cols].describe().to_csv(os.path.join(root_dir, "Supp_Table_QC_after.csv"))

    # Log QC Summary for transparency
    with open(os.path.join(root_dir, "QC_summary.txt"), "w") as f:
        f.write(f"Total cells before QC: {total_cells_before}\n")
        f.write(f"MIN_GENES threshold: {MIN_GENES}\n")
        f.write(f"MAX_COUNTS threshold ({MAX_COUNTS_QUANTILE * 100}th percentile): {MAX_COUNTS:.2f}\n")
        f.write(f"Total cells after QC: {total_cells_after}\n")
        f.write(f"Cells removed: {total_cells_before - total_cells_after}\n")

    # =========================================================
    # 5. Preprocessing & Dimensionality Reduction
    # =========================================================
    print("Preprocessing...")
    adata.layers['counts'] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=None)
    sc.pp.log1p(adata)
    
    # Store log-normalized raw counts for differential expression
    adata.raw = adata
    
    sc.pp.scale(adata, max_value=SCALE_MAX_VALUE, zero_center=True)
    sc.pp.pca(adata, n_comps=N_PCS, random_state=RANDOM_SEED)
    sc.pl.pca_variance_ratio(adata, n_pcs=N_PCS, show=False, save="_Supp_Elbow.png")

    # =========================================================
    # 6. Batch Integration (Harmony) & UMAP
    # =========================================================
    print("Harmony Integration...")
    sc.pp.neighbors(adata, n_neighbors=N_NEIGHBORS, n_pcs=N_PCS, use_rep='X_pca', key_added='uncorrected', random_state=RANDOM_SEED)
    sc.tl.umap(adata, neighbors_key='uncorrected', random_state=RANDOM_SEED)
    sc.pl.umap(adata, color='sample_name', show=False, save="_Supp_before_Harmony.png")

    # Execute Harmony integration on PCA space across samples
    harmony_out = hm.run_harmony(adata.obsm['X_pca'], adata.obs, 'sample_name', max_iter_harmony=MAX_ITER_HARMONY, random_state=RANDOM_SEED)
    
    # Dimension checking to prevent orientation mismatch
    if harmony_out.Z_corr.shape[0] == adata.n_obs:
        adata.obsm['X_pca_harmony'] = harmony_out.Z_corr
    else:
        adata.obsm['X_pca_harmony'] = harmony_out.Z_corr.T

    # =========================================================
    # 7. Clustering & Resolution Optimization
    # =========================================================
    print("Clustering across multiple resolutions...")
    sc.pp.neighbors(adata, n_neighbors=N_NEIGHBORS, n_pcs=N_PCS, use_rep='X_pca_harmony', random_state=RANDOM_SEED)

    for res in CLUSTERING_RESOLUTIONS:
        key = f'leiden_res_{res}'
        sc.tl.leiden(adata, resolution=res, key_added=key, random_state=RANDOM_SEED, flavor="igraph", n_iterations=2, directed=False)
        sc.tl.umap(adata, random_state=RANDOM_SEED)
        sc.pl.umap(adata, color=key, show=False, save=f"_Supp_res_{res}.png")

    # Select the optimal resolution based on global parameter
    optimal_key = f'leiden_res_{OPTIMAL_RESOLUTION}'
    adata.obs['leiden'] = adata.obs[optimal_key]
    
    sc.tl.dendrogram(adata, groupby='leiden', use_rep='X_pca_harmony')
    sc.pl.correlation_matrix(adata, 'leiden', show=False, save="_Supp_cluster_corr.png")

    # =========================================================
    # 8. Visualization and Marker Gene Identification
    # =========================================================
    print("Plotting and finding markers...")
    sc.pl.umap(adata, color=['leiden', 'sample_name'], show=False, save="_Fig_after_Harmony.png")

    if "spatial" in adata.obsm.keys():
        for sample in sample_names:
            adata_sub = adata[adata.obs['sample_name'] == sample].copy()
            if adata_sub.n_obs > 0:
                sc.pl.embedding(adata_sub, basis="spatial", color="leiden", 
                                title=f"Spatial clusters ({sample})",
                                show=False, save=f"_Fig_clusters_{sample}.png")

    # Identify marker genes using Wilcoxon rank-sum test on log-normalized raw counts
    sc.tl.rank_genes_groups(adata, 'leiden', method='wilcoxon', use_raw=True)
    sc.pl.rank_genes_groups_dotplot(adata, n_genes=3, standard_scale='var', 
                                    colorbar_title='Mean expression', save="_Fig_Marker_Dotplot.png")
    
    marker_df = sc.get.rank_genes_groups_df(adata, group=list(adata.obs['leiden'].cat.categories))
    marker_df.to_csv(os.path.join(root_dir, "Supp_Table_Cluster_Markers.csv"), index=False)

    # =========================================================
    # 9. Data Formatting for Downstream Analysis
    # =========================================================
    # Revert matrix to unscaled log-normalized counts to preserve original expression levels 
    # for downstream annotation and spatial niche analyses.
    if "spatial" in adata.obsm.keys():
        print("Reverting matrix to unscaled log-normalized counts for downstream tasks...")
        adata.X = adata.raw.X.copy()

    # =========================================================
    # 10. Save Processed AnnData Object
    # =========================================================
    save_path = os.path.join(root_dir, "processed_adata_final.h5ad")
    adata.write_h5ad(save_path)
    print(f"Analysis complete! Final processed AnnData object saved to {save_path}")

if __name__ == "__main__":
    main()