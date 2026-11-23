# RNA-seqFISH spatial analysis

## Quality control and Figure S10 eligibility

**Quality control (Methods §2.8.5).** Script 1 calculates the percentage of total counts contributed by *Actb* and *Eif3a* together for each spatial observation and plots it as a QC metric (Figure S4A). The script applies two observation filters. It retains observations with at least 10 detected genes and a total count strictly below the 98th percentile. It computes that percentile across all six sections pooled, before either filter. Observations equal to the cutoff are excluded.

**Heatmap (Methods §2.8.7).** In each pairwise comparison, script 5 pools the left and right lung sections within each group and evaluates each gene separately within each annotated cell type. It requires at least 10 observations with nonmissing expression in **each** group and positive expression in at least 10% of observations in **either** group. For eligible pairs, the group mean is calculated on the linear normalized expression scale after reversing the log1p transformation. The plotted value is log₂[(target mean + 0.01)/(comparison-group mean + 0.01)]. Panel A compares WT–papain with WT–PBS, and panel B compares *Has2* heterozygote–papain with WT–papain.

The archived annotated dataset and the Figure S10 display list give 126 eligible cell-type/gene pairs (42 cell types × three genes) in each panel. Restricting the detection criterion to the target group would omit *Tgfbi* in eosinophils from panel A and *Tgfb1* in B cells, *Tgfb1* in CD8+ T cells and *Tgfbi* in CD8+ T cells from panel B. All four cells are colored in the archived figure.

## Study design and ranking

The Figure 4 comparison includes one papain-treated mouse per genotype. The left and right lung sections come from the same mouse. Section means and their two-section average describe regional RNA co-detection. They do not establish a genotype effect or protein localization.

Candidates with mean HP expression above 0.05 are eligible. Genes for which **both HP sections exceed both WP sections** (`min(HP) > max(WP)`) rank first. Within each consistency category, genes rank by descending log2 fold change, with a pseudocount of 0.001. Up to 10 genes are reported per annotation. A gene can appear among the top 10 without meeting the consistency criterion. In the submitted Table S6 fibroblast panel, *Vwf* ranks tenth (WP left/right, 0.107/0.096; HP left/right, 0.092/0.220). Classification uses full-precision values.

## Archived inputs and verification

The [marker dictionary](data/038-1_marker_genes.json) is a byte-for-byte decompression of the GEO GSE343246 supplementary file `GSE343246_038-1_marker_genes.json.gz`. The 66 marker sets contain 146 distinct genes, all measured in the archived 150-feature expression matrix. The RNA-seqFISH measurement panel, the annotation dictionary, and the candidate universe used to rank Figure 4 genes have different roles.

Starting from the archived expression matrix and coordinates in `038-1_annotated_final.h5ad`, we independently recomputed all 66 marker scores under the settings in script 2. The maximum absolute difference from the stored scores was 6.7 × 10⁻¹⁶. Applying the script's smoothing, lineage selection and T-cell refinement logic to the recomputed scores recovered the stored annotation for all 132,862 observations across six sections (60 observed labels). This comparison starts from the processed expression matrix. It does not test image segmentation, preprocessing of the original six files or execution of the complete original software environment.

The [eight Figure 4 region counts](figure4_reference/section_counts.csv) are all positive. For the 20 rows of Table S6, all 140 printed expression and fold-change values agreed at display precision. The original run's candidate file was not recovered. We repeated the published OmniPath query on 22 November 2026 and intersected both interaction endpoints with the measured panel (72 genes). Independently filtered June 2026 OmniPath archives yielded 73 measured genes. In each reconstruction, the ordered top 10 in both regions and all 140 reported values matched Table S6 at display precision. The exact candidate membership in the original run remains unknown. Ranking all 150 measured genes changed both lists. The [dated candidate files and verification results](figure4_omnipath_check/README.md) document the reconstructions.

| Verification file | Contents |
| --- | --- |
| [Marker scores](figure4_reference/marker_score_check.csv) | Gene sets, numbers of matching observations at absolute tolerance 10⁻¹⁰, and maximum absolute differences |
| [Target annotations](figure4_reference/annotation_label_check.csv) | Archived, recomputed and overlapping labels for the two Figure 4 cell types in each section and within the Has2 High–High regions |
| [Table S6 values](figure4_reference/table_s6_value_check.csv) | Submitted and independently recomputed values |

SHA-256 of the uncompressed marker JSON: `a8d40c13e258913265d5ad439e1bdd9fa266192577de2bbd9f08a7abc54459f1`. SHA-256 of the annotated H5AD: `353c86b2308146241506dbbcee03688d44d924e6769f4b8d5cc667257e4455a1`.

## Inputs

Run the commands from the repository root in your spatial analysis Python environment (AnnData, Scanpy, Squidpy, HarmonyPy, SciPy, NumPy, pandas, scikit-learn, matplotlib and seaborn; the preprocessing clustering step also uses the Scanpy Leiden backend). Place the relevant files in `data/`.

| Starting point | Inputs |
| --- | --- |
| Preprocessing | Six original files named `038-1_1_rna_cnt_ith_dl10.h5ad` through `038-1_6_rna_cnt_ith_dl10.h5ad` in the recorded section order. Each needs verified micrometer coordinates and must agree with the [section-to-file map](data/spatial_section_manifest.csv). |
| Rebuilding the annotations | `processed_adata_final.h5ad` and the **original** `038-1_marker_genes.json` mapping each annotation label to its marker list. Preserve spelling, capitalization and the original version. |
| Counting Figure 4 regions | The original `038-1_annotated_final.h5ad`, including section and annotation labels, Has2 expression and verified micrometer coordinates. |
| Ranking Figure 4 candidates | The same annotated file and a documented candidate universe. Dated reconstructions are supplied in `figure4_omnipath_check/`. For a historical replay, use the original full screening universe if recovered. Supply `figure4_candidates.tsv` (header `gene`, one symbol per line), or the archived OmniPath interaction-response JSON. File paths can also be passed explicitly. |

The annotation writer uses `sample_name` and `cell_type_individual`. Downstream spatial scripts also accept the historical names `sample` and `cell_type`. Where an analysis needs a label, conflicting aliases cause an error. Numeric `sample_id` values are not section names. The heatmap and composition scripts read their annotated input from `data/` and keep their existing plot destinations.

To document the candidate universe, record its source or original filename, query/dataset and retrieval date or release (where known), the identifier convention, whether the list is before or after intersection with the measured features, and the file checksum. The legacy query used OmniPath `interactions`, dataset `ligrecextra`, with gene symbols from both interaction endpoints converted to the capitalization used by the legacy mouse-feature matching code. Record the actual execution branch from the original run. If full-panel fallback was used, label it as screening all measured genes and evaluate the archived OmniPath-only analysis separately if available. A later download is a new analysis. Table S6 records selected results only and cannot establish the original candidate universe.

If the actual screening notebook still contains the saved `target_lr_in_data` used for the reported run, export that object from the original session or saved checkpoint. Use the archived object before re-executing any download or selection cell:

```python
from pathlib import Path
import pandas as pd

destination = Path("data/figure4_candidates.tsv")
destination.parent.mkdir(exist_ok=True)
pd.DataFrame({"gene": list(target_lr_in_data)}).to_csv(destination, sep="\t", index=False)
```

Identify this export as the **measured intersection** from that run. A log that gives only a gene count cannot recover the identities. Publish the recovered input or its stable archive location, the input provenance and the eight region counts alongside the workflow.

## Commands

To rebuild annotations when the original markers and six inputs are available:

```bash
python 1_analyze_rnaseqfish_spatial.py
python 2_annotate_rnaseqfish_spatial.py
```

To inspect section counts from the archived annotated file:

```bash
python 8_discover_microenvironment_signals_and_plot_Fig4.py --counts-only
```

Open `data/Figure4_counts/section_counts.csv`. The eight rows cover the four sections (WP left/right and HP left/right) and two annotations. Counts are numbers of observations: total in the section, Has2 High–High, target annotation, and their intersection. Check the labels against the original annotation record if `n_annotation` is zero for all four sections. An absent expected section raises an error. An existing section with an empty intersection is recorded with count zero and status `empty_region`.

To repeat the verified November reanalysis with the supplied candidate file, run from the repository root with the annotated H5AD in `data/`:

```bash
python 8_discover_microenvironment_signals_and_plot_Fig4.py --candidates figure4_omnipath_check/candidates_api_20261122.tsv --output-dir data/Figure4_api_20261122
python compare_figure4_s6.py --results data/Figure4_api_20261122
```

The [reanalysis instructions](figure4_omnipath_check/README.md) give the corresponding archive command. If the original run's candidate list is later recovered, place that list in `data/figure4_candidates.tsv` and run:

```bash
python 8_discover_microenvironment_signals_and_plot_Fig4.py
python compare_figure4_s6.py
```

If the historical OmniPath response was archived as JSON, use the full analysis command below instead of the first command above:

```bash
python 8_discover_microenvironment_signals_and_plot_Fig4.py --candidates data/archived_omnipath.json
```

The full-run directory is `data/Figure4_reanalysis/`. For a second run, add e.g. `--output-dir data/Figure4_run2` and use `--results data/Figure4_run2` with the comparison script. New results require a new or empty output directory.

## Reading the outputs

- `run_inputs.json` records the matrix slot, metadata columns and input filenames. For a full run it also records the candidate-file SHA-256 and the numbers of supplied and matched genes.
- `section_counts.csv` gives the denominators for every region. For each section the code intersects the annotation with observations positive for Has2 whose expression and row-normalized spatial lag both exceed their section means. It rebuilds a directed six-nearest-neighbor graph separately for each section from verified micrometer coordinates. Every observation has six distinct other neighbors.
- `candidate_coverage.csv` records the supplied candidate universe and matching measured features. The code reads expression from `adata.raw.X` where available (the preprocessing script stores log-normalized expression there), otherwise from `adata.X`. Check the expression scale in the archived object.
- `All_candidates_*.csv` contains the four section means and the derived statistics for every measured candidate. An empty region produces `NA` for its section expression, the affected group mean, fold change and consistency. A measured zero in a nonempty region remains zero.
- `Top10_LR_Signals_*.csv` contains candidates eligible for a four-section comparison. If any of the four regions for an annotation is empty, its ranking file has a header only. The other annotation can still be evaluated. `Figure4_section_audit.png/.pdf` visualizes this reanalysis with the left/right sections shown separately.
- `compare_figure4_s6.py` checks both ordered gene lists and every printed value in the submitted supplement v4 (four sections, two means and log2 fold change). It uses `figure4_reference/table_s6_reported.csv` only after ranking. A match is limited to display precision. Resolve any difference against the original records before describing the result as reproduced.

## Other spatial scripts

Scripts 3 and 5 summarize cellular composition and expression. Scripts 4 and 6 examine spatial RNA co-detection, script 7 describes the composition of selected regions, and the FigS7 and FigS8–9 scripts draw local overlays. All take the annotated H5AD as input.

## Missing inputs and empty regions

The scripts check required features in the expression matrix they use and stop with the name of a missing feature or required section. The six-section figures use the left and right sections from each of three mice. The regional composition analysis uses the four papain sections. The zoomed panels use six preselected boxes across three specified sections. A measured gene with zero signal in an observed region is a valid result.

| Analysis | Output relative to the repository root | Interpretation |
| --- | --- | --- |
| Figure 3 | `data/Spatial_Feature_Plots/Figure3_Has2_region_counts.csv` | One row per section. A zero count records the absence of a Has2 High–High region. Within-region summaries are marked `not_estimable` with reason `no_Has2_high_high_observations`. The spatial map still displays the measured section. |
| Figures S7 and S8–S9 | `data/Spatial_Feature_Plots/Figure_S7_ROI_counts.csv` and `Figure_S8_S9_ROI_counts.csv` in the same folder | One row per planned box with section, region, coordinate limits and observed count. `not_estimable` with `no_observations_in_roi` means the box contains zero observations. The panel displays this status. |
| Script 6, co-detection | `data/plots/co_detection/Has2_Codetection_Stats.csv` | Includes every section/partner pair and the counts for the section, Has2 region and overlap. A zero Has2-region denominator gives `NA` with a reason. With a positive denominator, zero overlap gives 0%. A group bar requires both sections, and estimable single-section points remain visible. |
| Script 7, cell composition | `plots/microenvironment_composition/Has2_Microenv_Regions.csv` and `Has2_{partner}_Composition.csv` | Includes all four sections for each partner, with counts and a reason for an empty intersection. Those composition percentages are `NA`. The plot marks these sections and the two-section mean comparison is skipped for that partner. |
| Script 5, expression heatmap | `plots/heatmap/Expression_Trends_Eligibility.csv` | Records the number of nonmissing observations per group and the reason when the fold change cannot be estimated for an evaluated gene/cell-type pair. The original eligible-only CSV and heatmap use the same count and detection thresholds. |

## Section identity and physical coordinates

[Section-to-file map for GSE343246](data/spatial_section_manifest.csv). File numbers 1–6 follow the archive order: WT–PBS right, left; WT–papain right, left; Has2 heterozygous–papain right, left. The lungs are paired within mouse (one mouse per group). The `archive_h5ad` column lists the six saved input filenames. The `geo_accession` and `geo_title` columns identify their GEO samples using the author's GSE343246 listing. The GEO display order differs from the archive order.

Place the six decompressed H5AD files in `data/`. Keep the archived filenames, or retain their GEO filenames if they contain the matching GSM accession. The reader requires exactly one file per section and checks any file number embedded in the GEO filename. The saved archive name alone cannot independently establish the identity of an unlabelled, renamed file. Script 1 compares available sample, file-number, group and laterality labels with the manifest before assigning the canonical labels. It also checks the file number in observation IDs of the form `sampleN_cell…`.

Use the paired columns `obs["centroid_x_um"]` and `obs["centroid_y_um"]`. The only fallback is a two-column `obsm["spatial"]` with an explicit, source-documented `uns["spatial_units"]` in micrometers. An unlabelled embedding or pixel-only coordinates are insufficient. With both micrometer sources present, their values must agree. The six-neighbor expression graphs in scripts 4, 6, 7 and 8 are rebuilt within each section. Marker-score smoothing in script 2 retains its separate, section-local Gaussian smoothing settings.

To check the archived **annotated** file after downloading the repository, run this in its root using the spatial Python environment:

```sh
python check_spatial_sections.py data/038-1_annotated_final.h5ad
```

The six Figure S7 ROI counts in plotting order are **170, 526, 187, 431, 383, 399** (peribronchial then alveolar ROI for WC1L, WP1R and HP1L). They are ROI counts for these three illustrated sections; the check also verifies six other neighbors per observation across all six lung sections. The archived-file check does not rerun image processing or QC on the original six per-section files.
