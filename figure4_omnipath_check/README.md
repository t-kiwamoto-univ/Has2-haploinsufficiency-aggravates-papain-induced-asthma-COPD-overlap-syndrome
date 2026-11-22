# Figure 4 and Table S6 candidate-list reconstruction

The candidate file used in the original analysis was unavailable. We retrieved ligand–receptor interactions using the same OmniPath query on 22 November 2026 and examined two dated interaction archives. Each source was filtered independently of Table S6. Each reproduced both ordered top-ten lists and all 140 printed values. The full historical candidate membership remains unknown.

| Source | Interaction rows | Distinct endpoint symbols after case conversion | Genes intersecting the 150-feature panel | Genes passing HP mean > 0.05, fibroblast / Treg | Table S6 rank agreement |
| --- | ---: | ---: | ---: | --- | --- |
| API, 22 November 2026 | 6,658 | 2,130 | 72 | 61 / 62 | 10/10 and 10/10 |
| Archive, 24 June 2026 | 6,689 | 2,138 | 73 | 62 / 63 | 10/10 and 10/10 |
| Archive, 25 June 2026 | 6,687 | 2,138 | 73 | 62 / 63 | 10/10 and 10/10 |

## Inputs and method

The November request used the original URL, with its default organism and both endpoint gene symbols. The two archive checks used the underlying interaction tables, restricting both endpoints to human (taxonomy ID 9606) and retaining rows with the `ligrecextra` flag. These are separate reconstructions. Data source links and SHA-256 values are in [sources.json](sources.json).

Following the original code, we applied Python `.capitalize()` to endpoint symbols and intersected them with the measured mouse features in H5AD feature order. This is a symbol-matching convention. No orthology map was added. Candidate selection used only source content and [the measured feature names](measured_features.tsv). The file contains the complete 150 names from the archived H5AD, in order. The June lists agreed with each other and contained one additional measured symbol, *Cldn18*, compared with the November list. *Cldn18* ranked 22nd in the fibroblast region and 17th in the Treg region in the June reconstructions.

We recalculated four section means per gene from `038-1_annotated_final.h5ad`, using per-section Euclidean six-nearest-neighbor Has2 High–High masks and the archived annotations. We used the repository's HP mean expression filter and section-consistency / log2 fold-change ranking. We compared the resulting gene lists and values with Table S6 only after ranking. Each group represents one mouse with two lung sections.

## Repeat the comparison

From the repository root, place the annotated H5AD in `data/` and use the existing spatial analysis Python environment. Each run needs its own new or empty output directory.

November API reconstruction:

```bash
python 8_discover_microenvironment_signals_and_plot_Fig4.py --candidates figure4_omnipath_check/candidates_api_20261122.tsv --output-dir data/Figure4_api_20261122
python compare_figure4_s6.py --results data/Figure4_api_20261122
```

June archives, which yield the same measured candidates:

```bash
python 8_discover_microenvironment_signals_and_plot_Fig4.py --candidates figure4_omnipath_check/candidates_archives_20260624_25.tsv --output-dir data/Figure4_archives_202606
python compare_figure4_s6.py --results data/Figure4_archives_202606
```

The expected comparison result is `MATCH` for both regions. [All candidate results](all_candidate_results.csv) gives section means, group means, log2 fold changes, consistency and eligible rank for every measured candidate in each distinct reconstruction. [Table S6 comparison](table_s6_comparison.csv) covers four section means, two group means and log2 fold change for each of 20 rows. The numeric comparison results were identical across all three checks.

## Verify a source download

To independently check the measured candidate file against a raw source, download that source from its URL in [sources.json](sources.json). Run the corresponding command below with its local path. This optional check uses only the Python standard library and verifies the original downloaded bytes, row and symbol counts, and the ordered list of measured genes. The live API can change; its checksum identifies the response used here.

```bash
python figure4_omnipath_check/verify_source.py api_20261122 response.json
python figure4_omnipath_check/verify_source.py archive_20260624 june24.tsv.xz
python figure4_omnipath_check/verify_source.py archive_20260625 june25.tsv.xz
```

[Original query](https://omnipathdb.org/interactions?datasets=ligrecextra&genesymbols=1&format=json) · [24 June archive](https://archive.omnipathdb.org/legacy-webservice-20260624T211750Z/) · [25 June archive](https://archive.omnipathdb.org/legacy-interactions-collectri2-separate-20260625T011819Z/)
