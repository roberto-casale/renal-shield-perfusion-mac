# A consensus transcriptomic signature of renal ischemia–reperfusion injury

Code, results and figures of the article *A Consensus Transcriptomic Signature of Renal
Ischemia–Reperfusion Injury*, published in the International Journal of Molecular Sciences
(see [How to cite](#how-to-cite)).

Nine public transcriptomic series of renal ischemia–reperfusion injury (human, mouse and
rat, from the Gene Expression Omnibus) are analysed one by one, mapped to human orthologs
and combined by robust rank aggregation into a consensus signature. The signature is
characterised by over-representation analysis and tested on an independent mouse series,
GSE267650, that took no part in its construction.

## From the article to the files

| Article | File | Notebook |
|---|---|---|
| Table 1 | `results/Table1_datasets.csv` | 1 |
| Figure 1 | `figures/Figure1_dataset_selection.png` (counts in `results/geo_identification.csv` and `results/geo_corpus_coverage.csv`) | 1 and 2 |
| Table 2 | `results/Table2_signature.csv` | 2 |
| Table 3 | `results/Table3_pathways.csv` | 2 |
| Table S1 | `results/TableS1_enrichment.csv` (gene counts of each database: `results/TableS1_database_counts.csv`) | 2 |
| Table S2 | `results/TableS2_screening.csv` (decisions in `data/screening_decisions.csv`) | 1 |
| Table S3 | `results/TableS3_series.csv` (input files, processing and model of each series) | 1 |
| Table S4 | `results/TableS4_sensitivity.csv` (gene by gene: `results/TableS4_sensitivity_genes.csv`); without GSE30718: `results/TableS4_without_GSE30718.csv` (gene by gene: `results/TableS4_without_GSE30718_genes.csv`); without each series in turn: `results/TableS4_leave_one_out.csv` (gene by gene: `results/TableS4_leave_one_out_genes.csv`); with six other eligible rodent series, and with all fifteen series: `results/TableS4_alternative_series.csv` (gene by gene: `results/TableS4_alternative_series_genes.csv`; the six series, their samples and their differential expression: `results/TableS4_alternative_series_datasets.csv`, `results/TableS4_alternative_series_samples.csv`, `results/DE_alternative_<series>.csv`) | 2 and 4 |
| Table S5 | `results/TableS5_GSE267650_samples.csv` (animals per group and time point: `results/TableS5_GSE267650_groups.csv`) | 3 |
| Table S6 | `results/TableS6_concordance_by_direction.csv` | 3 |
| Table S7 | `results/TableS7_signature_all_genes.csv` (every tested gene) | 2 |
| Table S8 | `results/TableS8_samples.csv` (every analysed sample of the nine series) | 1 |
| Table S9 | `results/TableS9_time_course.csv` (GSE267650: each reperfusion time against ischemia-only; gene by gene: `results/TableS9_time_course_genes.csv`) | 4 |
| Table S11 | `results/TableS11_cell_type_origin.csv` (GSE139107, single-nucleus atlas of the mouse kidney: positive nuclei of five signature genes and two control genes in five groups of cells; each mouse: `results/TableS11_cell_type_origin_by_mouse.csv`) | 4 |
| Table S12 | `results/TableS12_previous_study_genes.csv` (the 22 genes that You et al. 2022 name as results of their rank aggregation: human ortholog, adjusted rank score and signature membership) | 4 |
| Table S14 | `results/TableS14_species_consistency.csv` (signature genes that change in their assigned direction in each species, and in three inflammatory pathways; gene by gene: `results/TableS14_species_consistency_genes.csv`) | 4 |
| Table S15 | `results/TableS15_cisplatin.csv` (GSE297154: signature genes after IRI and after cisplatin; gene by gene: `results/TableS15_cisplatin_genes.csv`) | 4 |
| Figure 2 | `figures/Figure2_interventions.png` | 2 |
| Figure 3 | `figures/Figure3_workflow.png` | 2 |
| Section 2.4: concordance, median of the oriented log2 fold changes, mean of the oriented moderated t-statistics, permutation p-value | `results/validation_summary.csv` (gene by gene: `results/validation_genes_vs_controls.csv`, `results/validation_genes_vs_ischemia.csv`) | 3 |

In `results/Table2_signature.csv` the signature rule uses `FDR_posthoc` (Section 4.4); the
columns `FDR_up`, `FDR_down`, `meta_FDR` and `consensus` are intermediate values of the
rank aggregation.

Intermediate tables: `results/DE_<series>.csv` (one per corpus series, notebook 1);
`results/validation_permutations_*.csv` and `results/validation_design.csv` (notebook 3).
One-to-one orthologs (first sensitivity analysis of Table S4): `results/orthologs_per_dataset.csv`
and `results/signature_one_to_one_sensitivity.csv` (notebook 2).

## Contents

```
notebook/    01_datasets.ipynb     GEO series -> per-dataset differential expression
             02_analysis.ipynb     signature, enrichment, figures, sensitivity analyses
             03_validation.ipynb   external validation on GSE267650
             04_additional_analyses.ipynb   analyses added in the revision (Tables S4, S9, S11, S12, S14 and S15)
R/           the code the notebooks run, one module per step
results/     tables (CSV)
figures/     figures (PNG)
data/cache/  cached answers of GEO and WebGestalt (enrichment results and the gene sets and
             identifiers behind them), so that a re-run gives the same result
data/screening_decisions.csv  screening decision for each series returned by the GEO query
renv.lock    versions of the R packages
```

## How to run

Requirements: R 4.4.3 with Bioconductor 3.20, and Python 3 with Jupyter.

```
Rscript R/00_install.R          # R packages into env/rlib (versions in renv.lock)
./run_all_macos.sh setup        # register the R kernel for Jupyter
./run_all_macos.sh all          # notebooks 1, 2, 3 and 4
```

On Windows: `.\run_all.ps1` (setup, then the four notebooks). Notebook 1 downloads the
GEO series into `data/`; notebooks 2, 3 and 4 can be run on their own once the files in
`results/` exist (notebook 4 uses the outputs of notebook 3, downloads the files of
GSE139107, 87 MB, into `data/singlecell/`, and six further GEO series into `data/geo/`).

## How to cite

Pesce F, Dello Strologo A, Casale R, Strizzi CT, Romagnoli J, Boggi U, Urbani A,
Tshomba Y, Grandaliano G. A Consensus Transcriptomic Signature of Renal Ischemia–Reperfusion
Injury. *Int. J. Mol. Sci.* 2026, 27, 11098. https://doi.org/10.3390/ijms272311098

The results reported in the article correspond to version v1.3.0 of this repository.

## Licence

Code: MIT. Results, figures and this README: CC BY 4.0. See `LICENSE`.
