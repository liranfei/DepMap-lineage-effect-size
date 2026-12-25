# Significance tracks lineage size, but effect size predicts which cancer lineage dependencies replicate

Analysis code, intermediate results, figures and supplementary tables for the manuscript of the same title (Ranfei Li and Kamarul Zaman Bin Zarkasi, Universiti Sains Malaysia). The analysis uses DepMap 26Q1 (1,192 cancer cell lines, 467,091 gene–lineage tests) and prioritises 94 gene–lineage pairs. `run_all.sh` reproduces every number, table and figure from the public input files listed below.

## Manuscript figures and tables

`src/make_supplementary_package.py` writes all figures and supplementary tables under their manuscript names to `figures/genome_biology/`. The analysis scripts write them under working names, as follows.

| Manuscript | Working file | Script |
|---|---|---|
| Figure 1 | `figures/GB_Fig1.tif` | `src/figs_gb_fig1.py` |
| Figure 2 | `figures/Fig6.tif` | `src/figs_batch2.py` |
| Figure 3 | `figures/Fig12.tif` | `src/figs_sanger_disjoint.py` |
| Figure 4 | `figures/Fig13.tif` | `src/figs_snap23.py` |
| Supplementary Fig. 1 | `figures/workflow_overview.tif` | `src/make_workflow.py` |
| Supplementary Figs. 2–4 | `figures/Fig2.tif`, `Fig4.tif`, `Fig5.tif` | `src/figs_batch1.py` |
| Supplementary Figs. 5, 6 | `figures/S1_Fig.tif`, `S2_Fig.tif` | `src/figs_supp.py` |
| Supplementary Fig. 7 | `figures/Fig7.tif` | `src/figs_batch2.py` |
| Supplementary Figs. 8–10 | `figures/S3_Fig.tif`, `S4_Fig.tif`, `S5_Fig.tif` | `src/figs_supp.py` |
| Supplementary Figs. 11–13 | `figures/Fig8.tif`, `Fig9.tif`, `Fig10.tif` | `src/figs_batch2.py` |
| Supplementary Fig. 14 | `figures/Fig11.tif` | `src/figs_crossrelease.py` |
| Supplementary Tables 1, 2, 4, 6–8, 10, 12, 13 | `figures/supporting_information/S1, S2, S3, S4–S6, S8, S9, S10_Table.xlsx` | `src/make_tables*.py` |
| Supplementary Table 3 | `results/S12_Table.xlsx` | `src/make_table_s12.py` |
| Supplementary Table 5 | `results/S13_Table.xlsx` | `src/nextgen_check.py` |
| Supplementary Table 9 | `figures/supporting_information/S7_Table.xlsx` | `src/figs_sanger_disjoint.py` |
| Supplementary Table 11 | written from `results/benchmark_metrics_summary.json` | `src/make_supplementary_package.py` |
| Supplementary Table 14 | `results/S11_Table.xlsx` | `src/make_table_s11.py` |
| Supplementary Table 15 | `results/S14_Table.xlsx` | `src/make_table_s14.py` |

Table 1 of the manuscript lists the 15 pairs with the most negative selectivity in `results/final_targets.csv` (Supplementary Table 2); Table 2 summarises results given in the supplementary tables and in the JSON summaries in `results/`. The criteria of the SNAP23 and FERMT2 checks are in `prespecified_plan_snap23.md` and `prespecified_plan_fermt2.md`.

## Analysis in brief

1. Merge DepMap 26Q1 `CRISPRGeneEffect` (saved as `gene_effect.csv`) with `Model.csv` on ModelID (all 1,208 IDs must match); remove models with `OncotreePrimaryDisease == "Non-Cancerous"`.
2. Lineage = `OncotreeLineage`; lineages with at least 5 cancer cell lines are eligible (26).
3. For every gene (18,531) and eligible lineage: one-sided Mann-Whitney U test (target lineage lower than all other cancer lines; asymptotic, tie and continuity corrected); missing values removed per gene; at least 5 non-missing target values (467,091 tests).
4. Benjamini-Hochberg over all tests; candidate pairs have q < 0.05, target median Chronos < -1 and selectivity (target median minus the median of all other cancer cell lines, pooled) < -0.5 (94 pairs, 58 genes, 21 lineages).
5. Permutation test (1,000 label shuffles, complete procedure repeated), sensitivity analyses, genotype, TCGA, enrichment, batch/library, co-dependency and other analyses (see `src/`).
6. Replication in Sanger Project Score screens with the two data sets separated (`src/sanger_disjoint.py`): the 26Q1 `CRISPRGeneEffect` matrix is estimated from the combined Broad (Avana) and Sanger (KY) screens, so for the 314 cancer lines with a KY screen the 26Q1 values are partly derived from the Project Score data. Candidates are therefore re-derived from the 856 lines that have no KY screen (identified from `ScreenSequenceMap.csv`) and do not derive from the same patient (`PatientID` in `Model.csv`) as any Project Score model, and tested in the Project Score data, which then share no screens, models or patients with the discovery data. `src/independent_sanger.py` writes the Project Score test statistics used by this comparison.

## Reproducing the results

The four unmodified Figshare source files belong in `results/nextgen_figshare/` and are intentionally excluded from Git. Download the files `README.txt`, `model_metadata.csv`, `next_gen_dependency_lineage_tests.csv` and `organoids_vs_2d_gene_dependency_tests_full.csv` from [Neiswender et al. Figshare](https://doi.org/10.6084/m9.figshare.29472362). Download `screen_gene_effect.csv` and `screen_metadata.csv` from the DepMap portal release [NextGen Model Manuscript 2026](https://depmap.org/portal/data_page/?tab=allData&releasename=NextGen+Model+Manuscript+2026), and set `NEXTGEN_SCREEN_DIR` to their directory. Their exact SHA-256 hashes are listed in `checksums/input_files_sha256.txt`.

The manuscript also cites `paralog_dependency_tests_full.csv` from the same Neiswender et al. Figshare record for the reported SNAP25 correlation (r = 0.32). That value is taken from the published table, not calculated by this repository's scripts. This file is therefore a cited source rather than an input to the reproducible pipeline and is not in the input checksum list.

Requirements: Python 3.13 (tested), packages with pinned versions in `requirements.txt`; internet access for the Enrichr gene-set libraries (GO Biological Process 2023, KEGG 2021).

Input data (not included; public): download from the DepMap portal (release DepMap Public 26Q1) the files `CRISPRGeneEffect.csv` (rename to `gene_effect.csv`), `Model.csv`, `ScreenSequenceMap.csv`, `CRISPRInferredCommonEssentials.csv`, `OmicsSomaticMutations.csv` and `OmicsExpressionTPMLogp1HumanProteinCodingGenesStranded.csv`, and from the UCSC Xena GDC hub the files `TCGA-KIRC.star_counts.tsv.gz`, `TCGA-KIRC.survival.tsv.gz`, `TCGA-PAAD.star_counts.tsv.gz` and `TCGA-PAAD.survival.tsv.gz` (unzipped). SHA-256 checksums of the files that were used are in `checksums/input_files_sha256.txt`; they could not be compared with official checksums. Optional (comparison with the earlier release): `CRISPR_gene_effect.csv` of DepMap 22Q1 from figshare (https://doi.org/10.6084/m9.figshare.19139906.v1, file id 34008491), placed in a folder given as `DEPMAP22_DIR`. Optional (comparison with independent Sanger screens): `gene_effect.csv` of "Project Score Chronos" from figshare (https://doi.org/10.6084/m9.figshare.14461980.v2, file id 28340607), placed in a folder given as `SANGER_DIR`; `annotate_lit_drug.py` queries PubMed and DGIdb online (results depend on the query date; the versions used in the paper are in `results/`). Optional (orthogonal RNAi check): `D2_combined_gene_dep_scores.csv` of "DEMETER2 data" from figshare (https://doi.org/10.6084/m9.figshare.6025238, file id 13515395; identical in versions 5 and 6; `sample_info.csv` is not needed), placed in a folder given as `RNAI_DIR`. Optional (adjusted survival models, progression-free interval): `Survival_SupplementalTable_S1_20171025_xena_sp` from the UCSC Xena TCGA Pan-Cancer Atlas hub (https://pancanatlas.xenahubs.net/download/Survival_SupplementalTable_S1_20171025_xena_sp), path given as `TCGA_CDR`. Optional (curated pancreatic ductal adenocarcinoma samples): Table S1 of Raphael et al., Cancer Cell 2017 (`NIHMS898701-supplement-2.xlsx` from https://pmc.ncbi.nlm.nih.gov/articles/PMC5964983/), path given as `PAAD_S1`. The PubMed and DGIdb annotation is re-queried only with `RUN_ANNOTATION=1`; otherwise the stored `results/annotation_*` files are used. The IntOGen driver-gene table (downloaded 27 September 2026, 633 genes) is read from `DEPMAP_DIR/IntOGen-DriverGenes.tsv`. The Xena STAR counts are log2(count + 1) without between-sample normalisation; `part3_tcga_enrich.py` converts them back to counts and analyses log2(CPM + 1).

```bash
pip install -r requirements.txt
DEPMAP_DIR=/path/to/depmap_files TCGA_DIR=/path/to/xena_files \
  DEPMAP22_DIR=/path/to/22q1 SANGER_DIR=/path/to/project_score TCGA_CDR=/path/to/Survival_SupplementalTable_S1_20171025_xena_sp PAAD_S1=/path/to/NIHMS898701-supplement-2.xlsx \
  bash run_all.sh
```

For Supplementary Tables 3, 5 and 15, also set `RNAI_DIR` to the DEMETER2 file directory and `NEXTGEN_SCREEN_DIR` to the two per-screen files directory. Place the four Figshare files at `results/nextgen_figshare/` before running `run_all.sh`. These steps also require `DEPMAP22_DIR` and `SANGER_DIR`; Supplementary Table 3 uses the existing primary output and confidence tiers, and Supplementary Table 15 uses the RNAi and separated Project Score outputs.

Outputs are written to `results/` (tables, JSON summaries) and `figures/` (TIFF files and supporting tables). On a laptop the main analysis takes roughly 5 minutes, each of the five permutation schemes roughly 10 minutes, and the complete run about 1 to 1.5 hours. `results/` in this repository contains the results reported in the manuscript.

## Files

| Path | Content |
|---|---|
| `src/run_pipeline.py` | merge, cohort, testing, BH, candidate selection |
| `src/genome_perm.py` | fast genome-wide permutation test (validated against `run_pipeline.py`) |
| `src/sens_primary.py`, `src/ttest_alt.py` | multiplicity, threshold, top-N, minimum-n sensitivity; Student t-test screen |
| `src/hodges_lehmann.py` | exact Hodges-Lehmann sensitivity analysis of all significant pairs; fixed and post hoc matched thresholds |
| `src/threshold_test.py`, `src/make_table_s12.py` | formal threshold tests (Supplementary Table 3) |
| `src/nextgen_check.py`, `src/fermt2_validation.py`, `src/fermt2_followup.py`, `src/make_table_s14.py` | next-generation model comparison and FERMT2 checks (Supplementary Tables 5 and 15) |
| `src/part2_depmap.py`, `src/part3_tcga_enrich.py` | genotype, TP53-MDM2, batch/library, co-dependency, subsampling, subtypes; TCGA and enrichment |
| `src/cross_check.py` | second implementation of the downstream analyses |
| `src/sanger_disjoint.py`, `src/figs_sanger_disjoint.py` | separated Broad/Sanger replication (Figure 3, Supplementary Table 9) |
| `src/patient_one_model.py` | primary procedure with one model per patient (41 patients contribute 87 models) |
| `src/checks_welch_batch_spline.py` | Welch t-tests, permutation p for low-n pairs, batch-adjusted CIs, DCAF7 coverage, TCGA spline and median-of-ratios sensitivity |
| `src/kirc_paired.py` | HNF1B in TCGA-KIRC tumour versus normal samples of the same patients (Wilcoxon signed-rank) |
| `src/paad_pdac_subset.py` | KRAS expression and survival in the 150 curated PDAC samples (Table S1 of Raphael et al. 2017; set `PAAD_S1`) |
| `src/cross_release_decomp.py` | 22Q1 versus 26Q1 on the same 1,036 lines: composition versus data/processing |
| `src/checks_coverage_lineage_size.py` | partially measured candidate genes (libraries), co-dependency after removing lineage-by-growth-pattern means |
| `src/checks_tp53_splithalf.py`, `src/ph_check.py` | MDM2 in TP53 wild-type lines, matched null for co-dependency, split-half reference correlation, BH over pairs for growth-adjusted models; proportional-hazards tests of the TCGA Cox models |
| `src/checks_codependency_enrichment.py` | within-lineage co-dependency, restricted enrichment background, HNF1B/PAX8 in renal cell carcinoma lines, subsampling at the BH threshold |
| `src/effect_vs_significance.py` | effect size and discovery significance as joint predictors of replication (logistic models) |
| `src/figlib.py`, `src/figs_*.py`, `src/make_workflow.py`, `src/make_tables*.py` | figures and supplementary tables |
| `src/make_supplementary_package.py` | figures and supplementary tables in the manuscript numbering (`figures/genome_biology/`) |
| `results/` | result tables (`all_tests.csv.gz` contains all 467,091 tests) |
| `checksums/` | SHA-256 checksums of input files |

## License

MIT (see `LICENSE`).
