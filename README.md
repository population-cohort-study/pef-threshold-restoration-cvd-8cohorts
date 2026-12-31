# Peak expiratory flow, two-wave threshold restoration, and trajectories around first reported cardiovascular disease: pooled analysis of eight international cohorts

Lunwei Yang¹, Fengyan Huang², Chuning Zeng³, Xiaoying Zhong⁴*

¹ Department of Traditional Chinese Medicine, Children's Hospital of Chongqing Medical University, National Clinical Research Center for Children and Adolescents' Health and Diseases, Ministry of Education Key Laboratory of Child Development and Disorders, Chongqing, China.

² The Second Clinical College of Guangzhou University of Chinese Medicine, Guangzhou, China.

³ The First Clinical College of Guangzhou University of Chinese Medicine, Guangzhou, China.

⁴ Department of Internal Medicine, Chongqing Nanan District Traditional Chinese and Western Medicine Hospital, Chongqing 400061, China.

*Correspondence: Xiaoying Zhong (zhongxy119@163.com)

## Study overview

How does low peak expiratory flow (PEF) relate to cardiovascular disease (CVD)? The analyses compare PEF with spirometry, examine subsequent CVD risk when PEF returns to at least 80% predicted at reassessment, and align repeated PEF measurements around the first reported CVD diagnosis.

The primary population included **158,116 adults aged 40 years or older across 8 cohorts in 24 countries**. The primary and spirometric samples overlapped by 89,076 people. Counting the 3,087 additional calibration participants once gives **161,203 unique adults**.

| Analysis | Studies | Sample and follow-up |
| --- | --- | --- |
| Spirometric calibration | ELSA, UKHLS, NHANES, KNHANES, LASI | 92,163 adults with measured FEV₁/FVC |
| Incident CVD | CHARLS, ELSA, HRS, SHARE, UKHLS | 80,204 adults, 725,635 person-years and 16,158 events |
| Two-wave reassessment | CHARLS, ELSA, HRS, SHARE | 40,263 adults and 7,485 events after the landmark |
| Discontinuous trajectories | CHARLS, ELSA, HRS, SHARE | 54,702 participants and 135,284 visits in the full panel. The matched analysis included 12,899 pairs. |
| US mortality linkage | NHANES | 6,288 adults free of CVD at entry |

## Repository structure

```text
pef-threshold-restoration-cvd-8cohorts/
├── scripts/
│   ├── 01_clean_harmonize_8cohorts.R
│   ├── 02_primary_positive_verification.R
│   ├── 03_audit_clean_and_results.R
│   ├── 04_render_ejpc_figures.R
│   ├── 05_verify_ejpc_figures.R
│   └── run_all_analyses.R
├── docs/
│   └── Cohort_Public_Codebook_Mapping.md
├── CITATION.cff
├── LICENSE
├── .gitignore
└── README.md
```

## Data access and governance

**No individual-level microdata are distributed.** Obtain access from each study under its registration, consent and data-use conditions. The [codebook and extract guide](docs/Cohort_Public_Codebook_Mapping.md) describes the required column names, joins, units, questionnaire routing and dictionary checks. The scripts start from locally prepared extracts. They do not download the source files.

Keep the data, linkage keys, archives, intermediate files and logs in an approved private workspace. The repository permits only the listed code and documentation by default. Review changes before committing and keep all restricted files out of version control.

Use the releases below to prepare the study extracts. The [Gateway to Global Aging Data](https://g2aging.org/harmonized-data/get-data) documents access to the harmonized files and their creation code. Check the edition before joining any supplements.

| Study | Official access and release used |
| --- | --- |
| CHARLS | [Peking University](https://charls.pku.edu.cn/en/) and [Wave 5 release](https://charls.pku.edu.cn/en/info/1190/1331.htm). Harmonized CHARLS Version D, Waves 1–4, 2011 and 2015 blood data, Wave 5 (2020) and the 2021–2023 health and interview modules. |
| ELSA | [English Longitudinal Study of Ageing](https://www.elsa-project.ac.uk/post/new-edition-of-elsa-wave-11-dataset-now-available), UK Data Service [SN 5050](https://datacatalogue.ukdataservice.ac.uk/studies/study/5050). Harmonised ELSA Version H (Waves 1–10), nurse visits at Waves 2, 4, 6 and 11, and Wave 11 interview and derived files. |
| HRS | [University of Michigan HRS Data Portal](https://hrsdata.isr.umich.edu/) and [RAND products](https://hrsdata.isr.umich.edu/data-products/rand). RAND HRS Longitudinal File 1992–2022 Version 2, RAND HRS Fat Files 2006–2022, Harmonized HRS Version D, cross-wave dried blood spot C-reactive protein and 2016 Venous Blood Study Version 3. |
| SHARE | [SHARE-ERIC releases](https://share-eric.eu/data/data-documentation/share-data-releases). Harmonized SHARE Version G, Release 9.0.0 (Waves 2 and 4–9) and Wave 6 dried blood spot releases 1.0.0 and 2.0.0. See identifiers below. |
| UKHLS | Understanding Society, UK Data Service [SN 6614](https://datacatalogue.ukdataservice.ac.uk/studies/study/6614), Waves 1–16 ([10.5255/UKDA-SN-6614-23](https://doi.org/10.5255/UKDA-SN-6614-23)), and [SN 7251](https://datacatalogue.ukdataservice.ac.uk/studies/study/7251), nurse assessments at Waves 2–3 ([10.5255/UKDA-SN-7251-6](https://doi.org/10.5255/UKDA-SN-7251-6)), including the [serum proteomics files](https://doc.ukdataservice.ac.uk/doc/7251/mrdoc/pdf/7251_proteomics_user_guide.pdf#page=9). |
| NHANES | [CDC/NCHS survey files](https://wwwn.cdc.gov/nchs/nhanes/) for 2007–2008, 2009–2010 and 2011–2012 with [public-use linked mortality through 2019, 10.15620/cdc:117142](https://data.cdc.gov/National-Center-for-Health-Statistics/Public-Use-Linked-Mortality-Files/r9nv-zxge/about_data). |
| KNHANES | [Korea Disease Control and Prevention Agency (KDCA)](https://knhanes.kdca.go.kr/knhanes/main.do). Annual integrated examination and interview files for 2014–2019. |
| LASI | [International Institute for Population Sciences (IIPS)](https://www.iipsindia.ac.in/content/LASI-data) and [Gateway](https://g2aging.org/harmonized-data/get-data). Wave 1, Harmonized LASI Version A.3 and Wave 1 spirometry, 2026 v2. |

[SHARE wave identifiers](https://share-eric.eu/data/data-access/citation-requirements) for Release 9.0.0 include [10.6103/SHARE.w2.900](https://doi.org/10.6103/SHARE.w2.900), [10.6103/SHARE.w4.900](https://doi.org/10.6103/SHARE.w4.900), [10.6103/SHARE.w5.900](https://doi.org/10.6103/SHARE.w5.900), [10.6103/SHARE.w6.900](https://doi.org/10.6103/SHARE.w6.900), [10.6103/SHARE.w7.900](https://doi.org/10.6103/SHARE.w7.900), [10.6103/SHARE.w8.900](https://doi.org/10.6103/SHARE.w8.900), [10.6103/SHARE.w9.900](https://doi.org/10.6103/SHARE.w9.900). The two Wave 6 dried blood spot identifiers are [10.6103/SHARE.w6.DBS.100](https://doi.org/10.6103/SHARE.w6.DBS.100) and [10.6103/SHARE.w6.DBS.200](https://doi.org/10.6103/SHARE.w6.DBS.200).

## Software requirements

Use **R 4.5.1** with a UTF-8 locale. Install the following packages in a library available to `Rscript --vanilla`. Base R supplies `grid`, `parallel`, `splines` and `tools`.

```r
install.packages(c(
  "data.table", "survival", "mice", "metafor", "lme4", "digest",
  "jsonlite", "ragg", "systemfonts", "jpeg", "pdftools"
), repos = "https://cloud.r-project.org")
```

For the figures, enable Cairo PDF support, install Arial (regular, bold and italic), and use a Poppler build with text extraction and rendering. Make the `qpdf` executable available on `PATH`. The rendering script uses its JSON export and update options. The reference environment used Windows, a UTF-8 locale and `qpdf` 11.9.1. On Windows, the Rtools `usr/bin` directory can provide this executable. Fonts and package versions can affect graphic metrics and numerical output.

## Step-by-step reproduction

1. Work in a private checkout of the repository. Obtain the eight source releases and prepare the [18 extract folders and their metadata](docs/Cohort_Public_Codebook_Mapping.md#input-file-and-header-inventory) under `data_raw/`. Keep the corresponding 18 source ZIP archives directly under `website_originals/`. Both directories are local inputs. Retain the original unfiltered rosters and missing-value codes.
2. Check `Rscript --version` and `qpdf --version`. Start with a clean output area. The model fits use multiple worker processes and cache intermediate results. Use a fresh private working copy if releases or model inputs change.
3. From the repository root, run the five stages in order with one command.

```sh
Rscript --vanilla scripts/run_all_analyses.R
```

The entry point checks dependencies and input directories, uses C collation, and sets OpenMP, OpenBLAS and MKL thread counts to one per process. Each stage runs in a separate R session. A failed stage stops the sequence and returns its exit status. The model script uses seed `20261230`, 20 imputations with 10 iterations and 200 bootstrap replicates.

To run the same stages individually, start at the repository root and check each exit status before continuing.

```sh
Rscript --vanilla scripts/01_clean_harmonize_8cohorts.R
Rscript --vanilla scripts/02_primary_positive_verification.R
Rscript --vanilla scripts/03_audit_clean_and_results.R
Rscript --vanilla scripts/04_render_ejpc_figures.R
Rscript --vanilla scripts/05_verify_ejpc_figures.R
```

| Stage | Result to check |
| --- | --- |
| 01 · Harmonization | Eight analytic CSV files in `data_clean/`, descriptive outputs and a private input manifest. |
| 02 · Statistical models | Aggregate estimates, diagnostics, table exports, plotting coordinates and a combined archive in `results/`. |
| 03 · Audit | Input integrity, sample definitions, model consistency and an output manifest in `internal_audit/`. Resolve any failure before plotting. |
| 04 · Rendering | Eleven PDF/JPEG pairs in `figures/` and the corresponding layout measurements. |
| 05 · Figure verification | Checks of dimensions, density, text, source values, fonts and colours for all 22 files. |

The checks are specific to the study releases, including expected sample counts. If an assertion fails, check wave coverage, linkage, units, survey weights and dictionary labels against the [mapping guide](docs/Cohort_Public_Codebook_Mapping.md). Keep `data_clean/` and `internal_audit/` private because they can contain person-level records.

## Figure files index

Script 04 writes a vector PDF (`.pdf`) and a 400 dpi JPEG (`.jpg`) for each stem in `figures/`. Script 05 checks all 22 files. Dimensions are width × height.

| File stem | Size (mm) | What the figure shows |
| --- | --- | --- |
| `Graphical_Abstract` | 180 × 125 | Cohorts, spirometric calibration, incident cardiovascular disease (CVD), peak expiratory flow (PEF) threshold restoration and matched trajectories. |
| `Fig1` | 183 × 185 | Preserved FEV₁/FVC by PEF category, the spline association with incident CVD and cumulative incidence with numbers at risk. |
| `Fig2` | 183 × 198 | Four transitions across 80% predicted PEF, post-reassessment incidence and hazard ratios for restoration relative to persistent impairment. |
| `Fig3` | 183 × 190 | Matched PEF trajectories in L/min and percent predicted, the step at first reported CVD and differences in slope change. |
| `FigS1` | 183 × 178 | Participant flow and overlap between analytic samples. |
| `FigS2` | 183 × 130 | Cohort- and sex-specific reference PEF by age at fixed illustrative heights. |
| `FigS3` | 183 × 200 | Cohort and pooled estimates, endpoint contrasts and sensitivity to spirometric criteria. |
| `FigS4` | 183 × 198 | Standardised 10-year risks, C-reactive protein, cystatin C and exploratory serum protein associations. |
| `FigS5` | 183 × 205 | Sensitivity of incident CVD estimates to cohort omission, competing deaths and follow-up restrictions. |
| `FigS6` | 183 × 185 | Subgroup estimates and multiplicative and additive interactions. |
| `FigS7` | 183 × 185 | Three prediction comparisons for discrimination and reclassification, plus E-values for sensitivity to unmeasured confounding. |

## Statistical output index

Scripts 01 and 02 produce 38 aggregate CSV files and `Source_Results.json` under `results/`. The first table lists the 15 manuscript table exports. The second identifies the underlying estimates, plot coordinates and supporting checks. **GA** denotes the graphical abstract. Figure numbers identify plotting inputs unless marked **check** (validation) or **context** (supporting analysis). A dash indicates no direct use in a figure.

| Export | Table | Content | Figures |
| --- | --- | --- | --- |
| `table1_baseline_by_pef_cat4.csv` | 1 | Baseline characteristics by PEF category | — |
| `table2_incident_cvd.csv` | 2 | Adjusted hazards for composite CVD and its components | GA, S1, S3 |
| `table3_landmark_cvd.csv` | 3 | Post-reassessment hazards by two-wave PEF category | GA, 2, S1 |
| `table_s1_variable_provenance_8cohorts.csv` | S1 | Source releases, fields, units and coding rules | — |
| `table_s2_missingness_audit_8cohorts.csv` | S2 | Missingness by variable, cohort and analytic sample | — |
| `table_s3_cohort_overview_8cohorts.csv` | S3 | Cohort denominators, follow-up and events | GA, S1 |
| `table_s4_spirometry.csv` | S4 | Spirometric calibration by fixed ratio and lower limit of normal | — |
| `table_s5_cohort_estimates.csv` | S5 | Cohort-specific associations | — |
| `table_s6_imputation.csv` | S6 | Observed and imputed values and diagnostics | — |
| `table_s7_trajectories.csv` | S7 | Trajectory steps and slopes across models | S1, GA and 3 (check) |
| `table_s8_standardized_risks.csv` | S8 | Standardised risks and contrasts under alternative PEF scenarios | S4 (check) |
| `table_s9_biomarkers_mediation_olink.csv` | S9 | Biomarkers, risk decomposition and serum proteins | S4 (check) |
| `table_s10_sensitivity.csv` | S10 | Sensitivity analyses S1–S17 | S3, S5 |
| `table_s11_interaction.csv` | S11 | Subgroup estimates and interaction measures | — |
| `table_s12_prediction_evalues.csv` | S12 | Prediction, including the entry-only sensitivity analysis, and E-values | GA, S7 |

| Export | Content | Related tables or methods | Figures |
| --- | --- | --- | --- |
| `cohort_flow.csv` | Eligibility and successive sample counts | S3 | GA, S1, 1 (check) |
| `country_and_denominator_summary.csv` | Countries, overlap and unique participant counts | S3 | GA, S1 |
| `pef_reference_equations_8cohorts.csv` | Age, age-squared and height coefficients and residual variation by cohort and sex | Supplementary Methods S2 | S2 |
| `spirometry_calibration_summary.csv` | Counts and percentages by PEF category and ratio criterion | S4 | GA, 1 |
| `mice_diagnostics_summary.csv` | Multiple-imputation diagnostics | S6 | — |
| `pillar1_survival_meta.csv` | Survival and prevalence models, pooled estimates and heterogeneity | 2, S5 | S3 |
| `pillar2_landmark_evolution.csv` | Cohort and pooled landmark estimates | 3, S5 | GA, 2 |
| `pillar3_discontinuous_trajectory.csv` | Case-only and matched trajectory coefficients | S7 | GA, 3, S1 (check) |
| `pillar4_gformula_and_proteomics.csv` | Risk scenarios, biomarker associations and decomposition | S8, S9 | S4 |
| `sensitivity_analyses_suite.csv` | Numerical estimates underlying the sensitivity panels | S10 | S3, S5 (via Table S10) |
| `subgroup_and_interaction_suite.csv` | Subgroup hazard ratios and interaction statistics | S11 | S6 |
| `clinical_prediction_and_evalues.csv` | Prediction metrics, uncertainty and E-values | S12 | GA, S7 |
| `figure_rcs_curve.csv` | Restricted cubic spline hazard ratios relative to 100% predicted PEF | 2 | GA, 1 |
| `rcs_tests.csv` | Spline knots and tests of association and nonlinearity | 2 | 1 |
| `figure_km_curves_and_risktable.csv` | Kaplan–Meier curves, risk sets and transition counts | 2, 3 | GA, 1, 2 |
| `figure_trajectory_curve_data.csv` | Fitted PEF around the first report or matched index | S7 | GA, 3 |
| `hf_cell_counts.csv` | Heart failure events and person-time by PEF category | 2, S10 | S3 (context) |
| `hrs_hf_verification_summary.csv` | HRS heart failure reports by wave and covariate availability | 2, S10 (analysis S15) | — |
| `nhanes_spirometry_quality_by_cycle.csv` | NHANES paired spirometry grades and eligibility by cycle | S4, S10 (analyses S8 and S14) | S3 (context) |
| `trajectory_support_counts.csv` | Visit coverage and matched pairs spanning the report | S7 | 3 (context) |
| `trajectory_yearly_support.csv` | Participants and visits by year relative to the index | S7 | 3 (context) |
| `ukhls_olink_qc_summary.csv` | UKHLS serum protein sample failures and detection limits | S9 | S4 (context) |
| `ukhls_wave10_four_way_audit.csv` | UKHLS Wave 10 lifetime and interval report reconciliation | S10 (analysis S12) | — |
| `Source_Results.json` | All 38 aggregate exports keyed by file stem, model settings and display metadata | 1–3, S1–S12 | All (metadata and checks) |

## Citation and license

[CITATION.cff](CITATION.cff) provides the authors and citation metadata. The scripts and documentation are distributed under the [MIT License](LICENSE). Each cohort retains its own terms for access, use and redistribution of data.
