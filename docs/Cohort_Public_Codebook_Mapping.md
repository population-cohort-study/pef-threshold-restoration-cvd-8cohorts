# Cohort public codebook and extract mapping

This guide describes the local input files for the [five analysis scripts](../scripts/). It contains field names, release identifiers and coding rules. All participant records, linkage files and dictionary files stay with the authorised researcher.

1. Obtain the [study releases](#study-releases) and keep copies of the source archives in a private workspace.
2. Apply the [shared conventions](#shared-conventions) and [study-specific rules](#study-specific-rules) when assembling the extracts. Do not preselect the analytic samples.
3. Prepare the [metadata](#metadata-and-provenance) and check the [input file and header inventory](#input-file-and-header-inventory) before following the [run instructions](../README.md#step-by-step-reproduction).

## Study releases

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

## Shared conventions

**Linkage.** Read all person keys as character strings, trim surrounding whitespace, remove a trailing `.0` or longer all-zero decimal suffix and retain leading zeros, letters and punctuation. Use the study's documented cross-wave person key or linkage file before renaming it for the extract. Never join by row position or a household key alone. The first field of each wide CHARLS, ELSA, HRS or SHARE extract is the person key. Retain key uniqueness within each extract and verify the intended overlap before joining. A participant can have at most one row per study and wave after reshaping. All joins are within a study.

| Study | Extract key | Peak expiratory flow (PEF) conversion to L/min | Analysis role |
| --- | --- | --- | --- |
| CHARLS | `merge_id` | `R1PUFF`–`R3PUFF` in L/min | Incidence, reassessment and trajectories |
| ELSA | `merge_id` | Waves 2 and 4 in L/min, Waves 6 and 11 in L/s × 60 | Incidence, reassessment, trajectories and calibration |
| HRS | `hrs_person_id` | `r8puff`–`r14puff` in L/min | Incidence, reassessment and trajectories |
| SHARE | `merge_id` | `r2puff`, `r4puff`, `r6puff` in L/min | Incidence, reassessment and trajectories |
| UKHLS | `pidp` with nurse `wave` check | `htpef` in L/s × 60 | Incidence and calibration |
| NHANES | `SEQN` and `NHANES__CYCLE` | `SPXNPEF` in mL/s × 0.06 | Mortality, calibration and prevalence |
| KNHANES | `ID`, retaining `year` | `HE_pef` in L/s × 60 | Calibration and prevalence |
| LASI | `merge_id`, `merge_scope` equal to `person` | `pef` in L/s × 60 | Calibration and prevalence |

**Units and response codes.** Supply native measurements. Script 01 applies the conversions above. It converts harmonized heights below 3 from metres to centimetres, then retains height 115–220 cm, PEF 40–1,100 L/min, body mass index 12–70 kg/m² and systolic pressure 50–300 mmHg. Keep structural skips, refusals and unknown diagnoses distinct. Use empty fields for genuine missing values and preserve the study's numeric codes where the rules below depend on them. In wave patterns, replace `w` with the wave number and preserve case as shown in the inventory.

**Eligibility and calibration.** The main analysis requires age at least 40, valid percent predicted PEF and a negative respiratory history using the available diagnoses in each study. For each cohort and sex, fit PEF on age, age squared and height in never smokers aged 40–85 at entry without lung disease or cardiovascular disease (CVD). Apply that equation to the observed ages. Retain `100 × measured PEF / predicted PEF` from 10% to 220%. Categories are <60%, 60% to <80%, 80% to <100% and ≥100%. Calibration requires known CVD status and a valid pre-bronchodilator ratio of forced expiratory volume in 1 s to forced vital capacity (FEV₁/FVC). Use fractions in (0, 1]. The fixed criterion for a preserved ratio is FEV₁/FVC ≥0.70. Script 01 also estimates a lower limit of normal.

**Outcomes and timing.** Evaluate heart disease and stroke separately using the source questions below. A positive on either component gives a positive composite. Two negatives give a negative. Other combinations remain unresolved. Enter the incident cohort free of CVD and use the first subsequent positive with a valid follow-up time. In the absence of a report, script 01 uses available death time for the composite, then the last assessable interview. Component analyses have their own assessment windows. Death timing is available for CHARLS, HRS and SHARE. The US mortality linkage is a separate analysis.

At reassessment, retain a valid repeat measurement, negative respiratory and CVD history through that visit, and subsequent follow-up. Classify the four combinations of below or at least 80% predicted at the two visits. Restoration means <80% followed by ≥80%. For trajectories retain at least two eligible PEF measurements, including measurements after the first report when available. Control follow-up ends at the last CVD assessment.

**Composite fields.** The early CHARLS and ELSA extracts supply composite indicators in addition to the harmonized components. The rules below describe how scripts 01 and 03 reconstruct and reconcile them. Retain any original composite flags when preparing the files. The upstream export procedure for early waves is outside this repository. For late CHARLS and ELSA Wave 11, the scripts check reconstructed values against the supplied columns, including missingness.

## Study-specific rules

### CHARLS — China Health and Retirement Longitudinal Study

Use Harmonized CHARLS Version D for Waves 1–4, the 2011 and 2015 blood releases, and the 2020–2023 survey files (`Sample_Infor.dta` and `Health_Status_and_Functioning.dta`). Put the stable person key in `merge_id` in all three extracts. Join `CHARLS_supp` and `CHARLS_supp2` to the main file by this key, retaining its full roster. The asthma supplement must cover everyone with age, peak flow or lung history recorded at Waves 1–4.

**Entry and measurements.** Entry is Wave 1. Use `R1PUFF` through `R3PUFF` in L/min, with Wave 2 for reassessment. The extra `PEF_w1` through `PEF_w3` fields do not drive the analysis. Match `RwMHEIGHT`, `RwMBMI` and `RwSYSTO` by wave. Read age and interview year from `RwAGEY` and `RwIWY`. Use `RAGENDER`, `RAEDUCL`, current and ever smoking (`RwSMOKEN`, `RwSMOKEV`), hypertension (`RwHIBPE`) and diabetes (`RwDIABE`). A 1 on either `RwVGACT_C` or `RwMDACT_C` indicates activity. Inactivity requires both responses. Take `newcrp` and `cystatinc` from `Blood_20140429.dta` at Wave 1 and `bl_crp` and `bl_cysc` from `Blood.dta` at Wave 3.

**Respiratory history.** Use `DA007_5_` for chronic lung disease (`RwLUNGE`) and `DA007_14_` for asthma (`RwASTHMAE` in `CHARLS_supp`). At Waves 1–4 both harmonized responses must be 0 to establish a negative history. Either 1 establishes disease. Other combinations remain unknown. Keep the chronic lung item separately for the sensitivity analysis.

**CVD history.** For Waves 1–4, use `RwHEARTE` and `RwSTROKE` to construct `CVD_w1` through `CVD_w4`. In both CHARLS and ELSA, the cleaner recomputes the composite from harmonized components. The supplied composite fills unresolved results and a supplied 1 takes precedence. Preserve the components separately for endpoint-specific models.

**Late reports.** Keep the derived composites in the main file and the questionnaire responses in `CHARLS_supp2`. The Wave 5 items are DA003/DA002 and the Wave 6 items are DA011/DA012. Strip the terminal underscore of each raw item name and append the year suffix for the Wave 6 interviews. For example, the Wave 5 source name `da003_7_` becomes `da003_7`, and `da011_7_` becomes `da011_7_w6_2021` in the first Wave 6 extract. For each period, evaluate heart disease (`k = 7`) and stroke (`k = 8`) separately.

| Survey | Diagnosis | Comparison with earlier diagnosis | Composite in main file |
|---|---|---|---|
| Wave 5 | `da003_k` | `da002_k` | `CVD_w5` |
| Wave 6, 2021 | `da011_k_w6_2021` | `da012_k_w6_2021` | `CVD_w6_2021` |
| Wave 6, 2022 | `da011_k_w6_2022` | `da012_k_w6_2022` | `CVD_w6_2022` |
| Wave 6, 2023 | `da011_k_w6_2023` | `da012_k_w6_2023` | `CVD_w6_2023` |

A diagnosis of 1 or a comparison code of 1, 2 or 3 establishes disease. Otherwise, a diagnosis of 2 gives 0 and all other responses give missing. Combine the two components with the three-state OR. Scripts 01 and 03 check all four late composites, including missingness. Use positive `iyear` for Wave 5, falling back to 2020 for an observed composite. Keep the Wave 6 subrounds separate in chronological order. The single-visit sensitivity analysis uses positive `iyear_w6_2023` when available. Use `RADYEAR` for death. If absent, the first `RwIWSTAT` of 5 at Waves 2–4 assigns the corresponding reporting year of 2013, 2015 or 2018.

### ELSA — English Longitudinal Study of Ageing

Use Harmonised ELSA Version H (`gh_elsa_h.dta`, Waves 1–10), UK Data Service Study Number 5050 nurse measurements at Waves 2, 4, 6 and 11, and `wave_11_ifs_derived_variables.dta` and `wave_11_elsa_data_eul.dta`. Use `merge_id` for the same person in the main and `ELSA_supp` files. Every supplemental key must occur in the main file.

**Entry and measurements.** Enter at Wave 2 with `r2lunge` equal to 0. Reassess at Wave 4. Use `r2puff` and `r4puff` in L/min, filling invalid or absent measurements from `htpf` and `htpf_w4` respectively. The spirometer changed after Wave 4. Multiply `HTPEF` (Wave 6) and `htpef_w11` (Wave 11) by 60 to convert L/s to L/min. Calculate pre-bronchodilator FEV₁/FVC from `htfev` divided by `htfvc` with matching suffixes (none, `_w4`, `_w6`, `_w11`). The two maxima may come from different blows. Keep finite ratios above 0 and at most 1.

Use `ragender`, `raeducl` and available wave-specific `rwagey`, `rwmheight`, `rwmbmi`, `rwsysto`, `rwsmoken`, `rwsmokev`, `rwhibpe` and `rwdiabe`. Activity uses `rwvgactx_e` and `rwmdactx_e`, with a nonnegative frequency code at most 3 on either item indicating activity. Match `hscrp`, `hscrp_w4` and `hscrp_w6` to their nurse visits.

The four nurse source modules use the following peak flow fields. In the same modules, map `htfev`, `htfvc` and available `hscrp` to the matching wave suffixes in the inventory.

| Wave | Nurse file | Native PEF | Exported PEF |
| --- | --- | --- | --- |
| 2 | `wave_2_nurse_data_v2.dta` | `htpf` | `htpf` |
| 4 | `wave_4_nurse_data.dta` | `htpf` | `htpf_w4` |
| 6 | `wave_6_elsa_nurse_data_v2.dta` | `HTPEF` | `HTPEF` |
| 11 | `wave_11_elsa_nurse_data_eul.dta` | `htpef` | `htpef_w11` |

**Waves 2–10.** Construct `CVD_w2` through `CVD_w10` from `rwhearte` and `rwstroke`, setting the heart component to 1 when `rwconhrtfe` is 1. Retain the separate heart failure field. Date interviews with `rwiwy`. Interview status `rwiwstat` of 9 makes all four endpoints unknown. This analysis has no linked ELSA death endpoint.

**Wave 11.** Retain the two dates and all 22 questionnaire fields in `ELSA_supp`. Build `CVD_w11` in the main file from seven prior diagnoses, seven initial responses, six reviewed responses and two routing fields.

| Component | Prior | Initial | Reviewed |
|---|---|---|---|
| Angina | `hediacan` | `hediia2` | `hediiam2` |
| Myocardial infarction | `hediacmi` | `hediia3` | `hediiam3` |
| Heart failure | `hediachf` | `hediia4` | `hediiam4` |
| Heart murmur | `hediachm` | `hediia5` | `hediiam5` |
| Abnormal heart rhythm | `hediacah` | `hediia6` | `hediiam6` |
| Other heart disease | `hediacoh` | `hediia95` | See routing below |
| Stroke | `hediacst` | `hediia7` | `hediiam7` |

1. A prior 1 establishes disease even if the current interview is inconclusive. For new diagnoses and negative classification, script 01 requires `hediiam9` and `hediiam10` each to be −1 or 0.
2. A reviewed 1 establishes a new diagnosis. When the reviewed field is −1, use an initial 1. For other heart disease, `hediiam9` equal to −1 permits the initial response. There is no separate positive review code for that item.
3. After applying positives, script 01 assigns 0 for a valid route with prior −1 or 2 and an initial response of 0 or 1. Otherwise retain missing. Script 03 independently checks negative classification using a reviewed 0 or an unreviewed initial 0, with the same prior and routing requirements.
4. Combine the first six items using three-state OR, then combine that cardiac indicator with stroke. Retain heart failure separately. Both scripts compare the reconstructed composite with `CVD_w11`.

Use positive `iintdaty` first, then positive `intdaty`. With neither date, assign 2023 if CVD or valid peak flow was observed. Derive age from Wave 2 age plus elapsed years and use the latest valid measured height from Waves 8, 6, 4 and 2 in that order.

### HRS — Health and Retirement Study

Link the RAND HRS Longitudinal File 1992–2022 Version 2 (`randhrs1992_2022v2.dta`), Harmonized HRS Version D (`H_HRS_d.dta`), the 2006–2022 RAND HRS Fat Files, cross-wave dried blood spot C-reactive protein (CRP) and the 2016 Venous Blood Study Version 3. Export the same person key as `hrs_person_id` in `HRS` and `HRS_supp`. Retain main-file order and the full main roster. The cleaner checks that no unmatched main record has valid PEF and that every supplemental key links.

**Entry and measurements.** Enter at the first valid `r8puff` through `r14puff` in L/min. Reassess two waves later when available. Use `rwagey_e`, `rwiwendy`, `rasex` and `raeduc` (1 low, 2–4 middle, 5 high). Require `rwlunge` equal to 0 at entry and exclude any earlier positive lung history. Use measured `rwmheight`, `rwmbmi` and the first systolic pressure `rwsysto1`. Carry height forward, using the first later measurement for leading gaps. The restricted timing analysis uses only current and earlier height. Activity uses `rwvgactx` and `rwmdactx` with the same frequency threshold as ELSA.

**Intermittent covariates and biomarkers.** Supply `hibpe`, `diabe` and `smokev` at Waves 9, 11 and 13 and `r14smokev` through `HRS_supp`. Combine these with available even-wave fields in the main file. For each history take the most recent nonmissing value from Wave 8 through the current visit, searching backwards. Use the current `rwsmoken` for current smoking. Map `KXCRP_ADJ` through `PXCRP_ADJ` in `HRS_CRP_XWAVE.dta` to Waves 8–13 and `pcysc` in `vbs16v3.dta` to Wave 13.

**Outcomes and routing.** Use RAND `rwhearte` and `rwstroke` through Wave 16, counting a positive harmonized lifetime heart failure report (`r10conhrtfe` through `r15conhrtfe`) as heart disease. Exclude pre-entry positives from incident follow-up. Use `radyear` for death and assign 0.5 years for a later interview in the same calendar year as entry. The lifetime heart failure series ends at Wave 15. Preserve the following raw fields in lowercase in `HRS_supp`.

| Wave | RAND Fat File | Raw items | Purpose |
|---|---|---|---|
| 8 | `h06f4a.dta` | `KC048` | Past two years after a heart problem screen |
| 9 | `h08f3a.dta` | `LC048` | Past two years after a heart problem screen |
| 10 | `hd10f6a.dta` | `MC048`, `MC263` | Check lifetime reports and routing |
| 11–15 | `h12f3a.dta`, `h14f2b.dta`, `h16f2c.dta`, `h18f2b.dta`, `h20f1a.dta` | `NC048` through `RC048` and `NC263` through `RC263` | Continue checks in wave order |
| 16 | `h22f2a.dta` | `SC048`, `SC263` | Routing check only |

Keep 1 (yes), 5 (no), 8 (unknown), 9 (refused), negative codes and missing values distinct. The audit distinguishes an explicit no from both items being skipped after a negative heart history. A skip alone cannot establish absence. The raw-item sensitivity analysis excludes a Wave 8 or 9 entrant with `KC048` equal to 1 and a Wave 9 entrant with `LC048` equal to 1. For a Wave 8 entrant, `LC048` equal to 1 instead identifies a Wave 9 event. A harmonized 0 with `C263` equal to 8 or 9 and no explicit 5 on `C048` becomes unknown. A separate timing analysis starts at an eligible documented negative from Wave 10 onward, requiring no prior positive, lifetime heart failure equal to 0, a negative heart screen or `C263` equal to 5, and a subsequent assessment.

### SHARE — Survey of Health, Ageing and Retirement in Europe

Use Harmonized SHARE Version G (`GH_SHARE_g.dta`), SHARE Release 9.0.0 for Waves 2 and 4–9, and the Wave 6 dried blood spot files `sharew6_rel1-0-0_dbs.dta` and `sharew6_rel2-0-0_dbs.csv`. Keep the entire `merge_id` string when joining. The prefix may identify a language or sample within a country. Script 01 maps `Bf` and `Bn` to Belgium, `Cf`, `Cg` and `Ci` to Switzerland, `Ia`, `Ih` and `Ir` to Israel and `F1` to France. It checks the resulting codes against the independent numeric `country` field. Never reconstruct that field from the prefix.

**Entry and measurements.** Pair `r2puff`, `r4puff` and `r6puff` in L/min with `inw2`, `inw4` and `inw6` respectively. Accept a measurement only when the corresponding participation flag is 1. Enter at the first valid Wave 2 or 4 measurement. Use Wave 4 or 6 respectively for reassessment. Require a negative `rwlunge` at entry and no earlier positive. Use `rwheight` and `rwbmi`, `rwagey`, `ragender`, `raeducl`, `rwsmoken`, `rwsmokev`, `rwhibpe` and `rwdiabe`. Use `rwvgactx` and `rwmdactx` for activity with the ELSA frequency rule. At Wave 6 retain `crp_x4` for CRP and `cyc_raw` for cystatin C in raw assay units. Systolic pressure is unavailable in this extract.

**Outcomes.** Preserve heart disease (`rwhearte`), stroke (`rwstroke`) and interview year (`rwiwy`) at Waves 2 and 4–9, including interviews without peak flow. Exclude earlier positive CVD histories even if the entry visit is negative. Use the first positive composite during follow-up and `radyear` for competing death. No separate heart failure series is available here.

### UKHLS — Understanding Society, United Kingdom

**Files and linkage.** Start with the Wave 2 or 3 nurse assessment in `xindresp_ns` (UK Data Service SN 7251). Link the individual interviews in SN 6614, Waves 1–16 (`a_indresp` through `p_indresp`), by `pidp`. Keep this key as a digit string, trim surrounding spaces and remove any trailing decimal point followed only by zeros. Each source must have unique keys. Within each interview wave, join its column subsets horizontally on identical sets of keys. The nurse volume and qualification extracts must match the main nurse file on both `pidp` and `wave`. Retain the nurse sample on the left when joining interviews and laboratories. Check wave agreement for linked blood and protein records.

**Entry and lung function.** Use `wave` to select `b_intdaty_dv` or `c_intdaty_dv` for the entry year. Wave 1 supplies history only. Use `confage`, `nsex`, `htval` (cm), `bmival` and `omsysval` for age, sex, height, body mass index and systolic pressure. Convert positive `htpef` from L/s to L/min by multiplying by 60. Preserve the supplied `htfevfvc` fraction. For the independent volume check, divide positive `htfev` by positive `htfvc`, using positive `htfvc_sc` only if `htfvc` is unavailable or nonpositive. The maximum permitted absolute discrepancy on comparable pairs is `1e-7`.

**Baseline history.** Append the item numbers below to `a_hcond` and `b_hcondn`. For Wave 3 entrants also use `c_hcond` and `c_hcondn`. Any 1 establishes a positive history. Otherwise require all relevant items to be zero in the Wave 1 history or, for Wave 3 entrants, the Wave 3 history. An interval without a new diagnosis alone cannot establish a negative lifetime history.

| Condition | Item numbers |
| --- | --- |
| Respiratory exclusion | 1 (asthma), 8 (emphysema), 11 (chronic bronchitis) |
| Heart disease | 3–6, including heart failure (3) |
| Stroke | 7 |
| Hypertension and diabetes | 16 and 14, respectively |

**Follow-up.** Include only waves after the nurse assessment. Use the wave prefix and a positive `intdaty_dv`. A later interview in the entry calendar year contributes half a year. Evaluate heart disease, heart failure and stroke separately. Combine heart disease and stroke for CVD. Follow each endpoint to its first positive or last assessable dated interview. There is no mortality linkage in this series.

| Interview wave | Diagnosis fields and routing |
| --- | --- |
| 3–9 | Append the item number to `hcondn` after the wave prefix. |
| 10, continuing respondents | `j_hcondever3` through `j_hcondever7` and `j_hcondncode3` through `j_hcondncode7` capture lifetime history. |
| 10, new entrants | `j_hcond3` through `j_hcond7` and `j_hcondcode3` through `j_hcondcode7` cover the new-entrant route. |
| 11–16 | Use both `hcondnew` and `hcondcode` after the wave prefix. |

For each endpoint a positive item on any applicable route takes precedence. Otherwise a 1 on that route's item 96 (none) or zeros for every relevant item on one route establish a negative. Leave unresolved responses missing. Keep the separate Wave 10 interval questions `j_hcondnheart` and `j_hcondnstroke` for myocardial infarction and stroke since the last interview. The codes are **1 = yes, 2 = no, -8 = routing skip**. Use these to distinguish interval reports from lifetime-only first reports. The Wave 16 interview-year field must cover 2024, 2025 and 2026. Table S10, analysis S12, compares stopping at Wave 9, omitting only an unconfirmed lifetime-only visit while retaining later interviews, excluding respondents with that first report, and requiring a documented Wave 9 negative for all continuing respondents with a first positive at Wave 10, including interval positives.

**Covariates.** Use `b_smever` and `b_smnow` from the interview first, then the same pair from `b_indresp_ns`. Ever = 2 means never smoked. Among ever smokers (1), now = 2 means former and now = 1 means current. For unresolved Wave 3 entrants only, `c_evrsmo` or `e_smever` equal to 2 can establish never smoking. Analysis S17 omits the Wave 5 fallback. Map `hiqual_dv` codes 1–2, 3–4 and 5 or 9 to high, middle and low education. Take the first valid classification from the entry interview, nurse assessment and earlier interviews in reverse order. Treat negative activity codes as missing. Classify as active if `b_sportsfreq` is 1–2, `b_sportact` is at least 3, or both `b_sports3freq` is 1–2 and `b_wlk10m` is 1. Otherwise classify as inactive if `b_sportsfreq` is 3–7, `b_sportact` is 0–2 or `b_wlk10m` is 2–3. Leave other combinations unknown.

**Serum and laboratory measurements.** In `xlabblood_ns` retain positive `hscrp` (mg/L), `chol` and `hdl` (mmol/L) and `hba1c` (mmol/mol). Take the natural logarithm of `hscrp`. In `xproteo_ns` (SN 7251), preserve normalized protein expression (NPX) and all original numerical response codes. The 15 selected proteins come from two serum panels of 92 proteins each.

| Olink panel | Extract fields |
| --- | --- |
| Cardiometabolic | `cst3`, `icam1`, `vcam1`, `eng`, `ltbp2`, `ccl5`, `ccl14`, `f11`, `sell`, `pltp`, `proc` |
| Neurology | `nep`, `gdf_8`, `msr1`, `siglec1` |

Apply the Stata value-label exclusions exactly as a set, `-43, -42, -41, -34, -33, -32, -31, -22, -21, -9, -8, -2, -1`. The 13 labelled codes range from -43 to -1. They include sample failure (-34), assay failure (-33), below detection (-31), missing (-9), inapplicable (-8), refusal (-2) and unknown (-1). The release check expects only -34 among negative values for these 15 proteins. Keep this check separate from the full archive's below-detection proportions, which motivate excluding `ltbp2` and `pltp` in the 13-protein sensitivity analysis. `cst3` measures relative abundance on the NPX scale.

### NHANES — National Health and Nutrition Examination Survey, United States

**Cycles and joins.** Set `NHANES__CYCLE` from the source release. Use the literal string `2007-2008` for suffix `_E`, `2009-2010` for `_F` and `2011-2012` for `_G`. Within each cycle, retain the entire `DEMO` roster and join examination, questionnaire and laboratory modules by character `SEQN`. Include `BMX`, `SPX`, `MCQ`, `SMQ`, `PAQ`, `BPQ`, `DIQ`, `BPX`, `TCHOL`, `HDL`, `GHB` and `BIOPRO`, with `CRP` in cycles E and F only. Link the 2019 public-use mortality file by `SEQN`. Stack the cycles and retain missing tests and unlinked records until the analysis-specific restrictions. Each of the three extracts must have the same 30,442 unique `SEQN` and `NHANES__CYCLE` pairs. The main extract includes `SPXNQFV1` and `PERMTH_INT`. Supply `SPXNQFVC` in `NHANES_supp` and `PERMTH_EXM` in `NHANES_supp2`.

**Spirometry.** Multiply `SPXNPEF` (mL/s) by 0.06 for L/min. Calculate `SPXNFEV1 / SPXNFVC` from positive volumes and retain finite fractions in (0, 1]. Trim whitespace in `SPXNQFV1` and `SPXNQFVC`. For calibration and the primary ratio-restricted mortality analysis (FEV₁/FVC ≥0.70), **both grades must be A, B or C**. Preserve the unrestricted ratio separately for sensitivity analyses. Table S10, analysis S14, also tests FEV₁ grades A–B with FVC grades A–C, both grades A–B, and valid ratios regardless of grade.

**Diagnoses and mortality.** For the medical conditions questionnaire use 1 for yes and 2 for no. Leave other responses unknown. Exclude asthma (`MCQ010`), emphysema (`MCQ160G`) or chronic bronchitis (`MCQ160K`). Combine `MCQ160B` through `MCQ160E` for heart disease, including heart failure (`MCQ160B`), and add stroke (`MCQ160F`) for CVD. Mortality follow-up requires baseline freedom from CVD, linked status and positive follow-up. Use `MORTSTAT` 0 for alive and 1 for death. Among deaths, `UCOD_LEADING` 1 or 5 identifies cardiovascular mortality and other causes compete. Use `PERMTH_EXM / 12` for years from the mobile examination centre visit. The alternative `PERMTH_INT / 12` starts at the home interview. The cycle start year is descriptive. The unrestricted mortality sample does not require a preserved spirometric ratio.

**Covariates and survey design.** Use `RIDAGEYR`, `RIAGENDR`, `BMXHT` (cm) and `BMXBMI`. `SMQ020` = 2 means never smoked. For `SMQ020` = 1, `SMQ040` = 3 means former and 1–2 means current. `DMDEDUC2` 4–5, 3 and 1–2 indicate high, middle and low education. A yes on `PAQ650` or `PAQ665` indicates activity and two no responses indicate inactivity. Use `BPQ020` for hypertension and `DIQ010` for diabetes (1 yes, 2 or 3 no). Average available `BPXSY1` and `BPXSY2`. For positive `LBXCRP` take `log(10 * LBXCRP)` after conversion to mg/L. Retain `LBXTC`, `LBDHDD`, `LBXGH` and `LBXSCR` in source units. Create `analysis_weight = WTMEC2YR / 3` before export. Retain `SDMVSTRA` and nest `SDMVPSU` within stratum for clustered inference.

### KNHANES — Korea National Health and Nutrition Examination Survey

**Annual extracts.** Stack the KDCA integrated annual files `hn14_all` through `hn19_all` for 2014–2019. Preserve `year`, a unique character `ID` and character `psu`. Use `age`, `sex`, `HE_ht` (cm) and `HE_BMI`. Convert `HE_pef` from L/s to L/min by multiplying by 60. Retain `HE_fev1fvc` as a fraction in (0, 1]. This study contributes to spirometric calibration and cross-sectional prevalence analyses.

**Diagnoses and covariates.** Code diagnosis indicators 1 for yes and 0 for no. Leave 8, 9 and missing responses unknown. Exclude asthma (`DJ4_dg`) or chronic obstructive pulmonary disease (`HE_PFTdr`). Combine myocardial infarction (`DI5_dg`), angina (`DI6_dg`) and stroke (`DI3_dg`) for prevalent CVD. Use `DI1_dg` and `DE1_dg` for hypertension and diabetes. In adults aged at least 19 years the smoking skip `BS3_1` = 8 identifies never smokers. Code 3 means former, 1–2 current and 9 unknown. Map `edu` 4, 3 and 1–2 to high, middle and low education. Physical activity is unavailable and remains missing. Use `HE_sbp`, `HE_chol`, `HE_HDL_st2`, `HE_HbA1c` and `HE_crea` in their source units.

**Survey design.** Pool the six annual pulmonary examination weights as `wt_pft / 6`. Preserve missing pulmonary weights even when `wt_itvex` is available. Nest `psu` within `kstrata`. Weighted cross-sectional models for KNHANES and NHANES use positive weights normalized to mean one and robust variance clustered by the stratum-specific sampling unit.

### LASI — Longitudinal Ageing Study in India

**Person-level linkage.** Join Harmonized LASI Version A.3 (`H_LASI_a3.rdata`) and the Wave 1 spirometry release (`LASI_Wave1_Spirometry_Dataset_2026_v2.dta`) on character `merge_id`. Require unique keys and set `merge_scope` to `person`. The extract has no individual interview year. Retain `r1agey`, `ragender`, `r1mbmi` and `r1systo`. Convert `r1mheight` from metres to centimetres by multiplying by 100, `pef` from L/s to L/min by multiplying by 60, and `fev1fvc` from percent to a fraction by dividing by 100.

**Diagnoses and covariates.** Interpret 1 as yes and 0 as no. Treat other diagnosis codes as unknown. Exclude diagnosed lung disease (`r1lunge`). Combine `r1hearte` and `r1stroke` for prevalent CVD and use `r1hibpe` and `r1diabe` for hypertension and diabetes. Classify current smoking first (`r1smoken` = 1), then never (`r1smokev` = 0), then former (`r1smokev` = 1 and `r1smoken` = 0). Map `raeducl` 3, 2 and 1 to high, middle and low education. A code of 1–3 on either `r1vgactx` or `r1mdactx` indicates at least weekly activity. Both codes must be 4–5 for inactivity. Other combinations remain unknown. Retain `r1wtresp` in the extract. LASI contributes to calibration and unweighted prevalence analyses without mortality follow-up.

## Metadata and provenance

Prepare the following files locally from the release documentation and the actual extraction procedure. They are inputs to validation. Fabricated labels, substitutions for absent items or renaming a newer release can invalidate the comparisons.

### Checks before harmonization

- `data_raw/UKHLS/dictionary.json` must load via `jsonlite::fromJSON` as records with `name` and `label`. Use a single `htpef` entry with the unit `l/sec` in the label (case-insensitive). The `htval` label must contain `cm` and the `htfevfvc` label must contain `ratio` with that case.
- `data_raw/UKHLS/read_data.R` is read as UTF-8 text. Keep the original recode for `htpef` with the literal missing-code vector `c(-9,-8,-2,-1)` on the same line. Script 01 checks this text without executing the file.
- `data_raw/KNHANES/column_dictionary.json` must include `output_column` and `label_zh`. The required column names include `DJ4_dg`, `HE_PFTdr`, `DI1_dg`, `DE1_dg`, `DI3_dg`, `DI5_dg`, `DI6_dg` and `BS3_1`. The source label for `HE_PFTdr` must include `COPD`.

### Table S1 dictionaries

Script 02 builds `results/table_s1_variable_provenance_8cohorts.csv`. Script 03 requires 96 complete entries, one for each of 12 domains per study. The domains cover PEF, height, spirometry, respiratory exclusions, age and sex, body mass index, smoking, education, hypertension and diabetes, activity, systolic pressure and biomarkers, and endpoints with mortality or weights. Preserve each extract's folder and source provenance.

| Directory group | Local dictionary | Fields and matching rules |
| --- | --- | --- |
| The 13 folders outside UKHLS | `column_dictionary.json` in each folder | Each `output_column` matches an `extract.csv` header. Supply `source_file`, `variable_name` and `kind`. Keep the native name when a wave suffix is added. For `kind` equal to `composite`, the script cites the exported column and its component sources. |
| All five UKHLS folders | `dictionary.json` in each folder | Supply `name`, `label`, `export_file` and `variable_id`. Use the CSV basename for `export_file`. Source identifiers use the module basename and field separated by `::`, for example `xindresp_ns.dta::htpef`. The source component is taken from the part before `::`. A `wave` entry contributes to Table S1 only for `xindresp_ns`. Every selected field must be present in the stated file. |
| KNHANES | Additional `source_files` field | Retain an array of annual source file names for each column. The combined series runs from `hn14_all` to `hn19_all`. |
| NHANES supplements | Additional `source_variable_ids` field | Retain cycle-specific variable identifiers as arrays on the `SPXNQFVC` and `PERMTH_EXM` entries. Use the module identifiers below. |

The optional `data_raw/extraction_variable_manifest_8cohorts.json`, if present, must contain `latest_previews.NHANES.variable_ids` in exactly the order of `nhid` in `write_provenance()` in [script 02](../scripts/02_primary_positive_verification.R). That vector also defines the primary module names. Script 02 derives the supplemental identifiers from `spxnqfv1` and `permth_int` and tests for the first cycle in each supplemental dictionary.

| Cycle | `NHANES_supp` | `NHANES_supp2` |
| --- | --- | --- |
| 2007-2008 | `nhanes:2007-2008:examination:spx_e:spxnqfvc` | `nhanes:2007-2008:mortality:mort_2019_public:permth_exm` |
| 2009-2010 | `nhanes:2009-2010:examination:spx_f:spxnqfvc` | `nhanes:2009-2010:mortality:mort_2019_public:permth_exm` |
| 2011-2012 | `nhanes:2011-2012:examination:spx_g:spxnqfvc` | `nhanes:2011-2012:mortality:mort_2019_public:permth_exm` |

### Integrity checks

Keep 18 corresponding private source ZIP archives at the top level of `website_originals/`. Script 01 records paths, byte counts and MD5 values for the input trees and `.gitignore`. Script 03 compares them with the initial manifest, checks the archive count and verifies Git exclusions in a checkout. Leave all inputs unchanged between stages. The scripts do not extract archives or create the dictionaries.

## Input file and header inventory

The 18 sections below list all 78 CSV headers from the reference extract tree. Each block contains the first record only, in the original order and case. The inventory includes 13 wide `extract.csv` files and 49 UKHLS module files. Of the latter, `SN6614_02_j_indall.csv` is an accompanying file. The interview reader selects `indresp` modules and the nurse and laboratory readers select named SN 7251 files. The 13 `dictionary.csv` and three `missing_codes.csv` files are companion metadata included in the input manifest when present. Script 02 uses the JSON dictionaries described above.

Retain the complete headers, including unused ancillary columns. Fields ending in `__SOURCE_ROW`, `__ROW_ID`, `__DATASET` and `__CROSS_SECTION_ID` describe export provenance. They are not cross-wave linkage keys. For UKHLS combine the interview columns from the main and first supplemental folders at Wave 1, the first three folders at Waves 2–9, the four supplemental folders at Wave 10, and `UKHLS_supp` and `UKHLS_supp2` at Waves 11–16. Identical basenames in different directories must remain separate.

### CHARLS

<details>
<summary>Show 3 CSV headers</summary>

`data_raw/CHARLS/extract.csv`

```text
merge_id,R1PUFF,R2PUFF,R3PUFF,R1MHEIGHT,R2MHEIGHT,R3MHEIGHT,R1MBMI,R2MBMI,R3MBMI,R1MWAIST,R2MWAIST,R3MWAIST,R1SYSTO,R2SYSTO,R3SYSTO,R1DIASTO,R2DIASTO,R3DIASTO,RAGENDER,RAEDUCL,H1RURAL,R1AGEY,R2AGEY,R3AGEY,R4AGEY,R1SMOKEN,R2SMOKEN,R3SMOKEN,R4SMOKEN,R1SMOKEV,R2SMOKEV,R3SMOKEV,R1DRINKEV,R2DRINKEV,R3DRINKEV,R1VGACT_C,R2VGACT_C,R3VGACT_C,R4VGACT_C,R1MDACT_C,R2MDACT_C,R3MDACT_C,R4MDACT_C,R1LUNGE,R2LUNGE,R3LUNGE,R4LUNGE,R1HIBPE,R2HIBPE,R3HIBPE,R4HIBPE,R1DIABE,R2DIABE,R3DIABE,R4DIABE,R1RXHIBP_C,R3RXHIBP_C,R1RXDIAB_C,R3RXDIAB_C,R1HEARTE,R2HEARTE,R3HEARTE,R4HEARTE,R1STROKE,R2STROKE,R3STROKE,R4STROKE,R1IWY,R2IWY,R3IWY,R4IWY,R1IWSTAT,R2IWSTAT,R3IWSTAT,R4IWSTAT,RADYEAR,RADMONTH,newcrp,cystatinc,newcho,newhdl,newhba1c,newcrea,bl_crp,bl_cysc,bl_cho,bl_hdl,bl_hbalc,bl_crea,PEF_w1,PEF_w2,PEF_w3,CVD_w1,CVD_w2,CVD_w3,CVD_w4,CVD_w5,CVD_w6_2021,CVD_w6_2022,CVD_w6_2023
```

`data_raw/CHARLS/dictionary.csv`

```text
列名,英文含义,中文含义
```

`data_raw/CHARLS/missing_codes.csv`

```text
output_row_number,merge_id,source_file,source_row_number,output_column,missing_code
```

</details>

### CHARLS_supp

<details>
<summary>Show 3 CSV headers</summary>

`data_raw/CHARLS_supp/extract.csv`

```text
merge_id,R1ASTHMAE,R2ASTHMAE,R3ASTHMAE,R4ASTHMAE
```

`data_raw/CHARLS_supp/dictionary.csv`

```text
列名,英文含义,中文含义
```

`data_raw/CHARLS_supp/missing_codes.csv`

```text
output_row_number,merge_id,source_file,source_row_number,output_column,missing_code
```

</details>

### CHARLS_supp2

<details>
<summary>Show 3 CSV headers</summary>

`data_raw/CHARLS_supp2/extract.csv`

```text
merge_id,iyear,da003_7,da002_7,da003_8,da002_8,da011_7_w6_2021,da012_7_w6_2021,da011_8_w6_2021,da012_8_w6_2021,da011_7_w6_2022,da012_7_w6_2022,da011_8_w6_2022,da012_8_w6_2022,iyear_w6_2023,da011_7_w6_2023,da012_7_w6_2023,da011_8_w6_2023,da012_8_w6_2023
```

`data_raw/CHARLS_supp2/dictionary.csv`

```text
列名,英文含义,中文含义
```

`data_raw/CHARLS_supp2/missing_codes.csv`

```text
output_row_number,merge_id,source_file,source_row_number,output_column,missing_code
```

</details>

### ELSA

<details>
<summary>Show 2 CSV headers</summary>

`data_raw/ELSA/extract.csv`

```text
merge_id,ragender,raeducl,r2puff,r4puff,r2mheight,r4mheight,r6mheight,r8mheight,r2mbmi,r4mbmi,r6mbmi,r8mbmi,r2systo,r4systo,r6systo,r2diasto,r4diasto,r6diasto,r2agey,r3agey,r4agey,r5agey,r6agey,r7agey,r8agey,r9agey,r10agey,r2smoken,r4smoken,r6smoken,r2smokev,r4smokev,r6smokev,r2vgactx_e,r4vgactx_e,r6vgactx_e,r8vgactx_e,r2mdactx_e,r4mdactx_e,r6mdactx_e,r2lunge,r4lunge,r6lunge,r2hibpe,r4hibpe,r6hibpe,r2diabe,r4diabe,r6diabe,r2rxhibp,r2rxdiab,r2hearte,r3hearte,r4hearte,r5hearte,r6hearte,r7hearte,r8hearte,r9hearte,r10hearte,r2conhrtfe,r3conhrtfe,r4conhrtfe,r5conhrtfe,r6conhrtfe,r7conhrtfe,r8conhrtfe,r9conhrtfe,r10conhrtfe,r2stroke,r3stroke,r4stroke,r5stroke,r6stroke,r7stroke,r8stroke,r9stroke,r10stroke,r2iwy,r3iwy,r4iwy,r5iwy,r6iwy,r7iwy,r8iwy,r9iwy,r10iwy,r2iwstat,r3iwstat,r4iwstat,r5iwstat,r6iwstat,r7iwstat,r8iwstat,r9iwstat,r10iwstat,htpf,htfev,htfvc,hscrp,chol,hdl,htpf_w4,htfev_w4,htfvc_w4,hscrp_w4,HTPEF,htfev_w6,htfvc_w6,hscrp_w6,htpef_w11,htfev_w11,htfvc_w11,CVD_w2,CVD_w3,CVD_w4,CVD_w5,CVD_w6,CVD_w7,CVD_w8,CVD_w9,CVD_w10,CVD_w11
```

`data_raw/ELSA/dictionary.csv`

```text
列名,英文含义,中文含义
```

</details>

### ELSA_supp

<details>
<summary>Show 2 CSV headers</summary>

`data_raw/ELSA_supp/extract.csv`

```text
merge_id,intdaty,iintdaty,hediacan,hediia2,hediiam2,hediacmi,hediia3,hediiam3,hediachf,hediia4,hediiam4,hediachm,hediia5,hediiam5,hediacah,hediia6,hediiam6,hediacoh,hediia95,hediacst,hediia7,hediiam7,hediiam9,hediiam10
```

`data_raw/ELSA_supp/dictionary.csv`

```text
列名,英文含义,中文含义
```

</details>

### HRS

<details>
<summary>Show 2 CSV headers</summary>

`data_raw/HRS/extract.csv`

```text
hrs_person_id,rasex,raeduc,raracem,rahispan,radyear,radmonth,r8puff,r9puff,r10puff,r11puff,r12puff,r13puff,r14puff,r8agey_e,r9agey_e,r10agey_e,r11agey_e,r12agey_e,r13agey_e,r14agey_e,r15agey_e,r16agey_e,r8smoken,r9smoken,r10smoken,r11smoken,r12smoken,r13smoken,r14smoken,r8smokev,r10smokev,r12smokev,r8vgactx,r9vgactx,r10vgactx,r11vgactx,r12vgactx,r13vgactx,r14vgactx,r15vgactx,r16vgactx,r8mdactx,r9mdactx,r10mdactx,r11mdactx,r12mdactx,r13mdactx,r14mdactx,r8lunge,r9lunge,r10lunge,r11lunge,r12lunge,r13lunge,r14lunge,r8hibpe,r10hibpe,r12hibpe,r14hibpe,r8diabe,r10diabe,r12diabe,r14diabe,r8hearte,r9hearte,r10hearte,r11hearte,r12hearte,r13hearte,r14hearte,r15hearte,r16hearte,r8stroke,r9stroke,r10stroke,r11stroke,r12stroke,r13stroke,r14stroke,r15stroke,r16stroke,r8iwendy,r9iwendy,r10iwendy,r11iwendy,r12iwendy,r13iwendy,r14iwendy,r15iwendy,r16iwendy,r8iwstat,r9iwstat,r10iwstat,r11iwstat,r12iwstat,r13iwstat,r14iwstat,r15iwstat,r16iwstat,r8mheight,r9mheight,r10mheight,r11mheight,r12mheight,r13mheight,r14mheight,r8mbmi,r9mbmi,r10mbmi,r11mbmi,r12mbmi,r13mbmi,r14mbmi,r8systo1,r9systo1,r10systo1,r11systo1,r12systo1,r13systo1,r14systo1,r10conhrtfe,r11conhrtfe,r12conhrtfe,r13conhrtfe,r14conhrtfe,r15conhrtfe,KXCRP_ADJ,LXCRP_ADJ,MXCRP_ADJ,NXCRP_ADJ,OXCRP_ADJ,PXCRP_ADJ,pcysc
```

`data_raw/HRS/dictionary.csv`

```text
列名,英文含义,中文含义
```

</details>

### HRS_supp

<details>
<summary>Show 2 CSV headers</summary>

`data_raw/HRS_supp/extract.csv`

```text
hrs_person_id,r9hibpe,r11hibpe,r13hibpe,r9diabe,r11diabe,r13diabe,r9smokev,r11smokev,r13smokev,r14smokev,kc048,lc048,mc048,mc263,nc048,nc263,oc048,oc263,pc048,pc263,qc048,qc263,rc048,rc263,sc048,sc263
```

`data_raw/HRS_supp/dictionary.csv`

```text
列名,英文含义,中文含义
```

</details>

### SHARE

<details>
<summary>Show 2 CSV headers</summary>

`data_raw/SHARE/extract.csv`

```text
merge_id,merge_scope,country,ragender,raedyrs,raeducl,radyear,radmonth,r2puff,r4puff,r6puff,r2height,r4height,r6height,r2bmi,r4bmi,r6bmi,r2agey,r4agey,r5agey,r6agey,r7agey,r8agey,r9agey,r2smoken,r4smoken,r6smoken,r2smokev,r4smokev,r6smokev,r2vgactx,r4vgactx,r6vgactx,r7vgactx,r8vgactx,r9vgactx,r2mdactx,r4mdactx,r6mdactx,r2lunge,r4lunge,r6lunge,r2hibpe,r4hibpe,r6hibpe,r2diabe,r4diabe,r6diabe,r2hearte,r4hearte,r5hearte,r6hearte,r7hearte,r8hearte,r9hearte,r2stroke,r4stroke,r5stroke,r6stroke,r7stroke,r8stroke,r9stroke,r2iwy,r4iwy,r5iwy,r6iwy,r7iwy,r8iwy,r9iwy,inw2,inw4,inw5,inw6,inw7,inw8,inw9,cyc_raw,crp_x4,cho_x4,hdl_x4,a1c_x4
```

`data_raw/SHARE/dictionary.csv`

```text
列名,英文含义,中文含义
```

</details>

### UKHLS

<details>
<summary>Show 13 CSV headers</summary>

`data_raw/UKHLS/SN6614_05_a_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,a_hidp,a_pno,a_hcond1,a_hcond11,a_hcond3,a_hcond4,a_hcond5,a_hcond6,a_hcond7
```

`data_raw/UKHLS/SN6614_06_c_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,c_hidp,c_pno,c_hcond1,c_hcond11,c_hcond3,c_hcond4,c_hcond5,c_hcond6,c_hcond7,c_intdaty_dv,c_hcondn3,c_hcondn4,c_hcondn6,c_hcondn7
```

`data_raw/UKHLS/SN6614_07_b_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,b_hidp,b_pno,b_intdaty_dv
```

`data_raw/UKHLS/SN6614_08_d_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,d_hidp,d_pno,d_intdaty_dv,d_hcondn3,d_hcondn4,d_hcondn6,d_hcondn7
```

`data_raw/UKHLS/SN6614_09_e_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,e_hidp,e_pno,e_intdaty_dv,e_hcondn3,e_hcondn4,e_hcondn6,e_hcondn7
```

`data_raw/UKHLS/SN6614_10_f_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,f_hidp,f_pno,f_intdaty_dv,f_hcondn3,f_hcondn4,f_hcondn6,f_hcondn7
```

`data_raw/UKHLS/SN6614_11_g_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,g_hidp,g_pno,g_intdaty_dv,g_hcondn3,g_hcondn4,g_hcondn6,g_hcondn7
```

`data_raw/UKHLS/SN6614_12_h_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,h_hidp,h_pno,h_intdaty_dv,h_hcondn3,h_hcondn4,h_hcondn6,h_hcondn7
```

`data_raw/UKHLS/SN6614_13_i_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,i_hidp,i_pno,i_intdaty_dv,i_hcondn3,i_hcondn4,i_hcondn6,i_hcondn7
```

`data_raw/UKHLS/SN7251_01_xindresp_ns.csv`

```text
UKHLS__SOURCE_ROW,pidp,wave,b_hidp,b_pno,b_splitnum,c_hidp,c_pno,c_splitnum,pid,htpef,htfev,htfevfvc,htval,bmival,omsysval,confage,nsex,lungsmok
```

`data_raw/UKHLS/SN7251_02_b_indresp_ns.csv`

```text
UKHLS__SOURCE_ROW,pidp,b_hidp,b_pno,b_splitnum,b_smever,b_smnow
```

`data_raw/UKHLS/SN7251_03_xlabblood_ns.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,wave,b_hidp,b_pno,b_splitnum,c_hidp,c_pno,c_splitnum,hscrp,chol,hdl,hba1c
```

`data_raw/UKHLS/SN7251_04_xproteo_ns.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,wave,b_hidp,b_pno,b_splitnum,c_hidp,c_pno,c_splitnum,cst3,icam1,vcam1,eng,ltbp2,ccl5,ccl14,f11,sell,pltp,nep,gdf_8,msr1,siglec1,proc
```

</details>

### UKHLS_supp

<details>
<summary>Show 17 CSV headers</summary>

`data_raw/UKHLS_supp/SN6614_02_a_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,a_hidp,a_pno,a_hiqual_dv,a_hcond16,a_hcond14,a_hcond8
```

`data_raw/UKHLS_supp/SN6614_03_b_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,b_hidp,b_pno,b_hiqual_dv,b_smever,b_smnow,b_smcigs,b_sportact,b_sportsfreq,b_sports3freq,b_wlk10m,b_hcondn16,b_hcondn14,b_hcondn1,b_hcondn8,b_hcondn11,b_hcondn3,b_hcondn4,b_hcondn5,b_hcondn6,b_hcondn7
```

`data_raw/UKHLS_supp/SN6614_04_c_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,c_hidp,c_pno,c_hiqual_dv,c_evrsmo,c_hcond16,c_hcondn16,c_hcond14,c_hcondn14,c_hcond8,c_hcondn1,c_hcondn8,c_hcondn11,c_hcondn5
```

`data_raw/UKHLS_supp/SN6614_05_e_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,e_hidp,e_pno,e_smever,e_smnow,e_sportact,e_sportsfreq,e_hcondn5
```

`data_raw/UKHLS_supp/SN6614_06_d_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,d_hidp,d_pno,d_hcondn5
```

`data_raw/UKHLS_supp/SN6614_07_f_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,f_hidp,f_pno,f_hcondn5
```

`data_raw/UKHLS_supp/SN6614_08_g_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,g_hidp,g_pno,g_hcondn5
```

`data_raw/UKHLS_supp/SN6614_09_h_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,h_hidp,h_pno,h_hcondn5
```

`data_raw/UKHLS_supp/SN6614_10_i_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,i_hidp,i_pno,i_hcondn5
```

`data_raw/UKHLS_supp/SN6614_11_j_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,j_hidp,j_pno,j_intdaty_dv,j_hcondcode3,j_hcondcode4,j_hcondcode5,j_hcondcode6,j_hcondcode7,j_hcondcode96
```

`data_raw/UKHLS_supp/SN6614_12_k_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,k_hidp,k_pno,k_intdaty_dv,k_hcondcode3,k_hcondcode4,k_hcondcode5,k_hcondcode6,k_hcondcode7,k_hcondcode96
```

`data_raw/UKHLS_supp/SN6614_13_l_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,l_hidp,l_pno,l_intdaty_dv,l_hcondcode3,l_hcondcode4,l_hcondcode5,l_hcondcode6,l_hcondcode7,l_hcondcode96
```

`data_raw/UKHLS_supp/SN6614_14_m_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,m_hidp,m_pno,m_intdaty_dv,m_hcondcode3,m_hcondcode4,m_hcondcode5,m_hcondcode6,m_hcondcode7,m_hcondcode96
```

`data_raw/UKHLS_supp/SN6614_15_n_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,n_hidp,n_pno,n_intdaty_dv,n_hcondcode3,n_hcondcode4,n_hcondcode5,n_hcondcode6,n_hcondcode7,n_hcondcode96
```

`data_raw/UKHLS_supp/SN6614_16_o_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,o_hidp,o_pno,o_intdaty_dv,o_hcondcode3,o_hcondcode4,o_hcondcode5,o_hcondcode6,o_hcondcode7,o_hcondcode96
```

`data_raw/UKHLS_supp/SN6614_17_p_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,p_hidp,p_pno,p_intdaty_dv,p_hcondcode3,p_hcondcode4,p_hcondcode5,p_hcondcode6,p_hcondcode7,p_hcondcode96
```

`data_raw/UKHLS_supp/SN7251_01_xindresp_ns.csv`

```text
UKHLS__SOURCE_ROW,pidp,wave,b_hidp,b_pno,b_splitnum,c_hidp,c_pno,c_splitnum,pid,hiqual_dv
```

</details>

### UKHLS_supp2

<details>
<summary>Show 15 CSV headers</summary>

`data_raw/UKHLS_supp2/SN6614_01_b_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,b_hidp,b_pno,b_hcondn96
```

`data_raw/UKHLS_supp2/SN6614_02_c_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,c_hidp,c_pno,c_hcondn96
```

`data_raw/UKHLS_supp2/SN6614_03_d_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,d_hidp,d_pno,d_hcondn96
```

`data_raw/UKHLS_supp2/SN6614_04_e_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,e_hidp,e_pno,e_hcondn96
```

`data_raw/UKHLS_supp2/SN6614_05_f_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,f_hidp,f_pno,f_hcondn96
```

`data_raw/UKHLS_supp2/SN6614_06_g_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,g_hidp,g_pno,g_hcondn96
```

`data_raw/UKHLS_supp2/SN6614_07_h_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,h_hidp,h_pno,h_hcondn96
```

`data_raw/UKHLS_supp2/SN6614_08_i_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,i_hidp,i_pno,i_hcondn96
```

`data_raw/UKHLS_supp2/SN6614_09_j_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,j_hidp,j_pno,j_hcond3,j_hcond4,j_hcond5,j_hcond6,j_hcond7,j_hcond96
```

`data_raw/UKHLS_supp2/SN6614_10_k_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,k_hidp,k_pno,k_hcondnew3,k_hcondnew4,k_hcondnew5,k_hcondnew6,k_hcondnew7,k_hcondnew96
```

`data_raw/UKHLS_supp2/SN6614_11_l_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,l_hidp,l_pno,l_hcondnew3,l_hcondnew4,l_hcondnew5,l_hcondnew6,l_hcondnew7,l_hcondnew96
```

`data_raw/UKHLS_supp2/SN6614_12_m_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,m_hidp,m_pno,m_hcondnew3,m_hcondnew4,m_hcondnew5,m_hcondnew6,m_hcondnew7,m_hcondnew96
```

`data_raw/UKHLS_supp2/SN6614_13_n_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,n_hidp,n_pno,n_hcondnew3,n_hcondnew4,n_hcondnew5,n_hcondnew6,n_hcondnew7,n_hcondnew96
```

`data_raw/UKHLS_supp2/SN6614_14_o_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,o_hidp,o_pno,o_hcondnew3,o_hcondnew4,o_hcondnew5,o_hcondnew6,o_hcondnew7,o_hcondnew96
```

`data_raw/UKHLS_supp2/SN6614_15_p_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,p_hidp,p_pno,p_hcondnew3,p_hcondnew4,p_hcondnew5,p_hcondnew6,p_hcondnew7,p_hcondnew96
```

</details>

### UKHLS_supp3

<details>
<summary>Show 2 CSV headers</summary>

`data_raw/UKHLS_supp3/SN6614_01_j_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,j_hidp,j_pno,j_hcondever3,j_hcondever4,j_hcondever5,j_hcondever6,j_hcondever7,j_hcondever96,j_hcondncode3,j_hcondncode4,j_hcondncode5,j_hcondncode6,j_hcondncode7,j_hcondncode96,j_ff_ivlolw
```

`data_raw/UKHLS_supp3/SN6614_02_j_indall.csv`

```text
UKHLS__SOURCE_ROW,j_hidp,pidp,pid,j_pno,j_ff_everint
```

</details>

### UKHLS_supp4

<details>
<summary>Show 2 CSV headers</summary>

`data_raw/UKHLS_supp4/SN6614_01_j_indresp.csv`

```text
UKHLS__SOURCE_ROW,pidp,pid,j_hidp,j_pno,j_hcondnheart,j_hcondnstroke
```

`data_raw/UKHLS_supp4/SN7251_02_xindresp_ns.csv`

```text
UKHLS__SOURCE_ROW,pidp,wave,b_hidp,b_pno,b_splitnum,c_hidp,c_pno,c_splitnum,pid,htfvc,htfvc_sc
```

</details>

### NHANES

<details>
<summary>Show 2 CSV headers</summary>

`data_raw/NHANES/extract.csv`

```text
NHANES__CYCLE,NHANES__DATASET,NHANES__SOURCE_ROW,NHANES__CROSS_SECTION_ID,NHANES__ROW_ID,SEQN,SDMVSTRA,SDMVPSU,WTMEC2YR,analysis_weight,SPXNPEF,SPXNFEV1,SPXNFVC,SPXNQFV1,BMXHT,BMXBMI,BMXWAIST,BPXSY1,BPXSY2,BPXDI1,BPXDI2,RIDAGEYR,RIAGENDR,RIDRETH1,DMDEDUC2,INDFMPIR,SMQ020,SMQ040,PAQ650,PAQ665,MCQ010,MCQ160G,MCQ160K,MCQ160B,MCQ160C,MCQ160D,MCQ160E,MCQ160F,BPQ020,BPQ050A,DIQ010,LBXTC,LBDHDD,LBXGH,LBXSCR,LBXCRP,MORTSTAT,UCOD_LEADING,PERMTH_INT
```

`data_raw/NHANES/dictionary.csv`

```text
列名,英文含义,中文含义
```

</details>

### NHANES_supp

<details>
<summary>Show 2 CSV headers</summary>

`data_raw/NHANES_supp/extract.csv`

```text
NHANES__CYCLE,NHANES__DATASET,NHANES__SOURCE_ROW,NHANES__CROSS_SECTION_ID,NHANES__ROW_ID,SEQN,SDMVSTRA,SDMVPSU,WTMEC2YR,analysis_weight,SPXNQFVC
```

`data_raw/NHANES_supp/dictionary.csv`

```text
列名,英文含义,中文含义
```

</details>

### NHANES_supp2

<details>
<summary>Show 2 CSV headers</summary>

`data_raw/NHANES_supp2/extract.csv`

```text
NHANES__CYCLE,NHANES__DATASET,NHANES__SOURCE_ROW,NHANES__CROSS_SECTION_ID,NHANES__ROW_ID,SEQN,SDMVSTRA,SDMVPSU,WTMEC2YR,analysis_weight,PERMTH_EXM
```

`data_raw/NHANES_supp2/dictionary.csv`

```text
列名,英文含义,中文含义
```

</details>

### KNHANES

<details>
<summary>Show 2 CSV headers</summary>

`data_raw/KNHANES/extract.csv`

```text
KNHANES__YEAR,KNHANES__DATASET,KNHANES__SOURCE_ROW,KNHANES__CROSS_SECTION_ID,KNHANES__ROW_ID,ID,year,kstrata,psu,wt_pft,wt_itvex,age,sex,edu,ho_incm,HE_pef,HE_fev1,HE_fvc,HE_fev1fvc,HE_ht,HE_BMI,HE_wc,HE_sbp,HE_dbp,BS3_1,DJ4_dg,HE_PFTdr,DI1_dg,DE1_dg,DI3_dg,DI5_dg,DI6_dg,HE_chol,HE_HDL_st2,HE_HbA1c,HE_crea
```

`data_raw/KNHANES/dictionary.csv`

```text
列名,英文含义,中文含义
```

</details>

### LASI

<details>
<summary>Show 2 CSV headers</summary>

`data_raw/LASI/extract.csv`

```text
merge_id,merge_scope,pef,fev1,fvc,fev1fvc,pre_fev1_gli,pre_fvc_gli,pre_fev1fvc_gli,r1agey,ragender,raeducl,hh1rural,r1mheight,r1mbmi,r1mwaist,r1systo,r1diasto,r1smoken,r1smokev,r1drinkev,r1vgactx,r1mdactx,r1lunge,r1hibpe,r1diabe,r1hearte,r1stroke,r1wtresp
```

`data_raw/LASI/dictionary.csv`

```text
列名,英文含义,中文含义
```

</details>
