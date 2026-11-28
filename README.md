# Analysis code: district deaths from blood and immune disorders (ICD-10 D50-D89) in the Republic of Korea, 2011-2024

Code-only repository (version 1.0.0). Archived version: https://doi.org/10.5281/zenodo.24615574

This repository contains the data-processing and analysis code for an ecological spatio-temporal analysis of sex-and-age-standardised deaths from diseases of the blood and blood-forming organs and certain disorders involving the immune mechanism (ICD-10 D50-D89) in 229 districts of the Republic of Korea, 2011-2024. No data, results or manuscript files are included. All inputs are publicly released aggregate statistics.

## Software
Python 3.9 (pandas, numpy, geopandas, statsmodels, pymannkendall), R 4.6.0 with R-INLA 25.10.19, sf and spdep. Results were produced with R-INLA 25.10.19 and one thread; newer INLA may shift DIC/WAIC a few points without changing any IRR.

## Environment variables

- `ST_REF_DATASET`: path to the reference SQLite dataset of district-year indicators (public statistics compiled by district and year)
- `ST_FBDZIP`: folder with resident registration population by district, sex and 5-year age group, one CSV per year
- `ST_KOSIS_RAW`: folder 00_선별/kosis_raw with KOSIS JSON downloads of DT_1B34E13, DT_1B34E01 and DT_1B04005N (public API)
- `master panel file`: the series master panel (parquet file read by 01_스크립트/80_build_disease_panel_v.py from 02_패널/) of district-year public indicators (compiled from the same public statistics as the reference dataset); place it in that folder before step 6
- `ST_SHP`: district boundary shapefile (229 districts)
- `ST_GRAPH`: INLA graph file of the 593-edge contiguity graph
- `ST_THREADS`: INLA threads (1 used)

## Order of execution

| Step | Script | Purpose |
|---|---|---|
| 1 | `01_스크립트/99L_build_Estd_bldd.py, 01_스크립트/99L2_bldd_E_variants.py` | Outcome (deaths of residents with underlying cause D50-D89, KOSIS DT_1B34E13), checks against national totals (DT_1B34E01), resident population by sex and 5-year age, indirectly standardised expected deaths and alternative expected counts (age-only, crude, without allocation of unknown ages) |
| 2 | `04_분석/BLDD/gate/code/06_village_corrections.py` | Corrections of village sports facility counts with verified source-table row errors |
| 3 | `04_분석/BLDD/build_pool_bldd.py` | District-year covariate pool from the reference dataset |
| 4 | `04_분석/BLDD/gate/code/10_bldd_cell_gate.py, 04_분석/BLDD/gate/code/12_bldd_outcome_poisson_gate.py` | Cell-level checks (year jumps, boundary changes, unit breaks) and a Poisson check of outcome jumps |
| 5 | `04_분석/BLDD/make_pool_sets_bldd.py` | Model settings sets_BLDD_<version>.json and hypothesis table, hashed before fitting |
| 6 | `ST_VER=<version> python3 01_스크립트/80_build_disease_panel_v.py BLDD` | Analytic panel for the main version (v2) and the sensitivity versions |
| 7 | `04_분석/BLDD/make_nco_perio.py` | Negative-control outcome panel (periodontal care) used by 88g |
| 8 | `ST_VER=v2 bash 04_분석/BLDD/run_bldd_main.sh, then P=v2 bash 04_분석/BLDD/run_bldd_rest.sh` | Main model, multiverse, sensitivity versions, period models and maps, emerging hot spots, sensitivity suite, posterior predictive checks, structural confounding |
| 8b | `python3 04_분석/BLDD/make_v2bx_panel.py, then ST_VER=v2bx ST_MV_N=2 ST_SENS_LITE=1 Rscript 01_스크립트/81_fit_inla_bldd.R BLDD` | Design variant with outcomes of the five boundary-change districts set to missing |
| 9 | `python3 04_분석/BLDD/91_bldd_sex_region_desc.py, then P=v2 python3 04_분석/BLDD/90_bldd_numbers.py` | Post hoc descriptive observed/expected deaths by sex and region; robustness verdicts, E-values, false discovery rates and the numbers file used for all reported values |

## Data sources
Statistics Korea (KOSIS) cause-of-death statistics by district of residence (DT_1B34E13) and national deaths by sex and age (DT_1B34E01), resident registration population by sex and age, Korea Community Health Survey district estimates, National Health Insurance general health screening statistics and other national district indicators compiled in the reference dataset.

## Korean identifiers
Folder names (`01_스크립트/` scripts, `02_패널/` panels created by the code, `04_분석/` analysis), some column and region names, variable labels and console messages are in Korean because the source tables and the shared pipeline are Korean; they are left unchanged so that the code runs on the original files. Comments are in English or were removed.

## Licence
MIT (see LICENSE).

## Citation
See CITATION.cff.
