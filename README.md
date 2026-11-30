# Childhood BMI genetics analysis code

This repository contains the R analysis code accompanying the paper "The contribution of genetics to childhood BMI has increased over the last century" by Olafsdottir et al. It includes analysis scripts, reusable helper functions, and public reference tables. Participant-level data and the upstream data-preparation pipeline are not included.

## Repository structure

- `R/` contains shared helper functions and the local input loader.
- `scripts/` contains analysis scripts and command-line runners.
- `data/` contains the Cole and WHO reference tables used by the data-description analyses.

## Analysis scripts

| Script | Purpose |
| --- | --- |
| `scripts/data_description.R` | Produces descriptive summaries of BMI, height, and weight data; estimates Cole and WHO BMI-category proportions; and fits the obesity breakpoint models. |
| `scripts/run_bootstrap_data_description.R` | Bootstraps descriptive statistics for the requested grouping variables. |
| `scripts/run_cmp_moments_model.R` | Compares phenotype means and variances between binary birth-year groups across selected ages and, optionally, sex or genotype subsets. |
| `scripts/run_bootstrap_PGS_per_YOB.R` | Bootstraps polygenic score effect and R-squared estimates within age and 5-year YOB groups. |
| `scripts/run_bootstrap_PGS_R2.R` | Bootstraps the score-by-birth-cohort model to estimate confidence intervals for R² for a selected age group and response. |
| `scripts/run_PGS_models.R` | Fits the score-by-birth-year interaction models and writes coefficient and residual-variance estimates. |
| `scripts/modelling_assumptions.R` | Summarizes score distributions by age, tests score mean and variance differences by YOB group, and fits BMI models adjusted for genetic principal components. |
| `scripts/PGS_adult_analysis.R` | Analyzes associations of polygenic scores with adult BMI and height. |
| `scripts/run_variant_level_analysis.R` | Fits YOB interaction models for variant genotypes in a selected age group and marker range. |
| `scripts/run_nt_PGS_models.R` | Fits marginal and interaction models for non-transmitted parental scores across childhood ages. |

The runner scripts accept analysis parameters and output directories through command-line arguments. Some analyses also use environment variables for local file inputs; see the input descriptions below and the variables in each script.

## Shared R helpers

### `R/analysis_functions.R`

- `get_formula()` builds the regression formula for the requested response, covariate adjustment, and score interaction.
- `update_formula()` removes terms that cannot be estimated when a model subset has no variation in a covariate.
- `std()` applies an inverse-normal rank transformation to a vector.
- `get_int_est()` estimates the difference in polygenic score effects between the binary YOB cohorts using the fitted model covariance matrix.
- `fit_PGS_gls()` fits a generalized least-squares model to estimate the effect of a polygenic score on phenotype in two YOB cohorts, including the requested residual-variance structure, and returns coefficient and variance summaries.
- `fit_PGS_gls_per_YOB()` fits a generalized least-squares model estimating the effect of the polygenic score on a phenotype separately within each value of the selected YOB variable.
- `fit_PGS_gls_per_age()` Helper to run the gls models for each age group.
- `YOB_PGS_mod()` fits marginal or interaction models for transmitted and non-transmitted scores over the selected ages.
- `run_all_PGS_marginal_models_imputed()` and `run_all_PGS_interaction_models_imputed()` helpers to run transmitted and non-transmitted polygenic score analyses.

### `R/data_description_utils.R`

- `get_source_info()` provides labels and date units for phenotype-data sources.
- `get_birth_cohort_counts()` counts measurements and participants by birth cohort.
- `compute_stats()` calculates grouped descriptive statistics for BMI, height, and weight.
- `boot_stats()` bootstraps those statistics and, when requested, contrasts the binary YOB groups.
- `get_prop_confint()` calculates binomial confidence intervals for proportions.
- `get_cole_proportions()` and `get_WHO_proportions()` classify BMI against Cole and WHO reference values and summarize category proportions.
- `comb_prop_ages()` combines proportion estimates across selected ages; `boot_comb_prop()` bootstraps the combined estimates.
- `run_gls()`, `gls_mean_model()`, `gls_var_model_unadj()`, and `gls_summary()` provide GLS fitting and summaries for mean and variance comparisons.
- `cmp_mean_YOB()` and `cmp_var_YOB()` compare phenotype means and variances between birth-year groups by age.
- `get_cohort_quantiles()` estimates age-specific phenotype quantiles by cohort, with bootstrap estimates.

### `R/input_loader.R`

`load_analysis_input()` loads the locally prepared `.RData` bundle, checks that the requested objects are present, creates `age_buckets` and `YOB_labels_binary`, and loads the Cole and WHO reference tables from `data/`.

## Local analysis inputs

By default, scripts load `data/prepared/analysis_input.RData`. Set `ANALYSIS_INPUT_FILE` to use a different local bundle. The bundle should contain the named R objects needed by each analysis:

| Object | Contents |
| --- | --- |
| `bmi_dat` | Child-level phenotype records summarized within each `(PN, age_bucket)`, including `PN`, `YOB`, `YOB_group`, `YOB_binary`, `SEX`, `age_bucket`, `age_month`, `bmi`, `log_bmi`, `weight`, `log_weight`, `height`, and `log_height`. |
| `bmi_dat_gt` | Genotyped subset with the phenotype fields above and derived outcomes such as `log_bmi_YOBresid`, `log_bmi_YOBresidstd`, and `normalized_pheno_YOBstrat`. |
| `bmi_dat_raw_analysis` | Required by the data-description workflow. Repeated height and weight measurements with the same fields as `bmi_dat`, with  source information |
| `PGS_gt` | Genetic score and covariate records keyed by `PN`, including the score columns used by the analyses (`GS`, `PGS`,`PGS_smit`,`PGS_height`,`PGS_MoBa_birth`,`PGS_MoBa_6weeks`,`PGS_MoBa_3months`,`PGS_MoBa_6months`,`PGS_MoBa_8months`,`PGS_MoBa_1year`,`PGS_MoBa_1point5years`,`PGS_MoBa_2years`,`PGS_MoBa_3years`,`PGS_MoBa_5years`,`PGS_MoBa_6years`,`PGS_MoBa_7years`,`PGS_MoBa_8years`, `PGS_nt_p`, and `PGS_nt_m`) and principal components `PC1`–`PC10`. The score selected by a runner is assigned to `PGS` before model fitting. |
| `adult_bmi_measures` | Repeated adult BMI records used by `scripts/PGS_adult_analysis.R`, with one row per measurement and fields `PN`, `age`, `SEX`,  `YOB`, and `bmi`. |
| `adult_height_measures` | Repeated adult height records used by `scripts/PGS_adult_analysis.R`, with one row per measurement and fields `PN`, `age`, `SEX`,  `YOB`, and `height`. |


`age_buckets` and `YOB_labels_binary` are created by the loader and do not need to be in the bundle. `YOB_labels_binary` is derived from `YOB_binary_cutoff` set by a runner or defaults to a cutoff of 1975; set `YOB_BINARY_CUTOFF` for other runs. The cutoff used to prepare `YOB_binary` in the bundle must match the cutoff used by the analysis.

The loader reads `cole` from `data/Cole_2012.txt` and the WHO boys and girls tables from `data/bmi-boys-z-who-2007-exp.xlsx` and `data/bmi-girls-z-who-2007-exp.xlsx`. It combines the WHO tables with `SEX` coded as 1 for boys and 2 for girls.

Additional local inputs:
- `scripts/run_variant_level_analysis.R` reads a marker summary table and per-marker genotype files. Defaults are `data/input/variant_summary.tsv` and `data/input/variant_files/`; override them with `VARIANT_SUMMARY_FILE` and `VARIANT_FILES_DIR`.

## R package requirements

The analysis code uses these CRAN packages:

- `broom`
- `data.table`
- `dplyr`
- `moments`
- `nlme`
- `readxl`
- `tibble`
- `tidyr`

Install them with:

```r
install.packages(c("broom", "data.table", "dplyr", "moments", "nlme", "readxl", "tibble", "tidyr"))
```
