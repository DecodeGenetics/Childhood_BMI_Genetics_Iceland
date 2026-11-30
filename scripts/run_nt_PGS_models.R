## Fit marginal and PGS-by-YOB models for mean-imputed non-transmitted parental scores.
## Results cover the childhood age buckets and are saved to the supplied output directory.
library(nlme)
cache_dir <- commandArgs(TRUE)[1]

source(file.path('R','input_loader.R'))
source(file.path('R','analysis_functions.R'))
load_analysis_input(required=c('bmi_dat_gt','PGS_gt'))


PGS_all_ages_marginal_imputed <- run_all_PGS_marginal_models_imputed(bmi_dat=bmi_dat_gt,PGS_dat=PGS_gt,add_cov=c('SEX',paste0('PC',1:10)))
saveRDS(PGS_all_ages_marginal_imputed,file = file.path(cache_dir,paste0('PGS_phased_marginal_analysis_imputed.rds')))

PGS_all_ages_interaction_imputed <- run_all_PGS_interaction_models_imputed(bmi_dat=bmi_dat_gt,PGS_dat=PGS_gt,add_cov=c('SEX',paste0('PC',1:10)))
saveRDS(PGS_all_ages_interaction_imputed,file = file.path(cache_dir,paste0('PGS_phased_interaction_analysis_imputed.rds')))


