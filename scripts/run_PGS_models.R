## Fit PGS-by-YOB interaction models for a selected response and score column.
## Writes coefficient and residual-variance summaries for each model run.
library(nlme)
response <- commandArgs(TRUE)[1]
score_type <- commandArgs(TRUE)[2]
sex <- commandArgs(TRUE)[3]
het_var <- commandArgs(TRUE)[4]
mean_var <- commandArgs(TRUE)[5]
cache_dir <- commandArgs(TRUE)[6]


source(file.path('R','input_loader.R'))
source(file.path('R','analysis_functions.R'))
load_analysis_input(required=c('bmi_dat_gt','PGS_gt'))
PGS_gt$PGS <- PGS_gt[,score_type,drop=T]
PGS_YOB_interaction <- fit_PGS_gls_per_age(bmi_dat=bmi_dat_gt, PGS_dat=PGS_gt, response=response, 
                                           adj=!grepl('resid|YOBstrat',response), int=T, age_var = 'age_bucket',
                                           YOB_int = 'YOB_binary', YOB_main=mean_var, YOB_var = het_var,
                                           reparam=T,sex = if(sex==0) NULL else sex, min_with_gt=0, weights = NULL)
fwrite(PGS_YOB_interaction$beta,file=file.path(cache_dir,paste0('PGS_YOB_interaction_gt_YOB_binary_',response,'_sex',sex,'_het_',het_var,'_mean_',mean_var,'_beta.tsv')),sep='\t')
fwrite(PGS_YOB_interaction$sigma,file=file.path(cache_dir,paste0('PGS_YOB_interaction_gt_YOB_binary_',response,'_sex',sex,'_het_',het_var,'_mean_',mean_var,'_sigma.tsv')),sep='\t')
