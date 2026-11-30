## Bootstrap grouped descriptive statistics for the selected phenotype table.
## Command-line inputs specify grouping variables, genotype subset, and output directory.
library(dplyr)
library(data.table)
library(broom)
library(moments)
library(tidyr)
grouping_vars <- unlist(strsplit(commandArgs(TRUE)[1],split=','))
gt <- as.logical(commandArgs(TRUE)[2])
cache_dir <- commandArgs(TRUE)[3]
source(file.path('R','input_loader.R'))
source(file.path('R','data_description_utils.R'))
load_analysis_input(required=c('bmi_dat','bmi_dat_gt'))
bootstrap_iter <- 1000
stats_age_YOB_boot <- boot_stats(if(gt) bmi_dat_gt else bmi_dat,grouping_vars=grouping_vars,B=bootstrap_iter)
fwrite(stats_age_YOB_boot,file = file.path(cache_dir,paste0('bmi_stats_groups_',paste(grouping_vars,collapse='_'),ifelse(gt,'_gt',''),'.tsv')),sep='\t')
