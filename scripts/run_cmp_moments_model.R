## Compare phenotype means and variances between binary YOB groups by age.
## Optional inputs select genotyped rows, sex, YOB cutoff, age range, and output directory.
library(nlme)
library(data.table)
library(dplyr)

gt <- as.logical(commandArgs(TRUE)[1])
sex <- as.numeric(commandArgs(TRUE)[2])
YOB_cutoff <- as.numeric(commandArgs(TRUE)[3])
ages <- commandArgs(TRUE)[4]
cache_dir <- commandArgs(TRUE)[5]
source(file.path('R','input_loader.R'))
source(file.path('R','data_description_utils.R'))
add_YOB_strat=T
num_PC <- 10
filtering_crit <- 'none'
YOB_binary_cutoff=YOB_cutoff
load_analysis_input(required=c('bmi_dat','bmi_dat_gt'))

if(ages=='all'){
  age_buckets_to_run <- age_buckets
}else{
  age_idx <- as.numeric(unlist(strsplit(ages,split=',')))
  age_buckets_to_run <- age_buckets[seq(age_idx[1],age_idx[2])]
}

mod_dat <- if(gt) bmi_dat_gt else bmi_dat
mod_dat <- filter(mod_dat,if(sex==0) T else SEX==sex)

print('Run mean model:')
cmp_mean_YOB_res <- cmp_mean_YOB(dat = mod_dat,YOB_labels=levels(mod_dat$YOB_binary),age_vec=age_buckets_to_run)
fwrite(cmp_mean_YOB_res,file = file.path(cache_dir,paste0('cmp_mean_YOB_',ifelse(gt,'gt','all'),'sex',sex,'_YOB',YOB_cutoff,'.tsv')),sep='\t')
print('Run variance model:')
cmp_var_YOB_res <- cmp_var_YOB(dat = mod_dat,YOB_labels=levels(mod_dat$YOB_binary),age_vec=age_buckets_to_run)
fwrite(cmp_var_YOB_res,file = file.path(cache_dir,paste0('cmp_var_YOB_',ifelse(gt,'gt','all'),'sex',sex,'_YOB',YOB_cutoff,'.tsv')),sep='\t')
