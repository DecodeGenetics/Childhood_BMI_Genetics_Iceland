## Fit PGS-by-YOB interaction models for individual variant genotypes.
## Command-line inputs select an age bucket, marker range, and output directory.
library(dplyr)
library(data.table)
library(broom)
library(nlme)
age_group <- commandArgs(TRUE)[1]
min_idx <- as.numeric(commandArgs(TRUE)[2])
max_idx <- as.numeric(commandArgs(TRUE)[3])
cache_dir <- commandArgs(TRUE)[4]

source(file.path('R','input_loader.R'))
source(file.path('R','analysis_functions.R'))
load_analysis_input(required=c('bmi_dat_gt','PGS_gt'))

PGS_markers <- fread(Sys.getenv('VARIANT_SUMMARY_FILE', 'data/input/variant_summary.tsv')) %>%
               as_tibble()
marker_path <- Sys.getenv('VARIANT_FILES_DIR', 'data/input/variant_files')
marker_files <- list.files(marker_path)

marker_in_files <- lapply(marker_files,function(f){
  fread(file.path(marker_path,f),nrows = 1) %>%
    select(marker=Marker)
}) %>% rbindlist() %>%
  as_tibble() %>%
  mutate(marker_file=marker_files)

marker_files_for_PGS <- inner_join(marker_in_files,select(PGS_markers,marker=marker_daisy),by='marker') %>%
                        slice(seq(min_idx,max_idx,by=1)) #restrict to markers for this run

bmi_dat_gt_age <-  filter(bmi_dat_gt,age_bucket==age_group) %>%
                   group_by(YOB_group) %>%
                   mutate(n=n()) %>%
                   ungroup() %>%
                   arrange(desc(n)) %>%
                   select(-n,-matches('PC|PGS'))
gt_YOB_interaction_res <- lapply(1:nrow(marker_files_for_PGS),function(i){
  print(i)
  gt_dat <- fread(file.path(marker_path,marker_files_for_PGS$marker_file[i])) %>%
            as_tibble() %>%
            filter(Pat_min>=0 & Mat_min>=0) %>%
            mutate(gt=round(Pat_min + Mat_min),
                   gt_c=gt-mean(gt,na.rm=T))
  PGS_YOB_interaction <- fit_PGS_gls_per_age(bmi_dat=bmi_dat_gt_age, PGS_dat=mutate(gt_dat,PGS=gt) %>% inner_join(select(PGS_gt,PN,matches('PC')),by='PN'),
                                             response='log_bmi', adj=T, int=T, age_var = 'age_bucket',YOB_int = 'YOB_binary', YOB_main='YOB_group', YOB_var = 'YOB_group',reparam=T,sex = NULL, min_with_gt=0, weights = NULL,include_ages =age_group)
  mutate(PGS_YOB_interaction$beta,marker=marker_files_for_PGS$marker[i],marker_file=marker_files_for_PGS$marker_file[i])
}) %>% bind_rows()

fwrite(gt_YOB_interaction_res ,file=file.path(cache_dir,paste0('gt_YOB_interaction_YOB_binary_log_bmi_sex0_',age_group,'_mean_YOB_group_markers_',min_idx,'_to_',max_idx,'.tsv')),sep='\t')
