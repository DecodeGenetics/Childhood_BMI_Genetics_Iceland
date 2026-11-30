## Bootstrap the PGS-by-YOB model for one age group and response.
## Writes bootstrap coefficient estimates for the requested iteration batch.
library(dplyr)
library(data.table)
library(broom)
library(nlme)
source(file.path('R','input_loader.R'))
source(file.path('R','analysis_functions.R'))
response <- commandArgs(TRUE)[1]
age_group <- commandArgs(TRUE)[2]
sex <- as.numeric(commandArgs(TRUE)[3])
cache_dir <- commandArgs(TRUE)[4]
n_iter <- as.numeric(commandArgs(TRUE)[5])
batch <- commandArgs(TRUE)[6]
score_type <- commandArgs(TRUE)[7]

print(paste0('response:',response))
print(paste0('age_group:',age_group))
print(paste0('sex:',sex))
print(paste0('cache_dir:',cache_dir))
print(paste0('n_iter:',n_iter))
print(paste0('batch:',batch))

load_analysis_input(required=c('bmi_dat_gt','PGS_gt'))
PGS_gt$PGS <- PGS_gt[,score_type]

#bootstrap R2 estimate for BMI
B <- n_iter
max_iter <- 20*B
boot_res <- list()
bmi_dat_gt_age <- filter(bmi_dat_gt,age_bucket==age_group)
i <- 1
attempts <- 0
while(i <= B & attempts <= max_iter){
  print(i)
  boot_dat <- group_by(bmi_dat_gt_age,SEX,YOB_group) %>%
              sample_n(size=n(),replace=T) %>%
              mutate(n=n()) %>%
              ungroup() %>%
              arrange(desc(n)) %>%
              select(-n)
   res <- tryCatch(
    {
      PGS_YOB_interaction <- fit_PGS_gls_per_age(bmi_dat=boot_dat, PGS_dat=PGS_gt, response=response, adj=F, int=T, age_var = 'age_bucket',YOB_int = 'YOB_binary', YOB_main='YOB_group', YOB_var = 'YOB_binary',reparam=T,sex = if(sex==0) NULL else sex, min_with_gt=0, weights = NULL,include_ages=age_group)
      PGS_YOB_interaction$beta
    },error=function(e){
      message("Error occurred: ", e$message)
      message("Retrying")
      NULL
    }
  )
  if (!is.null(res)) {
    boot_res[[i]] <- res
    i <- i + 1
  }
  attempts <- attempts + 1 
}
boot_res_dat <- bind_rows(boot_res,.id='iter')
print(paste0('Finished running ',B,' bootstrap iterations in ',attempts,' attempts'))
fwrite(boot_res_dat,file=file.path(cache_dir,paste0('PGS_YOB_interaction_R2_gt_YOB_binary_',response,'_sex',sex,'_',age_group,'_het_YOB_binary_mean_YOB_group_boot_',batch,'.tsv')),sep='\t')
