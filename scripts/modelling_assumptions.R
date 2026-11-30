########################################################################
# Check PGS distributions across birth-year groups and fit adjusted BMI models
# used to assess the assumptions of the PGS-by-YOB analyses.
########################################################################
library(broom)
library(nlme)
library(dplyr)
library(data.table)
library(tidyr)
cache_dir <- commandArgs(TRUE)[1]
source(file.path('R','input_loader.R'))
load_analysis_input(required=c('bmi_dat_gt','PGS_gt'))


# Summarize the distribution of PGS values in a dataset.
get_sumstats <- function(dat){
  summarise(dat,n=n(),
                mean=mean(PGS),
                sd=sd(PGS),
                IQR=IQR(PGS),
                min=min(PGS),
                max=max(PGS))
}

# Test whether mean PGS differs between the two binary YOB groups.
test_mean <- function(dat){
  tidy(t.test(formula=PGS~YOB_binary,data=dat))
}

# Test whether PGS variance differs between binary YOB groups and return group variances.
test_var <- function(dat){
  mod <- var.test(formula=PGS~YOB_binary,data=dat)
  var_est <- group_by(dat,YOB_binary) %>%
             summarise(N=n(),
                       Variance=var(PGS)) %>%
             ungroup() %>%
             pivot_wider(names_from='YOB_binary',values_from=c('Variance','N'),names_sep=' - ')
  out <- bind_cols(var_est,
                   tibble(estimate=mod$estimate,
                          conf.low=mod$conf.int[1],
                          conf.high=mod$conf.int[2],
                          p.value=mod$p.value),
                          n=nrow(dat))
  return(out)
}
bmi_dat_gt_w_PGS <- inner_join(bmi_dat_gt,PGS_gt,by='PN')

#Consistency of PGS distribution: Mean and variance
PGS_sumstats <- group_by(bmi_dat_gt_w_PGS,age_bucket) %>%
                get_sumstats()

PGS_sumstats_all <- distinct(bmi_dat_gt_w_PGS,PN,.keep_all = T) %>%
                    get_sumstats() %>%
                    mutate(age_bucket='All') %>%
                    select(age_bucket,everything())

bind_rows(PGS_sumstats,PGS_sumstats_all) %>%
fwrite(file.path(cache_dir,'PGS_sumstats.tsv'),sep='\t')

PGS_mean_test_dat <- group_by(bmi_dat_gt_w_PGS,age_bucket) %>%
                     group_modify(~test_mean(dat=.x)) %>%
                     ungroup()

PGS_mean_test_dat_all <- distinct(bmi_dat_gt_w_PGS,PN,.keep_all=T) %>%
                         test_mean() %>%
                         mutate(age_bucket='All') %>%
                         select(age_bucket,everything())
bind_rows(PGS_mean_test_dat,PGS_mean_test_dat_all) %>%
fwrite(file.path(cache_dir,'PGS_mean_test_YOB_binary.tsv'),sep='\t')

PGS_var_test_dat <- group_by(bmi_dat_gt_w_PGS,age_bucket) %>%
                    group_modify(~test_var(dat=.x))
PGS_var_test_dat_all <- distinct(bmi_dat_gt_w_PGS,PN,.keep_all=T) %>%
                        test_var() %>%
                        mutate(age_bucket='All') %>%
                        select(age_bucket,everything())
bind_rows(PGS_var_test_dat,PGS_var_test_dat_all) %>%
fwrite(file.path(cache_dir,'PGS_var_test_YOB_binary.tsv'),sep='\t')


mod_log <- list()
mod_log_lm <- list()
mod_log_YOBresidstd <- list()

covars <- paste0('YOB_group + SEX + PGS:YOB_binary + ',paste(paste0('PC',1:10),collapse=' + '))
for(age_group in levels(bmi_dat_gt$age_bucket)){
  print(age_group)
  if(age_group!='0months'){
    covars <- paste0('age_month + ',covars)
  }
  mod_log[[age_group]] <- gls(as.formula(paste0('log_bmi ~ ',covars)), weights=varIdent(form=~1 | YOB_group), data = filter(bmi_dat_gt_w_PGS,age_bucket==age_group))
  mod_log_lm[[age_group]] <- lm(as.formula(paste0('log_bmi ~ ',covars)), data = filter(bmi_dat_gt_w_PGS,age_bucket==age_group))
  mod_log_YOBresidstd[[age_group]] <- gls(as.formula(paste0('log_bmi_YOBresidstd ~ ',covars)), weights=varIdent(form=~1 | YOB_group), data = filter(bmi_dat_gt_w_PGS,age_bucket==age_group))
}
saveRDS(mod_log,file = file.path(cache_dir,'mod_log.rds'))
saveRDS(mod_log_lm,file = file.path(cache_dir,'mod_log_lm.rds'))
saveRDS(mod_log_YOBresidstd,file = file.path(cache_dir,'mod_log_YOBresidstd.rds'))
