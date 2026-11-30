################################################################
# Summarize phenotype distributions and data sources by age and birth cohort.
# Also estimate Cole/WHO category proportions and the BMI-obesity breakpoint models.
################################################################
library(broom)
library(moments)
library(dplyr)
library(data.table)
library(tidyr)
source(file.path('R','data_description_utils.R'))
source(file.path('R','input_loader.R'))
cache_dir_data <- commandArgs(TRUE)[1]
load_analysis_input(required=c('bmi_dat_raw_analysis','bmi_dat','bmi_dat_gt','PGS_gt'))

source_info <-get_source_info()
#Overview of data accuracy and source information using all data
bmi_source_info <- bind_rows(
  filter(bmi_dat_raw_analysis,!is.na(source_pre_existing)) %>%
  mutate(source=source_pre_existing),
  filter(bmi_dat_raw_analysis,is.na(source_pre_existing)) %>%
  mutate(source=source_hhbsr)
) %>% mutate(measure_id=1:n(),
             source=factor(source,levels=source_info$source),
             age_year=age_month/12) %>% 
select(PN,YOB,age_year,measure_id,source)


#BSR individuals
bmi_source_info %>% filter(grepl('BSR',source)) %>% summarise(n=length(unique(PN)))
#BSR vs BSR inexact
bmi_source_info %>% filter(grepl('BSR',source)) %>% group_by(source) %>% summarise(n=length(unique(PN)))
#HH electronic vs paper
bmi_source_info %>% filter(grepl('BSR',source)) %>% summarise(n=length(unique(PN)))

inner_join(bmi_source_info,source_info,by='source') %>%
filter(source_name=='Primary Healthcare of the Capital Area') %>%
group_by(data_type) %>%
summarise(n=length(unique(PN)))

inner_join(bmi_source_info,source_info,by='source') %>%
filter(source_name=='Reykjavík Municipal Archives') %>%
group_by(data_type) %>%
summarise(n=length(unique(PN)))



bmi_source_count <- group_by(bmi_source_info,source) %>%
                    summarise(YOB_min=min(YOB)-2, #account for the crudeness in YOB bins
                              YOB_max=max(YOB)+2,
                              age_min=min(age_year),
                              age_max=max(age_year),
                              n=n(),
                              n_id=length(unique(PN)),.groups='drop')

bmi_source_count_gt <- inner_join(bmi_source_info,distinct(PGS_gt,PN),by='PN') %>%
                        group_by(source) %>%
                        summarise(n=n(),
                                  YOB_min=min(YOB)-2, #account for the crudeness in YOB bins
                                  YOB_max=max(YOB)+2,
                                  age_min=min(age_year),
                                  age_max=max(age_year),
                                  n_id=length(unique(PN)),.groups='drop')

bmi_source_count_combined <- inner_join(bmi_source_count,bmi_source_count_gt,by='source',suffix=c('','_gt')) %>%
                             inner_join(source_info,by='source')
fwrite(bmi_source_count_combined,file.path(cache_dir_data,'bmi_source_table.tsv'),sep='\t')


inexact_info <- tibble(rec_date_of_measure=c('Extact date of measure','Year1','Year1 to Year2',
                                              'Year1 to Year2, Spring','Year1 to Year2, Autumn','Year1 to Year2, New year'),
                       example=c('23rd of February 1970','1970','1970-1971','1970-1971, Spring','1970-1971, Autumn','Dec 1970-Jan 1971'),
                       explanation=c('BMI measured at the recorded date','BMI measured in the recorded year',
                                     'BMI measured in the recorded school year','BMI measured in spring of the recorded school year',
                                     'BMI measured in autumn of the recorded school year','BMI measured around new year in the recorded school year'),
                       proxy_date_code=c('NA','9_17_6','9_1_1','9_1_5','9_25_12','9_31_12'),
                       proxy_date=c('NA','17th of June','January 1st, Year2',
                                    'May 1st, Year2','December 25th Year1','December 31st Year1'))

inexact_date_table <- mutate(bmi_dat_raw_analysis,inexact_dateOfMeas=case_when(inexact_dateOfMeas=='901' ~ '9_1_1',
                                                         inexact_dateOfMeas=='917' ~ '9_17_6',
                                                         is.na(inexact_dateOfMeas) ~ 'NA',
                                                         TRUE ~inexact_dateOfMeas)) %>%
                      count(inexact_dateOfMeas) %>%
                      mutate(p=100*n/sum(n)) %>%
                      inner_join(inexact_info,.,by=c('proxy_date_code'='inexact_dateOfMeas')) %>%
                      select(-proxy_date_code) %>%
                      bind_rows(.,tibble(rec_date_of_measure='Total number of BMI reports',example='',explanation='',
                                       proxy_date='',n=sum(.$n),p=NA))
fwrite(inexact_date_table,file.path(cache_dir_data,'inexact_date_table.tsv'),sep='\t')



#Overview of birth cohort counts using data from the analysis

YOB_breaks_10 <- c(0, seq(1920, 2020, by = 10), Inf)
YOB_labels_10 <- c('<1918', paste(seq(1918,2008,by=10),seq(1927,2017,by=10),sep='-'),'>=2018')

measures_per_PN_YOB_10 <- mutate(bmi_dat_raw_analysis,YOB_group=cut(YOB,breaks=YOB_breaks_10,labels=YOB_labels_10,right=F)) %>%
                          get_birth_cohort_counts()

measures_per_PN_YOB_10_gt <- inner_join(bmi_dat_raw_analysis,distinct(bmi_dat_gt,PN),by='PN') %>%
                          mutate(YOB_group=cut(YOB,breaks=YOB_breaks_10,labels=YOB_labels_10,right=F)) %>%
                          get_birth_cohort_counts()

measures_per_PN_YOB_binary <- mutate(bmi_dat_raw_analysis,YOB_group=YOB_binary) %>%
                              get_birth_cohort_counts()

measures_per_PN_YOB_binary_gt <- inner_join(bmi_dat_raw_analysis,distinct(bmi_dat_gt,PN),by='PN') %>%
                                 mutate(YOB_group=YOB_binary) %>%
                                 get_birth_cohort_counts()

measures_per_PN_all <- mutate(bmi_dat_raw_analysis, YOB_group='All') %>% 
                       get_birth_cohort_counts()

measures_per_PN_all_gt <- inner_join(bmi_dat_raw_analysis,distinct(bmi_dat_gt,PN),by='PN') %>%
                          mutate(YOB_group='All') %>%
                          get_birth_cohort_counts()

measures_per_PN_combined <- bind_rows(list(
'All'=bind_rows(measures_per_PN_YOB_10,measures_per_PN_YOB_binary,measures_per_PN_all),
'Genotyped'=bind_rows(measures_per_PN_YOB_10_gt,measures_per_PN_YOB_binary_gt,measures_per_PN_all_gt)),
.id='data')
fwrite(measures_per_PN_combined,file.path(cache_dir_data,'measures_per_PN.tsv'),sep='\t')



#Compute quantiles of the bmi distribution
bootstrap_iter <- 1000
cohort_quantiles_bysex <- get_cohort_quantiles(bmi_dat,B=bootstrap_iter,bysex=T)
cohort_quantiles_all <- get_cohort_quantiles(bmi_dat,B=bootstrap_iter,bysex=F)

fwrite(cohort_quantiles_bysex$boot,file = file.path(cache_dir_data,'bmi_cohort_quantiles_boot.tsv'),sep='\t')
fwrite(cohort_quantiles_bysex$est,file = file.path(cache_dir_data,'bmi_cohort_quantiles_est.tsv'),sep='\t')

fwrite(cohort_quantiles_all$boot,file = file.path(cache_dir_data,'bmi_cohort_quantiles_boot_all.tsv'),sep='\t')
fwrite(cohort_quantiles_all$est,file = file.path(cache_dir_data,'bmi_cohort_quantiles_est_all.tsv'),sep='\t')

bmi_dat_cole <- filter(bmi_dat,age_bucket %in% paste0(2:15,'years'))
cole_prop_YOB <- get_cole_proportions(bmi_dat_cole,cole,grouping_vars='YOB_group')
fwrite(cole_prop_YOB,file.path(cache_dir_data,'cole_prop_YOB.tsv'),sep='\t')

cole_prop_YOB_SEX <- get_cole_proportions(bmi_dat_cole,cole,grouping_vars=c('YOB_group','SEX'))
fwrite(cole_prop_YOB_SEX,file.path(cache_dir_data,'cole_prop_YOB_SEX.tsv'),sep='\t')

cole_prop_YOB_b <- get_cole_proportions(bmi_dat_cole,cole,grouping_vars=c('YOB_binary'))
fwrite(cole_prop_YOB_b,file.path(cache_dir_data,'cole_prop_YOB_b.tsv'),sep='\t')

cole_prop_YOB_b_SEX <- get_cole_proportions(bmi_dat_cole,cole,grouping_vars=c('YOB_binary','SEX'))
fwrite(cole_prop_YOB_b_SEX,file.path(cache_dir_data,'cole_prop_YOB_b_SEX.tsv'),sep='\t')

comb_age_groups <- paste0(7:13,'years')
cole_prop_YOB_comb <- comb_prop_ages(prop_dat=filter(cole_prop_YOB,bmi_category %in% c('Obese','Overweight+Obese'),age_bucket %in% comb_age_groups),grouping_vars = 'YOB_group',min_in_bucket = 200)
cole_prop_YOB_comb_boot <- boot_comb_prop(bmi_dat=bmi_dat_cole,ref_dat = cole,type = 'cole',grouping_vars = 'YOB_group',age_groups=comb_age_groups,B = bootstrap_iter,min_in_bucket = 200)
cole_prop_YOB_comb_all <- inner_join(cole_prop_YOB_comb,cole_prop_YOB_comb_boot,by=c('bmi_category','YOB_group'))
fwrite(cole_prop_YOB_comb_all,file.path(cache_dir_data,'cole_prop_YOB_comb.tsv'),sep='\t')

cole_prop_YOB_SEX_comb <- comb_prop_ages(prop_dat=filter(cole_prop_YOB_SEX,bmi_category %in% c('Obese','Overweight+Obese'),age_bucket %in% comb_age_groups),grouping_vars = c('YOB_group','SEX'),min_in_bucket = 200)
cole_prop_YOB_SEX_comb_boot <- boot_comb_prop(bmi_dat=bmi_dat_cole,ref_dat = cole,type = 'cole',grouping_vars = c('YOB_group','SEX'),age_groups=comb_age_groups,B = bootstrap_iter,min_in_bucket = 200)
cole_prop_YOB_SEX_comb_all <- inner_join(cole_prop_YOB_SEX_comb,cole_prop_YOB_SEX_comb_boot,by=c('bmi_category','YOB_group','SEX'))
fwrite(cole_prop_YOB_SEX_comb_all,file.path(cache_dir_data,'cole_prop_YOB_SEX_comb.tsv'),sep='\t')

WHO_prop_YOB <- get_WHO_proportions(bmi_dat=bmi_dat_cole,WHO = WHO,grouping_vars = 'YOB_group')
WHO_prop_YOB_comb <- comb_prop_ages(prop_dat=filter(WHO_prop_YOB,age_bucket %in% comb_age_groups),grouping_vars = 'YOB_group',min_in_bucket = 200)
WHO_prop_YOB_comb_boot <- boot_comb_prop(bmi_dat=bmi_dat_cole,ref_dat = WHO,type = 'WHO',grouping_vars = 'YOB_group',age_groups=comb_age_groups,B = bootstrap_iter,min_in_bucket = 200)
WHO_prop_YOB_comb_all <- inner_join(WHO_prop_YOB_comb,WHO_prop_YOB_comb_boot,by=c('bmi_category','YOB_group'))
fwrite(WHO_prop_YOB_comb_all,file.path(cache_dir_data,'WHO_prop_YOB_comb.tsv'),sep='\t')

WHO_prop_YOB_SEX <- get_WHO_proportions(bmi_dat=bmi_dat_cole,WHO = WHO,grouping_vars = c('YOB_group','SEX'))
WHO_prop_YOB_SEX_comb <- comb_prop_ages(prop_dat=filter(WHO_prop_YOB_SEX,age_bucket %in% comb_age_groups),grouping_vars = c('YOB_group','SEX'),min_in_bucket = 200)
WHO_prop_YOB_SEX_comb_boot <- boot_comb_prop(bmi_dat=bmi_dat_cole,ref_dat = WHO,type = 'WHO',grouping_vars = c('YOB_group','SEX'),age_groups=comb_age_groups,B = bootstrap_iter,min_in_bucket = 200)
WHO_prop_YOB_SEX_comb_all <- inner_join(WHO_prop_YOB_SEX_comb,WHO_prop_YOB_SEX_comb_boot,by=c('bmi_category','YOB_group','SEX'))
fwrite(WHO_prop_YOB_SEX_comb_all,file.path(cache_dir_data,'WHO_prop_YOB_SEX_comb.tsv'),sep='\t')

#Find optimal cutoff point which maximizes BMI difference between periods
bmi_dat_cole <- mutate(bmi_dat,age_year=as.numeric(gsub('\\_','\\.',gsub('year|years|plusyears','',age_bucket)))) %>%
                inner_join(cole,by=c('age_year','SEX')) %>%
                mutate(Overweight = bmi>=bmi_25 & bmi<bmi_30,
                       Obese = bmi>=bmi_30, # tek út & bmi<=bmi_35 því sleppi morbid obese flokk
                       Morbid_obese = bmi>bmi_35,
                       Underweight = bmi<bmi_18_5,
                       Normal_weight = bmi>=bmi_18_5 & bmi<bmi_25,
                       `Overweight+Obese` = bmi>=bmi_25)
YOB_values <- seq(1945,1985,by=5)
conf_cutoff <- qchisq(0.05/9,df=1,lower.tail=F)
mod_res_obese_list <- list()
pred_res_obese_list <- list()
lik_res_obese_list <- list()
for(ab in paste0(7:15,'years')){
  print(ab)
  mod_dat <- filter(bmi_dat_cole,age_bucket==ab)
  # Evaluate the breakpoint model log-likelihood at a candidate YOB cutoff.
  f <- function(c) logLik(glm(Obese ~ SEX+age_month+YOB+pmax(0,YOB-c),
                               family=binomial, data=mod_dat))[1]
  lik <- sapply(YOB_values,f)
  c0 <- YOB_values[which.max(lik)]
  lik_ratio <- 2*abs(lik[which.max(lik)]-lik)
  conf_set <- lik_ratio[lik_ratio<conf_cutoff]
  names(conf_set) <- YOB_values[lik_ratio<conf_cutoff]+5
  m  <- glm(Obese ~ SEX+age_month+YOB+pmax(0,YOB-c0),family=binomial, data=mod_dat)
  pred_res_obese_list[[ab]] <- tibble(YOB=seq(1930,2000,by=5),cutoff=c0+5,p_pred=exp(predict(m,newdata=tibble(SEX=mean(mod_dat$SEX),age_month=mean(mod_dat$age_month),YOB=seq(1930,2000,by=5),c0=c0))))
  mod_res_obese_list[[ab]] <- tidy(m) %>% mutate(cutoff=c0+5,conf_set=paste(names(conf_set),collapse=',')) #plus five because we interpret cutoff as inclusive for the later period
  lik_res_obese_list[[ab]] <- tibble(YOB=YOB_values+5,likelihood=lik,conf_cutoff=max(lik)-conf_cutoff/2)
}

pred_res_obese <-  bind_rows(pred_res_obese_list,.id='age_bucket') %>% mutate(age_bucket=factor(age_bucket,levels=age_buckets))
mod_res_obese <-  bind_rows(mod_res_obese_list,.id='age_bucket') %>% mutate(age_bucket=factor(age_bucket,levels=age_buckets))
lik_res_obese <-  bind_rows(lik_res_obese_list,.id='age_bucket') %>% mutate(age_bucket=factor(age_bucket,levels=age_buckets))
fwrite(pred_res_obese,file.path(cache_dir_data,'obese_breakpoint_model_pred.tsv'),sep='\t')
fwrite(mod_res_obese,file.path(cache_dir_data,'obese_breakpoint_model_res.tsv'),sep='\t')
fwrite(lik_res_obese,file.path(cache_dir_data,'obese_breakpoint_model_lik.tsv'),sep='\t')

