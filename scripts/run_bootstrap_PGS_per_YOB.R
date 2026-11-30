## Bootstrap PGS effect and variance-explained estimates within age and 5-year YOB groups.
## Select the score column and output directory through command-line arguments.
elt_name <- commandArgs(TRUE)[1]
cache_dir <- commandArgs(TRUE)[2]
score_type <- commandArgs(TRUE)[3]

source(file.path('R','input_loader.R'))
source(file.path('R','analysis_functions.R'))
load_analysis_input(required=c('bmi_dat_gt','PGS_gt'))
PGS_gt$PGS <- PGS_gt[,score_type]

B <- 1000
boot_res <- list()
boot_res_list <- list()
for(i in 1:B){
  print(i)
  boot_dat <- inner_join(bmi_dat_gt,PGS_gt,by='PN') %>%
    group_by(age_bucket,SEX,YOB_group) %>%
    sample_n(size=n(),replace=T) %>%
    mutate(n=n()) %>%
    ungroup() %>%
    arrange(desc(n)) %>%
    select(-n)
  boot_res_list[[i]] <- lapply(age_buckets, function(age_group){
    boot_dat_age <- filter(boot_dat,age_bucket==age_group)
    YOB_labels_at_age <- sort(unique(boot_dat_age$YOB_group))
    lapply(YOB_labels_at_age, function(YOB_gr){
      boot_dat_age_YOB <- filter(boot_dat_age,YOB_group==YOB_gr)
      mod <- lm(log_bmi_YOBresid~PGS,data=boot_dat_age_YOB)
      broom::tidy(mod) %>%
        mutate(var_tot=var(boot_dat_age_YOB$log_bmi_YOBresid),
               var_PGS=var(boot_dat_age_YOB$PGS),
               var_expl=estimate^2*var_PGS,
               R2=var_expl/var_tot,
               R2_mod=summary(mod)$r.squared,
               YOB_group=YOB_gr,
               n=nrow(boot_dat_age_YOB))
    }) %>% bind_rows() %>% mutate(age_bucket=age_group)
  }) %>% bind_rows() %>% mutate(iter=i)
}

point_estimate_dat <- lapply(age_buckets, function(age_group){
  boot_dat_age <- inner_join(bmi_dat_gt,PGS_gt,by='PN') %>%
                  filter(age_bucket==age_group)
  YOB_labels_at_age <- sort(unique(boot_dat_age$YOB_group))
  lapply(YOB_labels_at_age, function(YOB_gr){
    boot_dat_age_YOB <- filter(boot_dat_age,YOB_group==YOB_gr)
    mod <- lm(log_bmi_YOBresid~PGS,data=boot_dat_age_YOB)
    broom::tidy(mod) %>%
      mutate(var_tot=var(boot_dat_age_YOB$log_bmi_YOBresid),
             var_PGS=var(boot_dat_age_YOB$PGS),
             var_expl=estimate^2*var_PGS,
             R2=var_expl/var_tot,
             R2_mod=summary(mod)$r.squared,
             YOB_group=YOB_gr)
  }) %>% bind_rows() %>% mutate(age_bucket=age_group)
}) %>% bind_rows()

bind_rows(boot_res_list) %>%
filter(term=='PGS') %>%
inner_join(filter(point_estimate_dat,term=='PGS'),by=c('age_bucket','YOB_group'),suffix=c('','_est')) %>%
fwrite(file = file.path(cache_dir,'PGS_YOB_effect_R2_log_bmi_YOBresid_per_YOB_group_boot.tsv'))
