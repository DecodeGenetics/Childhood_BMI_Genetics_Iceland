source(file.path("R", "input_loader.R"))
source(file.path("R", "analysis_functions.R"))
load_analysis_input(required = c("PGS_gt", "adult_bmi_measures", "adult_height_measures"))

# Prepare repeated adult BMI measurements loaded from the analysis bundle.
bmi_measures_adults <- adult_bmi_measures %>%
  mutate(age_bucket = cut(age, breaks = c(0, seq(30, 80, by = 10), Inf),
                         labels = paste0(c(18, seq(30, 80, by = 10) + 1), "-", c(seq(30, 80, by = 10), 100)))) %>%
  filter(age >= 18, age <= 69)
bmi_measures_adults_gt <- inner_join(bmi_measures_adults,PGS_gt,by='PN') %>% mutate(bmi_std=std(bmi))


adj_mod_gt_males <- lm(as.formula(paste0('log(bmi) ~ ',paste(paste0('PC',1:10),collapse='+'),' + poly(age,3)')),data=filter(bmi_measures_adults_gt,SEX==1))
adj_mod_gt_females <- lm(as.formula(paste0('log(bmi) ~ ',paste(paste0('PC',1:10),collapse='+'),' + poly(age,3)')),data=filter(bmi_measures_adults_gt,SEX==2))

pheno_dat_gt <- bind_rows(mutate(filter(bmi_measures_adults_gt,SEX==1),resid=resid(adj_mod_gt_males)),
                       mutate(filter(bmi_measures_adults_gt,SEX==2),resid=resid(adj_mod_gt_females)))%>% 
             group_by(PN,SEX,YOB,GS,PGS,PGS_smit,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10) %>% 
             summarise(pheno=mean(resid),
                       log_bmi=mean(log(bmi)),
                       age=mean(age),
                       .groups='drop') %>%
             group_by(SEX) %>%
             mutate(std_pheno=std(pheno)) %>%
             ungroup()

#estimate scaling factor for polygenic/genetic scores
lm(std_pheno~GS,data=pheno_dat_gt) %>% summary()
lm(std_pheno~PGS,data=pheno_dat_gt) %>% summary()
lm(std_pheno~PGS_smit,data=pheno_dat_gt) %>% summary()

#Estimate R2 of the different scores in adults aged 18-69 years
mod_w_cov <- lm(as.formula(paste0('log_bmi ~ ',paste(paste0('PC',1:10),collapse='+'),' + poly(age,3) + SEX')),data=pheno_dat_gt)
mod_w_GS <- lm(as.formula(paste0('log_bmi ~ GS + ',paste(paste0('PC',1:10),collapse='+'),' + poly(age,3) + SEX')),data=pheno_dat_gt)
mod_w_PGS <- lm(as.formula(paste0('log_bmi ~ PGS + ',paste(paste0('PC',1:10),collapse='+'),' + poly(age,3) + SEX')),data=pheno_dat_gt)

R2_est_dat <- tibble(R2_GS=summary(mod_w_GS)$r.squared - summary(mod_w_cov)$r.squared,
                     R2_PGS=summary(mod_w_PGS)$r.squared - summary(mod_w_cov)$r.squared)
# Estimate bootstraped confidence intervals
B <- 1000
R2_boot_estimates <- lapply(1:B,function(i){
  if(i%%100==0){
    print(i)
  }
  pheno_dat_gt_boot <- sample_n(pheno_dat_gt,size=n(),replace = T)
  mod_w_cov <- lm(as.formula(paste0('log_bmi ~ ',paste(paste0('PC',1:10),collapse='+'),' + poly(age,3) + SEX')),data=pheno_dat_gt_boot)
  mod_w_GS <- lm(as.formula(paste0('log_bmi ~ GS + ',paste(paste0('PC',1:10),collapse='+'),' + poly(age,3) + SEX')),data=pheno_dat_gt_boot)
  mod_w_PGS <- lm(as.formula(paste0('log_bmi ~ PGS + ',paste(paste0('PC',1:10),collapse='+'),' + poly(age,3) + SEX')),data=pheno_dat_gt_boot)
  tibble(iter=i,
         R2_GS=summary(mod_w_GS)$r.squared - summary(mod_w_cov)$r.squared,
         R2_PGS=summary(mod_w_PGS)$r.squared - summary(mod_w_cov)$r.squared)
}) %>% bind_rows()


summarise(R2_boot_estimates,R2_PGS_lower=quantile(R2_PGS,probs=0.025),
          R2_PGS_upper=quantile(R2_PGS,probs=0.975),
          R2_GS_lower=quantile(R2_GS,probs=0.025),
          R2_GS_upper=quantile(R2_GS,probs=0.975))

#Height analysis in adults
height_measures_adults <- as_tibble(adult_height_measures) %>%
                          group_by(PN,SEX,YOB) %>%
                          summarise(height = median(height), .groups = "drop")
height_measures_adults_gt <- inner_join(height_measures_adults,PGS_gt,by='PN') %>% mutate(height_std=std(height))

height_adj_mod_gt_males <- lm(as.formula(paste0('log(height) ~ ',paste(paste0('PC',1:10),collapse='+'))),data=filter(height_measures_adults_gt,SEX==1))
height_adj_mod_gt_females <- lm(as.formula(paste0('log(height) ~ ',paste(paste0('PC',1:10),collapse='+'))),data=filter(height_measures_adults_gt,SEX==2))

height_pheno_dat_gt <- bind_rows(mutate(filter(height_measures_adults_gt,SEX==1),resid=resid(height_adj_mod_gt_males)),
                                 mutate(filter(height_measures_adults_gt,SEX==2),resid=resid(height_adj_mod_gt_females))) %>%
                      group_by(SEX) %>%
                      mutate(std_pheno=std(resid)) %>%
                      ungroup()
#estimate scaling factor for polygenic scores
lm(std_pheno~PGS_height,data=height_pheno_dat_gt) %>% summary()


