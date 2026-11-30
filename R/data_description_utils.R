
# Return descriptive metadata for the phenotype data sources.
get_source_info <- function(){
  tibble(source=c('bw','hh_newborn','hh_schoolage','2007dat','HH','BSR','BSR_inexact','ÞSKJ'),
         source_name=c('Directorate of Health', 'Primary Healthcare of the Capital Area',
                       'Primary Healthcare of the Capital Area','Primary Healthcare of the Capital Area',
                       'Primary Healthcare of the Capital Area','Reykjavík Municipal Archives','Reykjavík Municipal Archives','National Archives'),
         data_type=c('Electronic','Electronic','Electronic','Paper','Paper','Paper','Paper','Paper'),
         date_measurement_unit=c('Day','Month','Year','Week, Month or Year','Day','Day','Season or Year(s)','Day'))
}

# Summarize measurement counts, participant counts, and age coverage by birth cohort.
get_birth_cohort_counts <- function(dat){
  mutate(dat,age_year=age_month/12) %>%
    group_by(YOB_group,PN) %>%
    mutate(num_measures_PN=n()) %>%
    group_by(YOB_group) %>%
    summarise(num_measures=n(),
              num_PN=length(unique(PN)),
              YOB_min=min(YOB),
              age_min=min(age_year),
              age_max=max(age_year),
              median_age=median(age_year),
              median_num_measures_PN=median(num_measures_PN[!duplicated(PN)]),.groups='drop')
}

# Calculate grouped descriptive statistics for BMI, height, and weight.
compute_stats <- function(.x,grouping_vars){
  group_by(.x,across(all_of(grouping_vars))) %>%
    summarise(n=n(),
              mean_bmi=mean(bmi),
              geom_mean_bmi=exp(mean(log_bmi)),
              median_bmi=median(bmi),
              var_bmi=var(bmi),
              skewness_bmi=skewness(bmi),
              kurtosis_bmi=kurtosis(bmi),
              mean_height=mean(height),
              geom_mean_height=exp(mean(log_height)),
              median_height=median(height),
              var_height=var(height),
              skewness_height=skewness(height),
              kurtosis_height=kurtosis(height),
              mean_weight=mean(weight),
              geom_mean_weight=exp(mean(log_weight)),
              median_weight=median(weight),
              var_weight=var(weight),
              skewness_weight=skewness(weight),
              kurtosis_weight=kurtosis(weight),.groups='drop')
} 




# Bootstrap grouped descriptive statistics and, when requested, contrasts between YOB groups.
boot_stats <- function(.x,grouping_vars,B=100){
  set.seed(1)
  boot_dat <- lapply(1:B,function(i){
    sample_n(.x,n(),replace = T) %>% 
      compute_stats(grouping_vars=grouping_vars) %>%
      mutate(iter=i)
  }) %>% bind_rows() %>% 
    pivot_longer(cols=matches('bmi|weight|height'),names_to='stat',values_to='value')
  if('YOB_binary' %in% grouping_vars){
    grouping_vars_minus_YOB <- grouping_vars[grouping_vars!='YOB_binary'] 
    point_est_dat <- compute_stats(.x,grouping_vars=grouping_vars) %>%
      pivot_longer(cols=matches('bmi|weight|height'),names_to=c('stat'),values_to=c('estimate')) %>%
      pivot_wider(id_cols=c(grouping_vars_minus_YOB,'stat'),names_from='YOB_binary',values_from=c('estimate','n'))
    point_est_dat$diff <- point_est_dat[,paste0('estimate_',YOB_labels_binary[2]),drop=T]- point_est_dat[,paste0('estimate_',YOB_labels_binary[1]),drop=T]
    point_est_dat$prop <- point_est_dat[,paste0('estimate_',YOB_labels_binary[2]),drop=T] / point_est_dat[,paste0('estimate_',YOB_labels_binary[1]),drop=T]
    boot_dat_YOB_binary <- pivot_wider(boot_dat,id_cols=c(grouping_vars_minus_YOB,'stat','iter'),names_from='YOB_binary',values_from=c('value'))
    boot_dat_YOB_binary$diff <- boot_dat_YOB_binary[,YOB_labels_binary[2],drop=T]-boot_dat_YOB_binary[,YOB_labels_binary[1],drop=T]
    boot_dat_YOB_binary$prop <- boot_dat_YOB_binary[,YOB_labels_binary[2],drop=T] / boot_dat_YOB_binary[,YOB_labels_binary[1],drop=T]
    
    out_dat <- inner_join(boot_dat_YOB_binary,point_est_dat,by=c('stat',grouping_vars_minus_YOB),suffix=c('','_est')) %>%
      group_by(stat,across(all_of(grouping_vars_minus_YOB))) %>%
      mutate(diff_c=diff-mean(diff)) %>%
      summarise(se=sd(diff),
                diff_lower=quantile(diff,probs=0.025),
                diff_upper=quantile(diff,probs=0.975),
                prop_lower=quantile(prop,probs=0.025),
                prop_upper=quantile(prop,probs=0.975),
                pval=mean(abs(diff_c)>=abs(diff_est)),.groups='drop') %>%
      inner_join(point_est_dat,by=c(grouping_vars_minus_YOB,'stat')) %>%
      select(stat,matches(grouping_vars_minus_YOB),matches(YOB_labels_binary),diff,diff_lower,diff_upper,pval,prop,prop_lower,prop_upper)
    
  }else{
    point_est_dat <- compute_stats(.x,grouping_vars=grouping_vars) %>%
      pivot_longer(cols=matches('bmi|pheno|weight|height'),names_to='stat',values_to='estimate')
    out_dat <- group_by(boot_dat,stat, across(all_of(grouping_vars)),n) %>%
      summarise(se=sd(value),
                lower=quantile(value,probs=0.025),
                upper=quantile(value,probs=0.975),.groups='drop') %>%
      inner_join(point_est_dat,by=c(grouping_vars,'stat')) %>%
      select(stat,matches(grouping_vars),estimate,everything())
  }
  return(out_dat)
}

# Add binomial confidence intervals to grouped category-proportion estimates.
get_prop_confint <- function(obesity_dat_summary){
  #Compute confidence intervals for each proportion in each BMI category, age group and YOB group
  lapply(1:nrow(obesity_dat_summary), function(i){
    mod_res <- tidy(binom.test(x=obesity_dat_summary$n[i],n=obesity_dat_summary$n_age_bucket[i]))
  }) %>% bind_rows() %>%
  bind_cols(obesity_dat_summary)
}
# Classify BMI using Cole reference values and calculate grouped category proportions.
get_cole_proportions <- function(bmi_dat,cole,grouping_vars,bmi_cat=NULL){
  if(is.null(bmi_cat)){
    bmi_cat <- c('Underweight','Normal_weight','Overweight','Obese','Morbid_obese','Overweight+Obese')
  }
  #Compute proportions in different BMI categories based on Cole et al
  cole_prop <- mutate(bmi_dat,age_year=as.numeric(gsub('\\_','\\.',gsub('year|years|plusyears','',age_bucket)))) %>%
                inner_join(cole,by=c('age_year','SEX')) %>%
                mutate(Overweight = bmi>=bmi_25 & bmi<bmi_30,
                       Obese = bmi>=bmi_30, # tek út & bmi<=bmi_35 því sleppi morbid obese flokk
                       Morbid_obese = bmi>bmi_35,
                       Underweight = bmi<bmi_18_5,
                       Normal_weight = bmi>=bmi_18_5 & bmi<bmi_25,
                       `Overweight+Obese` = bmi>=bmi_25) %>%
                pivot_longer(cols=bmi_cat,
                             names_to='bmi_category',values_to='is_in_category') %>%
                group_by(age_bucket,across(all_of(c('bmi_category',grouping_vars)))) %>%
                summarise(n=sum(is_in_category),
                          n_age_bucket=n(),
                          p=n/n_age_bucket,
                          .groups='drop') 
              
  cole_prop_stats <- get_prop_confint(cole_prop) %>%
                     select(age_bucket,matches(grouping_vars),bmi_category,n,n_age_bucket,p,conf.low,conf.high)
  return(cole_prop_stats)
}

# Classify BMI using WHO reference values and calculate grouped category proportions.
get_WHO_proportions <- function(bmi_dat,WHO,grouping_vars){
  #Compute proportions in different BMI categories based on Cole et al
  who_prop <- mutate(bmi_dat,age_month_rounded=round(age_month)) %>%
    inner_join(WHO,by=c('SEX','age_month_rounded'='Month')) %>%
    mutate(Obese=bmi>SD2,
           `Overweight+Obese`=bmi>SD1) %>%
    group_by(age_bucket,across(all_of(grouping_vars))) %>%
    mutate(n_age_bucket=n()) %>%
    ungroup() %>%
    pivot_longer(cols=c('Obese','Overweight+Obese'),
                 names_to='bmi_category',values_to='is_in_category') %>%
    group_by(age_bucket,bmi_category,across(all_of(grouping_vars))) %>%
    summarise(n=sum(is_in_category),
              n_age_bucket=n(),
              p=n/n_age_bucket,
              .groups='drop') 
  
  who_prop_stats <- get_prop_confint(who_prop) %>%
                    select(age_bucket,bmi_category,matches(grouping_vars),n,n_age_bucket,p,conf.low,conf.high)
  return(who_prop_stats)
}

# Combine age-specific proportions where each age bucket has sufficient observations.
comb_prop_ages <- function(prop_dat,grouping_vars,min_in_bucket=400){
  filter(prop_dat, n_age_bucket>min_in_bucket) %>%
  group_by(bmi_category,across(all_of(grouping_vars))) %>%
  summarise(n_tot=sum(n_age_bucket),
            n_min=min(n_age_bucket),
            n_max=max(n_age_bucket),
            n_groups=n(),
            p_mean=mean(p),.groups='drop') %>%
  filter(n_min>min_in_bucket & n_groups==max(n_groups))
}

# Bootstrap combined BMI-category proportions across the requested age groups.
boot_comb_prop <- function(bmi_dat,ref_dat,type,grouping_vars,age_groups,B=1000,min_in_bucket=400){
  out_list <- list()
  bmi_dat_age <- filter(bmi_dat,age_bucket %in% age_groups)
  for(i in 1:B){
    bmi_dat_boot <- group_by(bmi_dat_age,age_bucket,across(all_of(grouping_vars))) %>%
                    sample_n(size=n(),replace=T) %>%
                    ungroup()
    if(type=='cole'){
      prop_dat <- get_cole_proportions(bmi_dat=bmi_dat_boot,cole=ref_dat,grouping_vars=grouping_vars,bmi_cat=c('Obese','Overweight+Obese'))
    }else if(type=='WHO'){
      prop_dat <- get_WHO_proportions(bmi_dat=bmi_dat_boot,WHO=ref_dat,grouping_vars=grouping_vars)
    }
    out_list[[i]] <- comb_prop_ages(prop_dat=prop_dat,grouping_vars=grouping_vars,min_in_bucket=min_in_bucket)
  }
  bind_rows(out_list,.id='iter') %>%
  group_by(bmi_category,across(all_of(grouping_vars))) %>%
  summarise(mean=mean(p_mean),
            lower=quantile(p_mean,probs=0.025),
            upper=quantile(p_mean,probs=0.975),.groups='drop')
}

# Fit a generalized least-squares model for a phenotype mean across binary YOB groups.
run_gls <- function(mod_dat,pheno,mean_adj){
  f <- paste0(pheno,' ~ YOB_binary')
  if(length(mean_adj)>0){
    f <- paste0(f,'+',paste(mean_adj,collapse=' + '))
  }
  mod <- gls(as.formula(f),weights=varIdent(form=~1 | YOB_group),data=mod_dat,control = glsControl(opt = "optim"))
  return(mod)
}

# Fit and summarize an adjusted or unadjusted GLS mean model.
gls_mean_model <- function(mod_dat,pheno,mean_adj){
  mod <- run_gls(mod_dat,pheno,mean_adj)
  gls_summary(mod) %>% mutate(pheno=pheno,adj=length(mean_adj)>0)
}


# Fit a GLS exponential variance model and compare it with a constant-variance model.
gls_var_model_unadj <- function(mod_dat,pheno,mean_adj){
  mean_f <- paste0(pheno,'~YOB_binary')
  if(!is.null(mean_adj)){
    mean_f <- paste0(mean_f,' + ',paste(mean_adj,collapse='+'))
  }
  mod_dat <- mutate(mod_dat,YOB_binary_num=as.numeric(YOB_binary==YOB_labels_binary[2]))
  pheno_mod <- gls(model=as.formula(mean_f),weights=varExp(form=~YOB_binary_num),data=mod_dat,control = glsControl(opt = "optim")) 
  pheno_mod_null <- gls(model=as.formula(mean_f),data=mod_dat,control = glsControl(opt = "optim")) 
  gls_anova <- anova(pheno_mod, pheno_mod_null)
  alpha_ci <- exp(intervals(pheno_mod)$varStruct)^2
  alpha_ci_out <- as_tibble(t(alpha_ci[1,])) %>%
                  mutate(X2=gls_anova$L.Ratio[2],
                         pval=gls_anova$`p-value`[2]) %>%
                  select(alpha=est.,alpha_lower=lower,alpha_upper=upper,X2,pval)
  return(alpha_ci_out)
} 

# Extract coefficient estimates and log p-values from a fitted GLS model.
gls_summary <- function(mod,mod_dat){
  beta_res <- as.data.frame(summary(mod)$tTable)
  beta_res <- as_tibble(beta_res) %>%
    mutate(term=row.names(beta_res),
           log10_pval=pchisq(Value^2/Std.Error^2,df=1,lower.tail=F,log.p=T)*log10(exp(1)))
}


# Compare phenotype means between YOB groups for each requested age bucket.
cmp_mean_YOB <- function(dat,YOB_labels,age_vec){
  lapply(age_vec,function(age){
    print(age)
    dat_age <- filter(dat,age_bucket==age)
    phenos <- c('log_height','log_weight','log_bmi')
    lapply(phenos,function(ph){
      print(ph)
      adj_vars <- c(if(age=='0months') NULL else 'age_month',if(length(unique(dat$SEX))==1) NULL else 'SEX')
      print(adj_vars)
      mod_unadj <- gls_mean_model(mod_dat=dat_age,pheno=ph,mean_adj=NULL)
      mod <- gls_mean_model(mod_dat=dat_age,pheno=ph,mean_adj=adj_vars)
      bind_rows(mod_unadj,mod)
    }) %>% bind_rows() %>% mutate(n_pre=sum(dat_age$YOB_binary==YOB_labels[1]),
                                  n_post=sum(dat_age$YOB_binary==YOB_labels[2]),
                                  age_bucket=age)
  }) %>% bind_rows() %>% mutate(age_bucket=factor(age_bucket,levels=age_vec))
}

# Compare phenotype variances between YOB groups for each requested age bucket.
cmp_var_YOB <- function(dat,YOB_labels,age_vec){
  lapply(age_vec,function(age){
    print(age)
    dat_age <- filter(dat,age_bucket==age)
    phenos <- c('log_height','log_weight','log_bmi')
    lapply(phenos,function(ph){
      print(ph)
      adj_vars <- c(if(age=='0months') NULL else 'age_month',if(length(unique(dat$SEX))==1) NULL else 'SEX')
      mod_unadj <- gls_var_model_unadj(mod_dat=dat_age,pheno = ph,mean_adj=adj_vars) %>% mutate(ph=ph,adj=F)
      mod_unadj
    }) %>% bind_rows() %>% mutate(n_pre=sum(dat_age$YOB_binary==YOB_labels[1]),
                                  n_post=sum(dat_age$YOB_binary==YOB_labels[2]),
                                  age_bucket=age)
  }) %>% bind_rows() %>% mutate(age_bucket=factor(age_bucket,levels=age_vec))
}

# Calculate age- and cohort-specific phenotype quantiles with bootstrap estimates.
get_cohort_quantiles <- function(dat,B,bysex=T){
  if(bysex==T){
    cohort_quantiles_est <- group_by(dat,age_bucket,SEX,YOB_binary)
  }else{
    cohort_quantiles_est <- group_by(dat,age_bucket,YOB_binary)
  }
  cohort_quantiles_est <- summarise(cohort_quantiles_est,median_age_month=median(age_month),
              height_5=quantile(height,probs=0.05),
              height_50=quantile(height,probs=0.5),
              height_95=quantile(height,probs=0.95),
              weight_5=quantile(weight,probs=0.05),
              weight_50=quantile(weight,probs=0.5),
              weight_95=quantile(weight,probs=0.95),
              bmi_5=quantile(bmi,probs=0.05),
              bmi_50=quantile(bmi,probs=0.5),
              bmi_95=quantile(bmi,probs=0.95),
              n=n(),.groups='drop')
  set.seed(1)
  cohort_quantiles_boot <- lapply(age_buckets,function(age){
    print(age)
    dat_age <- filter(dat,age_bucket==age)
    lapply(1:B,function(iter){
      idx <- sample(1:nrow(dat_age),size=nrow(dat_age),replace=T)
      dat_age_boot <- slice(dat_age,idx)
      if(bysex==T){
        dat_age_boot <- group_by(dat_age_boot,age_bucket,SEX,YOB_binary)
      }else{
        dat_age_boot <- group_by(dat_age_boot,age_bucket,YOB_binary)
      }
      summarise(dat_age_boot,median_age_month=median(age_month),
                  height_5=quantile(height,probs=0.05),
                  height_50=quantile(height,probs=0.5),
                  height_95=quantile(height,probs=0.95),
                  weight_5=quantile(weight,probs=0.05),
                  weight_50=quantile(weight,probs=0.5),
                  weight_95=quantile(weight,probs=0.95),
                  bmi_5=quantile(bmi,probs=0.05),
                  bmi_50=quantile(bmi,probs=0.5),
                  bmi_95=quantile(bmi,probs=0.95),
                  n=n(),.groups='drop') %>%
        mutate(iter=iter)
    }) %>% bind_rows()
  }) %>% bind_rows()
  return(list(boot=cohort_quantiles_boot ,
              est=cohort_quantiles_est))
}






