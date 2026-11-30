# Analysis helpers for the interaction analysis.
suppressPackageStartupMessages({
  library(dplyr)
  library(data.table)
  library(tidyr)
  library(tibble)
  library(broom)
  library(nlme)
})
# Build the regression formula for the requested outcome, covariates, and PGS interaction.
get_formula <- function(response,adj,int,adj_only=F){
  f <- paste0(response,' ~ ')
  if(adj){
    f <- paste0(f,'age_month_c:YOB_int_c + as.factor(YOB_main)')
    f <- paste0(f,'+ ',paste(paste0('PC',1:10,collapse=' + ')))

    if(!grepl('normalized',response)){
      f <- paste0(f,' + SEX')
    }
  }
  if(!adj_only){
    if(int){
      if(adj | grepl('YOB',response)){
        f <- paste0(f,' + PGS_c:YOB_int_c')
      }else{
        f <- paste0(f,' + as.factor(YOB_main) + PGS_c:YOB_int_c')
      }
      
    }else{
      f <- paste0(f,' + PGS_c')
    }
  }
  return(f)
}

# Apply an inverse-normal rank transformation while preserving missing values.
std <- function(x) {
  I <- !is.na(x)
  r <- rank(x[I])
  z <- qnorm(r / (sum(I) + 1))
  y <- x
  y[I] <- z
  return(y)
}


# Remove model terms that cannot be estimated because a covariate is constant.
update_formula <- function(mod_dat,f){
  if(length(unique(mod_dat$YOB_main))==1){ #check if YOB_main is trivial
    f <- gsub('as\\.factor\\(YOB_main\\)','',f)
    f <- gsub('\\+  \\+','\\+',f)
  }
  if(length(unique(mod_dat$SEX))==1){ #check if SEX is trivival
    f <- gsub('SEX \\+ ','',f)
  }
  if(length(unique(mod_dat$age_month))==1){ #check if age_month is trivival
    f <- gsub('age_month \\+ ','',f)
    f <- gsub('age_month_c:YOB_int_c \\+ ','',f) # remove age_month if reparam=T
  }
  if(grepl('~ $',f)){ # if right side is empty, add 1 to include intercept
    f <- paste0(f,'1')
  }
  if(grepl('\\+ $',f)){ # if right side is empty, add 1 to include intercept
    f <- gsub('\\+ $','',f)
  }
  return(f)
}


# Estimate and test the difference in PGS effects between the two YOB groups.
get_int_est <- function(gls_mod,mod_dat,pattern='PGS'){
  est_beta <- summary(gls_mod)$coefficients
  V_beta <- summary(gls_mod)$varBeta 
  v1 <- names(est_beta)[grepl(pattern,names(est_beta)) & grepl(YOB_labels_binary[2],names(est_beta))]
  v2 <- names(est_beta)[grepl(pattern,names(est_beta)) & grepl(YOB_labels_binary[1],names(est_beta))]
  int_est_dat <- lapply(1:length(v1),function(i){
    se_diff <- sqrt(V_beta[v1[i],v1[i]] + V_beta[v2[i],v2[i]] - 2*V_beta[v1[i],v2[i]])
    beta_diff <- est_beta[v1[i]] - est_beta[v2[i]]
    X2 <- beta_diff^2/(se_diff^2)
    log_pval <- pchisq(X2,df=1,lower.tail=F,log.p = T)
    tibble(estimate=beta_diff,se=se_diff,t_value=X2,pval=exp(log_pval),
           term='PGS_effect_diff',log10_pval=log_pval/log(10))
  }) %>% bind_rows()
  return(int_est_dat)
}



# Fit one generalized least-squares PGS model and summarize coefficients and variance estimates.
fit_PGS_gls <- function(mod_dat,response,adj,int,min_with_gt,reparam=T){
  if('weight' %in% names(mod_dat)){
    weights <- mod_dat$weight
  }else{
    weights <- NULL
  }
  if(reparam){
    f <- get_formula(response=response,adj=adj,int=int)
  }else{
    f <- get_formula(response=response,adj=adj,int=int)
  }
  
  f <- update_formula(f,mod_dat = mod_dat)
  binary_var <- inherits(mod_dat$YOB_var,'factor') & (nlevels(mod_dat$YOB_var)==2)
  continuous_var <- inherits(mod_dat$YOB_var,'numeric')
  no_var <- all(mod_dat$YOB_var==0)
  print(f)
  if(nrow(mod_dat)>min_with_gt){
    if(continuous_var){
      mod <- gls(as.formula(f), weights=varExp(form=~YOB_var), data = mod_dat)
    }else if(no_var){
      mod <- gls(as.formula(f), data = mod_dat)
    }else{
      mod <- tryCatch(
        {
          gls(as.formula(f), weights=varIdent(form=~1 | YOB_var), data = mod_dat)
        },error=function(e){
          message("Error occurred: ", e$message)
          message("Fallback: fixed variance")
          gls(as.formula(f), data = mod_dat)
        })
    }
  }else{
    return(NULL)
  }
  beta_res <- as.data.frame(summary(mod)$tTable)
  beta_res <- as_tibble(beta_res) %>%
              mutate(term=row.names(beta_res),
                     log10_pval=pchisq(Value^2/Std.Error^2,df=1,lower.tail=F,log.p=T)*log10(exp(1)))
  names(beta_res) <- c('estimate','se','t_value','pval','term','log10_pval')
  var_PGS_pre <- var(mod_dat$PGS[mod_dat$YOB_int==YOB_labels_binary[1]])
  var_PGS_post <- var(mod_dat$PGS[mod_dat$YOB_int==YOB_labels_binary[2]])
  var_PGS <- var(mod_dat$PGS)
  n_pre <- sum(mod_dat$YOB_int==YOB_labels_binary[1])
  n_post <- sum(mod_dat$YOB_int==YOB_labels_binary[2])
  n <- nrow(mod_dat)
  if(reparam){
    beta_res <- bind_rows(beta_res,get_int_est(mod,mod_dat))
  }
  beta_res <- mutate(beta_res,AIC=AIC(mod),BIC=BIC(mod),var_PGS_pre=var_PGS_pre,var_PGS_post=var_PGS_post,var_PGS=var_PGS,
                              n_pre=n_pre,n_post=n_post,n=n)
  var_params <- coef(mod$modelStruct,unconstrained=F)
  print(var_params)
  if(binary_var){ #If more than one YOB level
    alt_level <- gsub('varStruct\\.','',names(var_params))
    print(alt_level)
    sigma_res <- distinct(mod_dat,age_bucket,YOB_group,YOB_binary) %>%
                 mutate(scaling_factor=if(is.null(var_params)) 1 else ifelse(YOB_binary==alt_level,as.numeric(var_params),1),sigma=mod$sigma)
  }else if(continuous_var){
    sigma_res <- mutate(mod_dat,YOB=ifelse(YOB_group=='<1918',1915,ifelse(YOB_group=='>=2003',2005,YOB))) %>% 
                 distinct(age_bucket,YOB_group,YOB) %>%
                 mutate(scaling_factor=exp(var_params*(YOB-mean(mod_dat$YOB))/sd(mod_dat$YOB)),sigma=mod$sigma)
                 
  }else if(no_var){
    sigma_res <- distinct(mod_dat,age_bucket,YOB_group) %>% mutate(scaling_factor=1,sigma=mod$sigma)
  }else{
    sigma_res <- tibble(age_bucket=unique(mod_dat$age_bucket),YOB_group=names(var_params),scaling_factor=var_params,sigma=mod$sigma) %>% 
      mutate(YOB_group=gsub('varStruct\\.','',YOB_group))
  }
  return(list(beta=beta_res,sigma=select(sigma_res,age_bucket,YOB_group,scaling_factor,sigma)))
}



# Fit the PGS model separately within each level of the selected YOB variable.
fit_PGS_gls_per_YOB <- function(mod_dat,response,adj,int,min_with_gt,reparam){
  beta_res_list <- list()
  sigma_res_list <- list()
  YOB_int_vals <- unique(mod_dat$YOB_int)
  for(YOB_int_val in YOB_int_vals){
    mod <- fit_PGS_gls(filter(mod_dat,YOB_int==YOB_int_val),response=response,adj=adj,int=int,min_with_gt=min_with_gt,reparam=reparam)
    beta_res_list[[YOB_int_val]] <- mod$beta
    sigma_res_list[[YOB_int_val]] <- mod$sigma
  }
  return(list(beta=bind_rows(beta_res_list,.id='YOB_int'),
              sigma=bind_rows(sigma_res_list,.id='YOB_int')))
}


# Join phenotype and PGS data, prepare model variables, and fit the model by age bucket.
fit_PGS_gls_per_age <- function(bmi_dat, PGS_dat, response, adj, int, age_var, YOB_main, YOB_var, YOB_int,min_with_gt,reparam,sex=NULL,include_ages=NULL,weights=NULL){
  #set age and YOB variable according to input arguments
  bmi_dat$age_bucket <- bmi_dat[, age_var, drop = T]
  bmi_dat$YOB_main <- bmi_dat[, YOB_main, drop = T] #YOB variable for main effect
  bmi_dat$YOB_int <- bmi_dat[, YOB_int, drop = T] #YOB variable for interaction
  if(!is.null(YOB_var)){
    bmi_dat$YOB_var <- bmi_dat[, YOB_var, drop = T] #YOB variable for correlation structure
  }else{
    bmi_dat$YOB_var <- 0
  }

  if(!is.null(include_ages)){
    print(include_ages)
    bmi_dat <- filter(bmi_dat,age_bucket %in% include_ages)
  }else{
    include_ages <- levels(bmi_dat$age_bucket) 
  }
  if(!is.null(sex)){
    bmi_dat <- filter(bmi_dat,SEX==sex) %>%
               group_by(age_bucket) %>%
               mutate(log_bmi_YOBresidstd=as.numeric(scale(log_bmi_YOBresidstd))) %>% #standardize again when restricting to a particular sex
               ungroup()
    print(bmi_dat)
    print(as.data.frame(count(bmi_dat,YOB_group)))
  }
  #Loop through each age bucket and YOB group
  beta_res_list <- list()
  sigma_res_list <- list()
  for(age_group in include_ages){
    print(age_group)
    mod_dat <- filter(bmi_dat, age_bucket==age_group) %>%
               inner_join(PGS_dat, by='PN') %>%
               filter(!is.na(PGS)) %>%
               mutate(PGS_c=PGS-mean(PGS), #mean center PGS and YOB
                      YOB_int_c=if(inherits(YOB_int,'factor')) YOB_int else YOB_int-(YOB_binary_cutoff-2)) %>% #center YOB at 1973 for all age groups
               mutate(age_month_c=age_month-mean(age_month,na.rm=T))
    
    if(!is.null(YOB_var)){
      if(YOB_var=='YOB'){
        mod_dat$YOB_var <- as.numeric(scale(mod_dat$YOB_var))
      }
    } 
    if(!is.null(weights)){
      mod_dat <- inner_join(mod_dat,weights,by=c('PN','age_bucket'))
    }
    if(int){
      mod_res <- fit_PGS_gls(mod_dat=mod_dat,response=response,adj=adj,int=int,min_with_gt=min_with_gt,reparam=reparam)
    }else{
      mod_res <- fit_PGS_gls_per_YOB(mod_dat=mod_dat,response=response,adj=adj,int=int,min_with_gt=min_with_gt,reparam=reparam)
    }
    print(mod_res$sigma)
    beta_res_list[[age_group]] <- mod_res$beta
    sigma_res_list[[age_group]] <- mod_res$sigma
  }
  print(bmi_dat)
  beta_res <- bind_rows(beta_res_list,.id='age_bucket') %>%
              mutate(age_bucket=factor(age_bucket,levels=levels(bmi_dat$age_bucket))) %>%
              select(age_bucket,term,everything())
  sigma_res <- bind_rows(sigma_res_list,.id='age_bucket') %>%
               mutate(age_bucket=factor(age_bucket,levels=levels(bmi_dat$age_bucket)))
  if(int){
    sigma_res <- left_join(distinct(bmi_dat,YOB_group,age_bucket),sigma_res,by=c('YOB_group','age_bucket')) %>%
                 mutate(scaling_factor=ifelse(is.na(scaling_factor),1,scaling_factor)) %>% # set scaling factor of reference YOB_group to 1
                 group_by(age_bucket) %>%
                 mutate(sigma=unique(sigma[!is.na(sigma)])) %>% #set the overall sigma for rows of the reference YOB group 
                 ungroup()
  }else{
    sigma_res <-left_join(distinct(bmi_dat,YOB_group,YOB_int,age_bucket),sigma_res,by=c('YOB_group','YOB_int','age_bucket')) %>%
                mutate(scaling_factor=ifelse(is.na(scaling_factor),1,scaling_factor)) %>% # set scaling factor of reference YOB_group to 1
                group_by(age_bucket,YOB_int) %>%
                mutate(sigma=unique(sigma[!is.na(sigma)])) %>% #set the overall sigma for rows of the reference YOB group 
                ungroup()
  }
  sigma_res <- mutate(sigma_res,YOB_group=factor(YOB_group,levels=levels(bmi_dat$YOB_group))) %>%
               arrange(age_bucket,YOB_group)
  return(list('beta'=beta_res,'sigma'=sigma_res))
}


#Non-transmitted PGS analysis

# Fit marginal or YOB-interaction models for transmitted and non-transmitted PGS across ages.
YOB_PGS_mod <- function(mod_dat,cov,ages=NULL,no_age_month=F,int=F,pattern,get_mod_obj=F){
  if(is.null(ages)){
    ages <- age_buckets
  }
  nt_mod_output <- lapply(ages,function(age){
    print(age)
    cov_f <- paste(c(cov,'YOB_group'),collapse=' + ')
    if(age!='0months' & !no_age_month){
      if(int){
        cov_f <- paste0('age_month:YOB_binary + ',cov_f) 
      }else{
        cov_f <- paste0('age_month + ',cov_f) 
      }
    }
    print(cov_f)
    control_gls <- glsControl(maxIter = 1000, msMaxIter = 1000)
    mod_dat_age <- filter(mod_dat,age_bucket==age) %>% mutate(YOB_c=YOB-mean(YOB),YOB2_c=YOB_c^2,YOB3_c=YOB_c^3)
    mod <- gls(as.formula(paste0('log_bmi ~ ',cov_f)),weights=varIdent(form=~1 | YOB_group),data=mod_dat_age,control=control_gls)
    mod_coef <- as.data.frame(summary(mod)$tTable)
    mod_coef <- mutate(mod_coef,term=row.names(mod_coef),log10_pval=pchisq(Value^2/(Std.Error^2),df=1,lower.tail=F,log.p = T)*log10(exp(1))) %>% as_tibble()
    names(mod_coef) <- c('estimate','se','t_value','pval','term','log10_pval')
    if(int){
      int_est <- get_int_est(mod,mod_dat,pattern=pattern)
      if(any(grepl('nt_p',cov)) & any(grepl('nt_m',cov))){
        int_est$term <- c('PGS_effect_diff_nt_p','PGS_effect_diff_nt_m')
      }else{
        int_est$term <- case_when(any(grepl('nt_p',cov)) ~ 'PGS_effect_diff_nt_p',
                                  any(grepl('nt_m',cov)) ~ 'PGS_effect_diff_nt_m',
                                  any(grepl('nt',cov)) ~ 'PGS_effect_diff_nt',
                                  TRUE ~ 'PGS_effect_diff')
      }
      mod_coef <- bind_rows(mod_coef,int_est)
    }
    if(get_mod_obj){
      return(mod)
    }else{
      return(as_tibble(mod_coef) %>% mutate(age_bucket=age,n=nrow(mod_dat_age),n_nt_p=sum(!is.na(mod_dat_age$PGS_nt_p_org)),n_nt_m=sum(!is.na(mod_dat_age$PGS_nt_m_org))))
    }
  })
  if(get_mod_obj){
    return(nt_mod_output)
  }else{
    return(bind_rows(nt_mod_output) %>% mutate(age_bucket=factor(age_bucket,levels=ages)))
  }
}


# Fit the marginal non-transmitted PGS model across ages.
run_all_PGS_marginal_models_imputed <- function(bmi_dat,PGS_dat,ages=NULL,add_cov=NULL,no_age_month = F,...){
  mod_dat <- inner_join(bmi_dat,PGS_dat,by='PN') %>% 
             mutate(PGS_nt_m_org=PGS_nt_m,PGS_nt_p_org=PGS_nt_p,
                    PGS_nt_m=ifelse(is.na(PGS_nt_m),mean(PGS_nt_m,na.rm=T),PGS_nt_m),
                    PGS_nt_p=ifelse(is.na(PGS_nt_p),mean(PGS_nt_p,na.rm=T),PGS_nt_p))
  PGS_marginal_cmp <- YOB_PGS_mod(mod_dat=mod_dat,ages=ages,cov=c(c('PGS','PGS_nt_m','PGS_nt_p'),add_cov),no_age_month=no_age_month,pattern='PGS',...)
  return(list(cmp=PGS_marginal_cmp))
}


# Fit the non-transmitted PGS interaction model across ages.
run_all_PGS_interaction_models_imputed <- function(bmi_dat,PGS_dat,ages=NULL,add_cov=NULL,no_age_month = F,...){
  mod_dat <- inner_join(bmi_dat,PGS_dat,by='PN') %>% 
             mutate(PGS_nt_m_org=PGS_nt_m,PGS_nt_p_org=PGS_nt_p,
                    PGS_nt_m=ifelse(is.na(PGS_nt_m),mean(PGS_nt_m,na.rm=T),PGS_nt_m),
                    PGS_nt_p=ifelse(is.na(PGS_nt_p),mean(PGS_nt_p,na.rm=T),PGS_nt_p))
  PGS_int_cmp <- YOB_PGS_mod(mod_dat=mod_dat,ages=ages,cov=c(c('PGS:YOB_binary','PGS_nt_p:YOB_binary','PGS_nt_m:YOB_binary'),add_cov),no_age_month=no_age_month,int=T,pattern='^PGS_nt_m:|:PGS_nt_m|^PGS_nt_p:|:PGS_nt_p$',...)
  return(list(cmp=PGS_int_cmp))
}

