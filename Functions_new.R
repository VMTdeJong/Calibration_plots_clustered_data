# Functions cluster / IPD paper
library(dplyr)
library(purrr)
library(tibble)
library(tidyr)
library(magrittr)
library(table1)

library(splines)
library(locfit)
library(gam)

library(metamisc)
library(ggplot2)
library(latex2exp)


#' get_calmod: function to get the calibration information at cluster-specfic data using the loess, locfit and natural splines methods
#'
#' @param data # evaluated data (y and pi taken from a prediciton model)
#' @param new_df # new data with the pi range of expected risks
#' @param df  degress of freedom of the natural splines function
#' @param alpha confidence interval
#'
#' @return datset with expected observed probability pr along with CI for each method.
#'
get_calmod <- function(data, new_df, df = 3, alpha = 0.05){
  
  out <- NULL
  for (i in unique(data$model)){
    data_i <- data|>filter(model==i)
    new_df_i <- new_df|>filter(model==i)
    
    cal_df <- data.frame(y  = as.numeric(data_i$y==1), lpi = data_i$lpi)
    # loess
    cal_mod <- loess(y ~ lpi, degree = 2, data = cal_df,control=loess.control(surface="interpolate"))
    cal_pred <- predict(cal_mod,newdata=new_df_i,se=TRUE)
    pr <- cal_pred$fit
    pr[pr <= 0] <- 0
    pr[pr >= 1] <- 1
    lpr <- qlogis(pr)
    lpr[is.infinite(lpr)|is.na(lpr)] <- NA
    lpr.se <- cal_pred$se.fit/(pr*(1-pr))
    lpr.se[is.infinite(lpr.se)] <- NA
    new_df_i$lpr_loess <- lpr
    new_df_i$lprse_loess <- lpr.se
    
    # gam
    formula <- paste0("y ~ ns(lpi,",df,")")
    cal_mod <-  suppressWarnings(try( gam::gam(as.formula(formula), data = cal_df, family = binomial("logit"))))
    cal_pred2 <- predict(cal_mod,newdata = new_df_i, type = "link", se = TRUE)
    cal_pred2$fit[new_df_i$lpi < min(cal_df$lpi)|new_df_i$lpi > max(cal_df$lpi)] <- NA
    cal_pred2$se.fit[new_df_i$lpi < min(cal_df$lpi)|new_df_i$lpi > max(cal_df$lpi)] <- NA
    new_df_i$lpr_splines <- cal_pred2$fit
    new_df_i$lprse_splines <- cal_pred2$se.fit
    
    
    # locfit
    cal_mod <- locfit(y ~ lpi, family="binomial",data = cal_df, link="logit")
    cal_pred3 <- predict(object=  cal_mod, newdata = new_df_i, tr = function(x){x}, se=TRUE, band="local")
    cal_pred3$fit[new_df_i$lpi < min(cal_df$lpi)|new_df_i$lpi > max(cal_df$lpi)] <- NA
    cal_pred3$se.fit[new_df_i$lpi < min(cal_df$lpi)|new_df_i$lpi > max(cal_df$lpi)] <- NA
    new_df_i$lpr_locfit <- cal_pred3$fit
    new_df_i$lprse_locfit <- cal_pred3$se.fit
    
    new_df_i <- new_df_i |> 
      gather(v, value, lpr_loess:lprse_locfit) |>
      separate(v, c("var", "method")) |> 
      pivot_wider(names_from = var, values_from = value)|>
      mutate(pr = plogis(lpr),
             lower = plogis(lpr+qnorm(alpha/2)*lprse),
             upper = plogis(lpr+qnorm(1-alpha/2)*lprse),
             model = i)
    
    out <- rbind(out, new_df_i)
  }
  
  return(out)
}


#' get_dens: get the density of pi
#'
#' @param data # evaluated data (y and pi taken from a prediciton model)
#' @param new_df # new data with the pi range of expected risks
#'
#' @return datatable with densities of pi used in calibration plot
#'

get_dens <- function(data, new_df){
  out <- NULL
  
  for (i in unique(data$model)){
    data_i <- data|>filter(model==i)
    new_df_i <- new_df|>filter(model==i)
    data_i$pi_bin <- cut(data_i$pi, breaks=c(0,new_df_i$pi))
    get_midpoint <- function(cut_label) {
      mean(as.numeric(unlist(strsplit(gsub("\\(|\\)|\\[|\\]", "", as.character(cut_label)), ","))))
    }
    
    data_i$mid_bin <- sapply(data_i$pi_bin, get_midpoint)
    
    databins_i <- data.frame(table(data_i$y,data_i$mid_bin))|>
      mutate(Freq = 0.1*Freq/max(Freq))|>
      rename_with(~ c("y","pi","height"))|>
      mutate(pi = as.numeric(as.character(pi)),
             height = ifelse(y==0,-height-0.15,height-0.15))|>
      pivot_wider(names_from = y, values_from = height)|>
      rename_with(~ c("pi","min","max"))|>
      mutate(model = i)
    out <- rbind(out, databins_i)
  }
  return(out)
}

cal_plot_ind <- function(plot_data,pi_dens,alpha_i = 0.1, alpha_m = 0.3){
  plot_data$model<-paste0("Model ",plot_data$model)
  pi_dens$model<-paste0("Model ",pi_dens$model)
  meth_u<-unique(plot_data$method)
  alpha_val <- rep(alpha_i,length(meth_u))
  names(alpha_val)<-meth_u
  names_alpha<-names(alpha_val)
  alpha_val[startsWith(names_alpha, 'marg')] <- alpha_m
  
  p0<- ggplot(plot_data,aes(x=pi,y=pr))+
    geom_abline(intercept = 0, slope = 1,linetype=2) +
    geom_line(linewidth = 0.5,aes(group=cluster,color=cluster))+
    geom_ribbon(aes(ymin=lower, ymax=upper,fill=cluster,group=cluster),alpha=0.2,colour = NA) + 
    labs( x = TeX(r"( Estimated probability, $\pi_{k}$ )"),
          y = TeX(r"( Observed probability, $\rho_{k}$ )"),
          fill="Validation\ndataset",
          color="Validation\ndataset") +
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          panel.background = element_blank(), axis.line = element_line(colour = "black"),
          axis.text = element_text(colour = "black", size = 12),legend.position = "right")+
    scale_y_continuous(limits = c(-0.25,1))+
    scale_alpha_manual(values=alpha_val)+
    geom_segment(aes(x=0,y=-0.15,xend=1,yend=-0.15),color="black",linewidth = 0.1)+
    geom_segment(data=pi_dens,aes(x=pi,y=min,xend=pi,yend=max),color="black",linewidth = 1)+
    annotate("text", x=0, y=-0.1, label= "1",size=2) + 
    annotate("text", x=0, y=-0.2, label= "0",size=2) +
    facet_grid(method~ model) + 
    theme_classic()
  
  return(p0)
  
}

#' cal_plot plot calibration plot
#'
#' @param plot_data data with plot information
#' @param pi_dens  data with density information
#' @param cluster  logical displayed by cluster?
#'
#' @return Calibration plot
#'

cal_plot <- function(plot_data,pi_dens,cluster = FALSE, alpha_i = 0.1, alpha_m = 0.3){
  plot_data$model<-paste0("Model ",plot_data$model)
  pi_dens$model<-paste0("Model ",pi_dens$model)
  meth_u<-unique(plot_data$method)
  alpha_val <- rep(alpha_i,length(meth_u))
  names(alpha_val)<-meth_u
  names_alpha<-names(alpha_val)
  alpha_val[startsWith(names_alpha, 'marg')] <- alpha_m
  
  cbp2 <- c("#F0E442","#56B4E9", "#009E73","#440154FF",
            "#0072B2", "#D55E00","#CC79A7")
  names(cbp2)<-c("marg_stack", 
                 "marg_gee",
                 "marg_1stfix",
                 "marg_1stmar",
                 "marg_2stpar",
                 "marg_2stpar",
                 "marg_2stpw")
  
  if(any(startsWith(names_alpha, 'ind'))){
    cbp1 <- rep("#999999",length(names_alpha))
    cbp1[startsWith(names_alpha, 'marg')] <-cbp2[ names_alpha[startsWith(names_alpha, 'marg')]]
  }else if(any(startsWith(names_alpha, 'marg'))){
    cbp1 <- cbp2
  }else{
    cbp1 <- c("#440154FF","#21908CFF","#FDE725FF")
  }
  
  p1<- ggplot(plot_data,aes(x=pi,y=pr))+
    geom_abline(intercept = 0, slope = 1,linetype=2) +
    geom_line(linewidth = 0.5,aes(group=method,color=method))+
    geom_ribbon(aes(ymin=lower, ymax=upper,fill=method,group=method,alpha=method),colour = NA) + 
    labs( x = TeX(r"( Estimated probability, $\pi_{k}$ )"),
          y = TeX(r"( Observed probability, $\rho_{k}$ )")) +
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          panel.background = element_blank(), axis.line = element_line(colour = "black"),
          axis.text = element_text(colour = "black", size = 12),legend.position = "bottom")+
    scale_y_continuous(limits = c(-0.25,1))+
    scale_alpha_manual(values=alpha_val)+
    geom_segment(aes(x=0,y=-0.15,xend=1,yend=-0.15),color="black",linewidth = 0.1)+
    geom_segment(data=pi_dens,aes(x=pi,y=min,xend=pi,yend=max),color="black",linewidth = 1)+
    annotate("text", x=0, y=-0.1, label= "1",size=2) + 
    annotate("text", x=0, y=-0.2, label= "0",size=2) +
    scale_fill_manual(values = cbp1)+
    scale_colour_manual(values = cbp1)
  if(cluster){
    p1<-p1+ facet_grid(.~ model)+theme_classic()
  }
  
  if(any(startsWith(names_alpha, 'ind'))){
    p1<- p1+ theme(legend.position = "none")
  }
  return(p1)
}


# Marginal Stacked calibration plots ----

#' Marginal Stacked calibration plots
#'
#' @param pred_data calibration information (yij, pij) dataset for all the i studies
#' @param new_df new dataset with the given p_k model estimated prediction values.
#' @param cal.mod  calibration model form
#' @param alpha  confidence level
#'
#' @return dataset with calibration plot point estimated values (rho_k,p_k)  and CI for the stacked method. 
#' 
marg_stack <- function(pred_data, new_df, cal.mod = "y ~ ns(lpi,df=3)", alpha = 0.05){
  out <- NULL
  
  for (i in unique(pred_data$model)){
    
    pred_data_i <- pred_data|>filter(model==i)
    new_df_i <- new_df|>filter(model==i)
    
    if (cal.mod == "y ~ ns(lpi,df=3)"){ # Binomial GLM with natural splines
      cal_mod_stack <- stats::glm(
        stats::as.formula(cal.mod), data = pred_data_i, family = stats::binomial("logit")
      )
      fprediction <- stats::predict(cal_mod_stack, newdata = new_df_i, type = "link", se.fit = TRUE)
      lpr <- fprediction$fit
      lprse <- fprediction$se.fit
      
    }else if (cal.mod =="loess"){ #loess
      cal_mod_stack <- loess(y ~ lpi, degree = 2, data = pred_data_i,control=loess.control(surface="interpolate"))
      cal_pred <- predict(cal_mod_stack,newdata=new_df_i,se=TRUE)
      pr <- cal_pred$fit
      pr[pr <= 0] <- 0
      pr[pr >= 1] <- 1
      lpr <- qlogis(pr)
      lpr[is.infinite(lpr)|is.na(lpr)] <- NA
      lprse <- cal_pred$se.fit/(pr*(1-pr))
      lprse[is.infinite(lprse)] <- NA
      
    }else{ #locfit
      
      cal_mod <- locfit(y ~ lpi, family="binomial",data = pred_data_i, link="logit")
      cal_pred <- predict(object=  cal_mod, newdata = new_df_i, tr = function(x){x}, se=TRUE, band="local")
      # for avoiding extrapolation outside of the input prediction range
      cal_pred$fit[new_df_i$lpi < min(pred_data_i$lpi)|new_df_i$lpi > max(pred_data_i$lpi)] <- NA
      cal_pred$se.fit[new_df_i$lpi < min(pred_data_i$lpi)|new_df_i$lpi > max(pred_data_i$lpi)] <- NA
      lpr <- cal_pred$fit
      lprse <- cal_pred$se.fit
    }
    
    marg_stack_i <- new_df_i |>
      mutate(pr = plogis(lpr),
             lower = plogis(lpr+qnorm(alpha/2)*lprse),
             upper = plogis(lpr+qnorm(1-alpha/2)*lprse),
             method = "marg_stack",
             model = i)
    
    out <- rbind(out, marg_stack_i)
  }
  
  return(out)
}



# Marginal GEE calibration plots ----

#' Marginal GEE calibration plots
#'
#' @param pred_data calibration information (yij, pij) dataset for all the i studies
#' @param new_df new dataset with the given p_k model estimated prediction values.
#' @param cal.mod  calibration model form
#' @param alpha  confidence level
#'
#' @return dataset with calibration plot point estimated values (rho_k,p_k)  and CI for the GEE method. 
#' 

marg_gee <- function(pred_data, new_df, cal.mod = "y ~ ns(lpi,df=3)", alpha = 0.05){
  library(glmtoolbox)
  library(doBy)
  pred_data$cluster.num <- as.numeric(pred_data$cluster)
  
  out <- NULL
  
  for (i in unique(pred_data$model)){
    
    pred_data_i <- pred_data|>filter(model==i)
    new_df_i <- new_df|>filter(model==i)
    
    pred_data_i <- orderBy(~cluster.num, pred_data_i)
    
    gee_mod <- function(x){
      tryCatch(
        # This is what I want to do...
        {
          mod <- glmgee(as.formula(cal.mod), 
                        id = cluster.num, 
                        data = x,
                        corstr="Exchangeable",
                        family = binomial(link = "logit"))
          return(mod)
        },
        # ... but if an error occurs, tell me what happened: 
        warning = function(w) {
          return(NA)
        }
      )
    }
    
    cal_mod_gee <-  gee_mod( x = pred_data_i)
    if(!all(is.na(cal_mod_gee))){
      pred_gee  <-  as.data.frame(predict(cal_mod_gee, newdata = new_df_i,se.fit = T))
      
      marg_gee_i <- new_df_i |>
        mutate(pr = plogis(pred_gee[,1]),
               lower = plogis(pred_gee[,1]+ qnorm(alpha/2)*pred_gee[,2]),
               upper = plogis(pred_gee[,1]+ qnorm(1-alpha/2)*pred_gee[,2]),
               method = "marg_gee",
               model = i)
      out <- rbind(out,marg_gee_i)
    }
    
  }
  
  return(out)
}  


# Marginal 1 step method calibration plots ----

#' Marginal 1 step method calibration plots
#'
#' @param pred_data calibration information (yij, pij) dataset for all the i studies
#' @param new_df new dataset with the given p_k model estimated prediction values.
#' @param cal.mod  calibration model form
#' @param alpha  confidence level
#'
#' @return dataset with calibration plot point estimated values (rho_k,p_k)  and CI for the 1 step method method. 
#' 

marg_1stp <- function(pred_data, new_df, cal.mod ="y ~  ns(lpi,df=3)", alpha = 0.05){
  library("GLMMadaptive")
  out <- NULL
  
  for (i in unique(pred_data$model)){
    
    pred_data_i <- pred_data|>filter(model==i)
    new_df_i <- new_df|>filter(model==i)
    
    cal_mod_mix <- mixed_model(fixed = as.formula(cal.mod),
                               random = ~ 1| cluster, 
                               data = pred_data_i, family = binomial("logit"))
    
    # Fixed effect prediction (b=0)
    mix_fix  <-  predict(cal_mod_mix, newdata = new_df_i, type_pred = "link", type = "mean_subject", se.fit = TRUE)
    
    marg_mixfix <- new_df_i |>
      mutate(pr = plogis(mix_fix$pred),
             lower = plogis(mix_fix$pred+ qnorm(alpha/2)*mix_fix$se.fit),
             upper = plogis(mix_fix$pred+ qnorm(1-alpha/2)*mix_fix$se.fit),
             method = "marg_1stfix",
             model = i)
    
    out <- rbind(out, marg_mixfix)
    
    # Population averaged predictions (marginalized coefficients)
    mix_mar <- predict(cal_mod_mix, newdata = new_df_i, type_pred = "link", type = "marginal", se.fit = TRUE)
    
    marg_mixmar <- new_df_i |>
      mutate(pr = plogis(mix_mar$pred),
             lower = plogis(mix_mar$pred + qnorm(alpha/2)*mix_mar$se.fit),
             upper = plogis(mix_mar$pred + qnorm(1-alpha/2)*mix_mar$se.fit),
             method = "marg_1stmar",
             model = i)
    
    out <- rbind(out, marg_mixmar)
  }
  
  return(out)
}  



marg_1stp_s <- function(pred_data, new_df, cal.mod="y ~  ns(lpi,df=3)", alpha = 0.05){
  library("GLMMadaptive")
  out <- NULL
  
  for (i in unique(pred_data$model)){
    
    pred_data_i <- pred_data|>filter(model==i)
    new_df_i <- new_df|>filter(model==i)
    
    cal_mod_mix <- mixed_model(fixed = as.formula(cal.mod),
                               random = ~ ns(lpi,df=3)| cluster, 
                               data = pred_data_i, family = binomial("logit"))
    
    # Fixed effect prediction (b=0)
    mix_fix  <-  predict(cal_mod_mix, newdata = new_df_i, type_pred = "link", type = "mean_subject", se.fit = TRUE)
    
    marg_mixfix <- new_df_i |>
      mutate(pr = plogis(mix_fix$pred),
             lower = plogis(mix_fix$pred+ qnorm(alpha/2)*mix_fix$se.fit),
             upper = plogis(mix_fix$pred+ qnorm(1-alpha/2)*mix_fix$se.fit),
             method = "marg_1stfix",
             model = i)
    
    out <- rbind(out, marg_mixfix)
    
    # Population averaged predictions (marginalized coefficients)
    mix_mar <- predict(cal_mod_mix, newdata = new_df_i, type_pred = "link", type = "marginal", se.fit = TRUE)
    
    marg_mixmar <- new_df_i |>
      mutate(pr = plogis(mix_mar$pred),
             lower = plogis(mix_mar$pred + qnorm(alpha/2)*mix_mar$se.fit),
             upper = plogis(mix_mar$pred + qnorm(1-alpha/2)*mix_mar$se.fit),
             method = "marg_1stmar",
             model = i)
    
    out <- rbind(out, marg_mixmar)
  }
  
  return(out)
}  


# Marginal 2 step method parameters calibration plots ----

#' Marginal 2 step parameters method calibration plots
#'
#' @param pred_data calibration information (yij, pij) dataset for all the i studies
#' @param new_df new dataset with the given p_k model estimated prediction values.
#' @param df new  degress of freedom of the natural splines
#' @param alpha  confidence level
#'
#' @return dataset with calibration plot point estimated values (rho_k,p_k)  and CI for the 2 step parameters method method. 
#' 
marg_2stpar <- function(pred_data, new_df, df = 3, alpha = 0.05){
  out <- NULL
  critical_value <- stats::qnorm(1 - alpha / 2)

  for (i in unique(pred_data$model)){
    pred_data_i <- pred_data |> filter(model == i)
    new_df_i <- new_df |> filter(model == i)

    # Reproduce the case-study boundary augmentation used to define the spline.
    pred_data_i$weights <- 1
    tail_quantiles <- stats::quantile(pred_data_i$lpi, c(0.05, 0.95))
    boundary_data <- pred_data_i |>
      filter(lpi <= tail_quantiles[1] | lpi >= tail_quantiles[2]) |>
      mutate(weights = 1e-7)
    clusters <- unique(pred_data_i$cluster)
    boundary_rows <- do.call(rbind, rep(list(boundary_data), length(clusters)))
    boundary_rows$cluster <- rep(clusters, each = nrow(boundary_data))
    augmented_data <- rbind(pred_data_i, boundary_rows)

    # Use one basis for every study and for evaluating the pooled coefficients.
    basis <- splines::ns(augmented_data$lpi, df = df)
    knots <- attr(basis, "knots")
    boundary_knots <- attr(basis, "Boundary.knots")
    study_data <- split(augmented_data, augmented_data$cluster, drop = TRUE)
    study_fits <- lapply(study_data, function(data_i) {
      gam::gam(
        y ~ splines::ns(lpi, knots = knots, Boundary.knots = boundary_knots),
        data = data_i, weights = weights, family = stats::binomial("logit")
      )
    })

    coefficients <- do.call(rbind, lapply(study_fits, stats::coef))
    within_study_covariance <- lapply(study_fits, stats::vcov)
    fit <- mixmeta::mixmeta(
      coefficients, S = within_study_covariance,
      method = "reml", control = list(hessian = TRUE)
    )

    design <- cbind(1, stats::predict(basis, new_df_i$lpi))
    pooled_logit <- as.numeric(design %*% as.numeric(stats::coef(fit)))
    pooled_se <- sqrt(rowSums((design %*% stats::vcov(fit)) * design))

    marg_2stpar_i <- new_df_i |>
      mutate(
        pr = plogis(pooled_logit),
        lower = plogis(pooled_logit - critical_value * pooled_se),
        upper = plogis(pooled_logit + critical_value * pooled_se),
        method = "marg_2stpar"
      )
    out <- rbind(out, marg_2stpar_i)
  }

  return(out)
}

# Marginal 2 step method predicted values calibration plots ----

#' Marginal 2 step  predicted values method calibration plots
#'
#' @param pred_data calibration information (yij, pij) dataset for all the i studies
#' @param new_df new dataset with the given p_k model estimated prediction values.
#' @param cal.mod  calibration model form
#' @param alpha  confidence level
#'
#' @return dataset with calibration plot point estimated values (rho_k,p_k)  and CI for the 2 step  predicted values method method. 
#' 

marg_2stpw <- function(pred_data, new_df, cal.mod = "y~ns(lpi,df=3)", alpha = 0.05){
  out <- NULL
  critical_value <- stats::qnorm(1 - alpha / 2)

  for (i in unique(pred_data$model)){
    pred_data_i <- pred_data |> filter(model == i)
    new_df_i <- new_df |> filter(model == i)
    study_data <- split(pred_data_i, pred_data_i$cluster, drop = TRUE)

    # Predict within each study's observed risk range on the common grid.
    study_predictions <- lapply(study_data, function(data_i) {
      grid_rows <- which(
        new_df_i$pi >= min(data_i$pi) & new_df_i$pi <= max(data_i$pi)
      )
      if (length(grid_rows) == 0L) {
        return(NULL)
      }

      grid <- new_df_i[grid_rows, , drop = FALSE]
      if (cal.mod == "y~ns(lpi,df=3)"){
        fit <- gam::gam(
          stats::as.formula(cal.mod), data = data_i, family = stats::binomial("logit")
        )
        pred <- stats::predict(fit, newdata = grid, type = "link", se.fit = TRUE)
      } else if (cal.mod == "loess"){
        fit <- stats::loess(
          y ~ lpi, degree = 2, data = data_i,
          control = stats::loess.control(surface = "interpolate")
        )
        pred <- stats::predict(fit, newdata = grid, se = TRUE)
        pr <- pred$fit
        pr[!is.finite(pr) | pr <= 0 | pr >= 1] <- NA_real_
        pred$fit <- stats::qlogis(pr)
        pred$se.fit <- pred$se.fit / (pr * (1 - pr))
      } else {
        fit <- locfit::locfit(y ~ lpi, family = "binomial", data = data_i, link = "logit")
        pred <- stats::predict(fit, newdata = grid, tr = identity, se.fit = TRUE, band = "local")
      }

      data.frame(
        grid_row = grid_rows,
        observed_logit = as.numeric(pred$fit),
        within_study_var = as.numeric(pred$se.fit)^2
      )
    })

    # Pool the fitted logits separately at each grid value.
    estimates <- bind_rows(study_predictions)
    pooled_logit <- pooled_se <- rep(NA_real_, nrow(new_df_i))
    if (nrow(estimates) > 0L) {
      estimates <- estimates |>
        filter(is.finite(observed_logit), is.finite(within_study_var), within_study_var > 0)

      for (point in split(estimates, estimates$grid_row)) {
        row <- point$grid_row[1]
        if (nrow(point) == 1L) {
          # A single contributing study provides its own estimate and standard error.
          pooled_logit[row] <- point$observed_logit
          pooled_se[row] <- sqrt(point$within_study_var)
        } else {
          fit <- mixmeta::mixmeta(
            observed_logit ~ 1, S = within_study_var, data = point, method = "reml"
          )
          pooled_logit[row] <- as.numeric(stats::coef(fit))
          pooled_se[row] <- sqrt(stats::vcov(fit)[1, 1])
        }
      }
    }

    marg_2stpw_i <- new_df_i |>
      mutate(
        pr = plogis(pooled_logit),
        lower = plogis(pooled_logit - critical_value * pooled_se),
        upper = plogis(pooled_logit + critical_value * pooled_se),
        method = "marg_2stpw"
      ) |>
      select(model, pi, lpi, pr, lower, upper, method)
    out <- rbind(out, marg_2stpw_i)
  }

  return(out)
}
 

