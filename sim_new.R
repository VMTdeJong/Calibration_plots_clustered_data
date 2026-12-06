source("Functions_new.R")
source("Load data.R") # load the data sets
# 


#Table to display cluster characteristics ----
data <- imp |>
  filter(Imputation == 1 & clus!="Oudega study")|>
  mutate(cluster = factor(ifelse( as.numeric(clus) > 8,
                                  paste0("Study ", as.numeric(clus)-1), 
                                  paste0("Study ", as.numeric(clus))) , levels = paste0("Study ",1:12)),
         dvt = as.factor(ifelse(dvt==2,"yes","no")),
         y = ifelse(dvt=="yes",1,0),
         sex = as.factor(ifelse(sex==2,"male","female")),
         malign = factor(as.factor(ifelse(malign==2,"active","no-active")),levels=c("no-active","active")),
         surg= as.factor(ifelse(surg==2,"yes","no")),
         vein= as.factor(ifelse(vein==2,"yes","no")),
         calfdif3=as.factor(ifelse(calfdif3==2,"yes","no")))

# CPM predictions ----
model_test <- glm(dvt ~ ddimdich + calfdif3 + oachst + sex + notraum + vein + malign + surg, family = "binomial", data = data)

betas_test <- coef(model_test)
betas_int <- betas_test + c(1, 0, 0, 0, 0, 0, 0, 0, 0)
betas_coe <- betas_test * 2

lpi_int <- model.matrix(model_test) %*% betas_int
lpi_coe <- model.matrix(model_test) %*% betas_coe

# when testing, the intercept has indeed changed by 1 (to be adjusted with -1) and slope is 0 (-1.00e+00 and 8.15e-11)
glm(dvt ~ 1 + lpi_int, offset = lpi_int, family = binomial, data = data)

# when testing, the intercept is indeed 0, and slope 1/2 (4.745e-11 and 5.000e-01)
glm(dvt ~ 1 + lpi_coe, family = binomial, data = data)


data <- data |>
  group_split(cluster)|>
  as_tibble_col()|> 
  rename(pred_data = value)|> # make prediction on each study dataset
  mutate(pred_data = map(pred_data, function(x){
    xmat <- as.matrix(model.matrix(~ ddimdich + calfdif3 + oachst + sex + notraum + vein + malign + surg, x))
    x$`lpi with miscalibrated intercept` <- as.vector(xmat %*% betas_int)
    x$`lpi with miscalibrated coefficients` <- as.vector(xmat %*% betas_coe)
    x<- pivot_longer(x,cols = starts_with("lpi"),names_to = "model",names_prefix = "lpi ",values_to = "lpi")
    x$pi <-plogis(x$lpi)
    x}))|>
  mutate( cluster = map(pred_data,function(x){as.character(x[[1,"cluster"]])}))

# Cluster-specific plots ----

## Set the range of prediction ----
## Stack pred_data  
pred_data <- data|>
  select(pred_data)|>
  unnest(cols = c(pred_data))

## Get the range of prediction
list_new_df <- lapply(unique(pred_data$model), function(i){
  pred_data_i <- pred_data|>filter(model==i)
  new_df<- data.frame(model=i,pi=seq(min(pred_data_i$pi),max(pred_data_i$pi),length.out = 100 ) )})

new_df <- do.call(rbind,list_new_df)
new_df$lpi <-qlogis(new_df$pi)

## Plot density predicted probability vs real value ----

#data %<>% mutate(pi_dens = map(pred_data,~get_dens(data=.x,new_df=new_df))) # get density of pi at cluster level
pi_dens <- get_dens(data=pred_data,new_df=new_df) # get density of pi at marginal level
data %<>% mutate(plot_cal = map(pred_data,~get_calmod(data=.x,new_df=new_df,df=3))) # get the observed pr with CI at cluster level

plot_data <- data|>
  select(c(cluster, plot_cal))|>
  unnest(cols = c(cluster, plot_cal)) |>
  filter(method == "splines")|>
  mutate(cluster = factor(cluster, levels = paste("Study", 1:12)))

cal_plot_ind(plot_data,pi_dens)

#ggsave("figures_sim/fig_sim_8_cluster_specific.pdf")
ggsave("figures_sim/fig_sim_8_cluster_specific.pdf", width = 721 / 72, height = 474 / 72, units = "in")


# Investigate specific clusters (not run)
plot_data <- data|>
  select(c(cluster, plot_cal))|>
  unnest(cols = c(cluster, plot_cal)) |>
  filter(method == "splines")|>
  filter(cluster == "Study 2") |>
  mutate(cluster = factor(cluster, levels = paste("Study", 1:12)))

cal_plot_ind(plot_data,pi_dens)

# Overall calibration curves ----

## Stack ----
dvt_marg_stack <- marg_stack(pred_data, new_df)

plot_marg_stack <- plot_data|>
  mutate(method = paste0("ind_", cluster))|>
  bind_rows(dvt_marg_stack)

cal_plot(plot_data = plot_marg_stack, pi_dens, cluster = TRUE)

ggsave("figures_sim/fig_sim_9_marg_stack.pdf", width = 721 / 72, height = 474 / 72, units = "in")

## GEE ----
dvt_marg_gee <- marg_gee(pred_data,new_df)

plot_marg_gee <- plot_data|>
  mutate(method = paste0("ind_", cluster))|>
  bind_rows(dvt_marg_gee)

cal_plot(plot_data = plot_marg_gee, pi_dens, cluster = TRUE)

ggsave("figures_sim/fig_sim_10_gee.pdf", width = 721 / 72, height = 474 / 72, units = "in")

## 1step ----

dvt_marg_1stp <- marg_1stp_s(pred_data,new_df)

plot_marg_1stp <- plot_data|>
  mutate(method = paste0("ind_", cluster))|>
  bind_rows(dvt_marg_1stp)

cal_plot(plot_data = plot_marg_1stp, pi_dens, cluster = TRUE)

ggsave("figures_sim/fig_sim_11_1step.pdf", width = 721 / 72, height = 474 / 72, units = "in")

## 2step----

### parameters----
dvt_marg_2stpar <- marg_2stpar(pred_data, new_df)    

plot_marg <- plot_data|>
  mutate(method = paste0("ind_", cluster))|>
  bind_rows(dvt_marg_2stpar)

cal_plot(plot_data = plot_marg, pi_dens, cluster = TRUE)

ggsave("figures_sim/fig_sim_12_2step.pdf", width = 721 / 72, height = 474 / 72, units = "in")

### predictions----
dvt_marg_2stpw <- marg_2stpw(pred_data, new_df)    

plot_marg <- plot_data|>
  mutate(method = paste0("ind_", cluster))|>
  bind_rows(dvt_marg_2stpw)

cal_plot(plot_data = plot_marg, pi_dens, cluster = TRUE)  

ggsave("figures_sim/fig_sim_13_2step_pred.pdf", width = 721 / 72, height = 474 / 72, units = "in")


## all---

marg_all <- do.call("rbind", 
                    list(dvt_marg_stack, 
                         dvt_marg_gee, 
                         dvt_marg_1stp, 
                         dvt_marg_2stpar, 
                         dvt_marg_2stpw))|>
  mutate(method = factor(method, 
                         levels = c("marg_stack", 
                                    "marg_gee", 
                                    "marg_1stfix", 
                                    "marg_1stmar", 
                                    "marg_2stpar",
                                    "marg_2stpw")))

cal_plot(plot_data = marg_all, 
         pi_dens,
         cluster = TRUE, 
         alpha_i = 0, 
         alpha_m = 0.1)  

ggsave("figures_sim/fig_sim_14_all.pdf", width = 721 / 72, height = 474 / 72, units = "in")
