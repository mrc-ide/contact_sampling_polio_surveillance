# AFP contact data importance
# Model the chance of having False Negative among cVDPV2 AFP
# 25/07/2024
# Julia Ledien
# V4

#packages
library(readxl)
library(tidyr)
library(dplyr)
library(ggplot2)
library(lubridate)
library(car)
set.seed(7)
library(mlr3)
library(mlr3learners)
library(mlr3filters)
library(mlr3viz)
library(mlr3verse)
library(mlr3spatiotempcv)
library(mlr3extralearners)
library(mlr3tuning)
library(binom)
library(mefa)
library(RColorBrewer)


# data

AFP<- readRDS("data/generated/cleaned_afp_Nigeria_2016-2023.rds") #71,002
contact<- readRDS("data/generated/cleaned_contact_Nigeria_2016-2023.rds")

# remove AFP that have more than 3 contacts 
AFP<- AFP %>%
  filter(nb_contact_collected<4) #70,992



###################################################################################
# Bootstrap loop resampling

#####################################################################################
#####################################################################################
####  final Model 
## define the dataset
polio<- AFP %>%
  filter(classif %in% c("VDPV", "Confirmed (wild)"))%>%
  filter(!fn3=="late_FN")%>%
  filter(nb_contact_collected>0)%>%
  filter(nb_contact_collected<4)%>%
  select(epid,  
         fn,
         age,
         year,
         post_nOPV,
         days_onset_st1,
         delay_st1_st1C, 
         nb_contact_collected,
         epidemicC)

polio$fn<- as.factor(polio$fn)
polio$post_nOPV<- as.factor(polio$post_nOPV)
polio$days_onset_st1<- as.numeric(polio$days_onset_st1)

# description of factors used
summary(polio)

## build the matrix to store the results from each loop:

###list of epids used in the loop
loop_data<- matrix (0, nrow(polio), 10)
colnames(loop_data)<- 1:10
rownames(loop_data)<- polio$epid

### tuning results
tuning_res<- matrix (NA, 4, 10)
colnames(tuning_res)<- 1:10
rownames(tuning_res)<- c("n.trees", "interaction.depth", "tuning_CE_mean", "tuning_CE_sd")

### variable importance
var_imp<- matrix(NA, ncol(polio)-2, 10)
colnames(var_imp)<- 1:10
rownames(var_imp)<- colnames(polio)[3:ncol(polio)]

### internal CE (test data CE)
performance<- matrix(NA, 3, 10)
colnames(performance)<- 1:10
rownames(performance)<- c("test_set_CE_mean", "test_set_CE_sd", "CV_CE")

### New datasets to predict on
#### polio
pred_polio_all<- matrix(NA, nrow(polio), 10)
colnames(pred_polio_all)<- 1:10
rownames(pred_polio_all)<- polio$epid
#### AFP
pred_afp_all<- matrix(NA, nrow(AFP), 10)
colnames(pred_afp_all)<- 1:10
rownames(pred_afp_all)<- AFP$epid


### marginal effects plot predictions
# vector of fixed values
fix<- as.data.frame(matrix(NA, nrow=1, ncol=ncol(polio)))
colnames(fix)<- colnames(polio)

fix$delay_st1_st1C<-0
fix$days_onset_st1<-5
fix$nb_contact_collected<- 3
fix$age<- median(polio$age, na.rm=T)
fix$post_nOPV<- 0
fix$epidemicC<- 0
fix$year<- 2023



#nb sampled contact
eff_NbContact<-rep(fix, time=3)
eff_NbContact$nb_contact_collected<- c(1:3)
pred_eff_NbContact<- matrix(NA, nrow(eff_NbContact), 10)
colnames(pred_eff_NbContact)<- 1:10

# epidemic
eff_epidemic<-rep(fix, time=max(polio$epidemicC)-min(polio$epidemicC)+1)
eff_epidemic$epidemicC<- 0:max(polio$epidemicC)
pred_eff_epidemic<- matrix(NA, nrow(eff_epidemic), 10)
colnames(pred_eff_epidemic)<- 1:10

# delay onset to AFP stool
eff_delay_onset_st1<- rep(fix, time=101)
eff_delay_onset_st1$days_onset_st1  <- 0:100
pred_eff_delay_onset_st1<- matrix(NA, nrow(eff_delay_onset_st1), 10)
colnames(pred_eff_delay_onset_st1)<- 1:10

# delay AFP stool to contact stool
eff_delay_st1_st1C<- rep(fix, time=51)
eff_delay_st1_st1C$delay_st1_st1C  <- 0:50
pred_eff_delay_st1_st1C<- matrix(NA, nrow(eff_delay_st1_st1C), 10)
colnames(pred_eff_delay_st1_st1C)<- 1:10

#year
eff_year<- rep(fix, time=8)
eff_year$year <-2017:2024
pred_eff_year<- matrix(NA, nrow(eff_year), 10)
colnames(pred_eff_year)<- 1:10

# age
eff_age<- rep(fix, time= max(polio$age, na.rm=T)+1)
eff_age$age<- 0:max(polio$age, na.rm=T)
pred_eff_age<- matrix(NA, nrow(eff_age), 10)
colnames(pred_eff_age)<- 1:10

#post nOPV
eff_post_nOPV<-rep(fix, time=3)
eff_post_nOPV$post_nOPV[2:3]<-1:2
pred_eff_post_nOPV<- matrix(NA, nrow(eff_post_nOPV), 100)
colnames(pred_eff_post_nOPV)<- 1:100

# interaction epidemic and nb contact
eff_contact_epi<-rep(fix, time=20*3)
eff_contact_epi$nb_contact_collected<- c(rep(1, 20), rep(2, 20), rep(3, 20))
eff_contact_epi$epidemicC<- rep(1:20, 3)
pred_eff_contact_epi<- matrix(NA, nrow(eff_contact_epi), 10)
colnames(pred_eff_contact_epi)<- 1:10

# interaction epidemic and delay onset st1
eff_epi_delay_onset_st1<-rep(fix, time=20*4)
eff_epi_delay_onset_st1$days_onset_st1<- c(rep(2, 20), rep(7, 20), rep(15, 20), rep(25, 20))
eff_epi_delay_onset_st1$epidemicC<- rep(1:20, 4)
pred_eff_epi_delay_onset_st1<- matrix(NA, nrow(eff_epi_delay_onset_st1), 10)
colnames(pred_eff_epi_delay_onset_st1)<- 1:10

# interaction age and delay onset st1
eff_age_delay_onset_st1<-rep(fix, time=20*4)
eff_age_delay_onset_st1$days_onset_st1<- c(rep(2, 20), rep(7, 20), rep(15, 20), rep(25, 20))
eff_age_delay_onset_st1$age<- rep(c(5,10,12,14,16,18,20,22,24,26,28,30,32,34,36,38,40,42,46,48), 4)
pred_eff_age_delay_onset_st1<- matrix(NA, nrow(eff_age_delay_onset_st1), 10)
colnames(pred_eff_age_delay_onset_st1)<- 1:10

# interaction delay st1-st1C and delay onset st1
eff_st1_st1C_delay_onset_st1<-rep(fix, time=30*4)
eff_st1_st1C_delay_onset_st1$days_onset_st1<- c(1:30, 1:30, 1:30, 1:30)
eff_st1_st1C_delay_onset_st1$delay_st1_st1C<- c(rep(0, 30), rep(1, 30), rep(2, 30), rep(5, 30))
pred_eff_st1_st1C_delay_onset_st1<- matrix(NA, nrow(eff_st1_st1C_delay_onset_st1), 10)
colnames(pred_eff_st1_st1C_delay_onset_st1)<- 1:10

## BRT BOOTSTRAP LOOP
for (i in 1:10){
  ## select the data for the loop:
  
  #### sample to create a CV set
  neg<- rownames(polio)[which(polio$fn==0)]
  pos<- rownames(polio)[which(polio$fn==1)]
  spos<- sample(pos, length(pos)-5)
  sneg<- sample(neg, length(neg)-5)
  sampled<- c(spos, sneg)
  data_s<- polio[ sampled,2:ncol(polio)]
  
  
  ### store sampling information
  loop_data[which(rownames(loop_data) %in% polio$epid[which(rownames(polio) %in% 
                                                              sampled)]),i]<-1
  
  ## define the model
  ### learners
  class_BRT<-lrn("classif.gbm", predict_type="prob", shrinkage=0.01)
  
  
  ### Measures of performances and resampling
  resampling_rand =  rsmp("repeated_cv", folds = 10, repeats = 2)
  
  ###task
  Task_Class_FN<- TaskClassif$new(id =  "Risk_FN",
                                  data_s, 
                                  target = "fn", positive ="1"
  )
  
  ## tuning of the hyperparameters
  ###Auto-tune system details
  terminator <-trm("evals", n_evals = 15)
  tuner <- tnr("grid_search")
  tune_ps_brt <- ParamSet$new(list(#ParamDbl$new("shrinkage ", lower = 0.00001, upper = 0.01),
    ParamInt$new("n.trees", lower = 50, upper =2000 )
    , ParamInt$new("interaction.depth", lower=1, upper=5)
  ))
  
  ###Nested resampling coord:
  at_presence_brt1 <- AutoTuner$new(
    learner = class_BRT,
    resampling = resampling_rand,
    measure =  mlr_measures$get("classif.ce"),
    search_space = tune_ps_brt,
    terminator = terminator,
    tuner = tuner,
    store_models = TRUE
  )
  
  at_presence_brt1$train(Task_Class_FN)
  ###store the results of the tuning
  tuning_ce<-as.data.table(at_presence_brt1$archive)[, .( classif.ce)]
  tuning_res[,i]<- c(at_presence_brt1$tuning_result$n.trees,
                     at_presence_brt1$tuning_result$interaction.depth,
                     mean(tuning_ce$classif.ce),
                     sd(tuning_ce$classif.ce))
  
  ## train the model
  class_BRT<- lrn("classif.gbm", predict_type="prob",
                  #shrinkage=at_presence_brt1$tuning_result$shrinkage,
                  n.trees=at_presence_brt1$tuning_result$n.trees, 
                  interaction.depth=at_presence_brt1$tuning_result$interaction.depth )
  
  class_BRT$train(Task_Class_FN)
  
  ## Importance of variables
  filt_class_FN_BRT<- flt("importance", learner=class_BRT)
  filt_class_FN_BRT$calculate(Task_Class_FN)
  imp<- as.data.frame(filt_class_FN_BRT$scores)
  
  for (v in rownames(var_imp)){
    var_imp[v,i]<- imp$`filt_class_FN_BRT$scores`[rownames(imp)==v]
  }
  ## performances
  ### resampling
  rr_sp_BRT = resample(
    task = Task_Class_FN, 
    learner = class_BRT,
    resampling = resampling_rand)
  ### resampling CE for the test set
  perfo<-rr_sp_BRT$score()
  performance[1,i]<-mean(perfo$classif.ce)
  performance[2,i]<-sd(perfo$classif.ce)
  
  ### cross-validation
  cv_pred<- polio[which(!rownames(polio) %in% sampled), 2:ncol(polio)]
  cv<- class_BRT$predict_newdata(cv_pred)
  performance[3,i]<-cv$score()
  
  ## predictions
  ###poliot
  pred_all<-class_BRT$predict_newdata(polio)
  pred_polio_all[,i]<- pred_all$prob[,1]
  ### AFP
  pred_afp<-class_BRT$predict_newdata(AFP)
  pred_afp_all[,i]<- pred_afp$prob[,1]
  
  
  ### marginal effects
  p1<- class_BRT$predict_newdata(eff_age)
  pred_eff_age[,i]<- p1$prob[,1]
  
  p2<- class_BRT$predict_newdata(eff_year)
  pred_eff_year[,i]<- p2$prob[,1]
  
  p3<- class_BRT$predict_newdata(eff_post_nOPV)
  pred_eff_post_nOPV[,i]<- p3$prob[,1]
  
  p4<- class_BRT$predict_newdata(eff_age_delay_onset_st1)
  pred_eff_age_delay_onset_st1[,i]<- p4$prob[,1]
  
  p5<- class_BRT$predict_newdata(eff_epi_delay_onset_st1)
  pred_eff_epi_delay_onset_st1[,i]<- p5$prob[,1]
  
  p6<- class_BRT$predict_newdata(eff_NbContact)
  pred_eff_NbContact[,i]<- p6$prob[,1]
  
  p9<- class_BRT$predict_newdata(eff_epidemic)
  pred_eff_epidemic[,i]<- p9$prob[,1]
  
  p10<- class_BRT$predict_newdata(eff_contact_epi)
  pred_eff_contact_epi[,i]<- p10$prob[,1]
  
  p11<- class_BRT$predict_newdata(eff_delay_onset_st1)
  pred_eff_delay_onset_st1[,i]<- p11$prob[,1]
  
  p12<- class_BRT$predict_newdata(eff_delay_st1_st1C)
  pred_eff_delay_st1_st1C[,i]<- p12$prob[,1]
  
  p13<- class_BRT$predict_newdata(eff_st1_st1C_delay_onset_st1)
  pred_eff_st1_st1C_delay_onset_st1[,i]<- p13$prob[,1]
  
}

saveRDS(loop_data, "results/FN_analyses/C123_loop_data_v4")
saveRDS(tuning_res, "results/FN_analyses/C123_tuning_res_v4")
saveRDS(performance, "results/FN_analyses/C123_performance_v4")
saveRDS(var_imp, "results/FN_analyses/C123_var_imp_v4")
saveRDS(pred_afp_all, "results/FN_analyses/C123_pred_afp_all_v4")
saveRDS(pred_polio_all, "results/FN_analyses/C123_pred_polio_all_v4")

saveRDS(pred_eff_age, "results/FN_analyses/C123_pred_eff_age_v4")
saveRDS(pred_eff_epidemic, "results/FN_analyses/C123_pred_eff_epidemic_v4")
saveRDS(pred_eff_delay_onset_st1, "results/FN_analyses/C123_pred_eff_delay_onset_st1_v4")
saveRDS(pred_eff_delay_st1_st1C, "results/FN_analyses/C123_pred_eff_delay_st1_st1C_v4")
saveRDS(pred_eff_year, "results/FN_analyses/C123_pred_eff_year_v4")
saveRDS(pred_eff_NbContact, "results/FN_analyses/C123_pred_eff_NbContact_v4")
saveRDS(pred_eff_post_nOPV, "results/FN_analyses/C123_pred_eff_post_nOPV_v4")
saveRDS(pred_eff_age_delay_onset_st1, "results/FN_analyses/C123_pred_eff_age_delay_onset_st1_v4")
saveRDS(pred_eff_epi_delay_onset_st1, "results/FN_analyses/C123_pred_eff_epi_delay_onset_st1_v4")
saveRDS(pred_eff_st1_st1C_delay_onset_st1, "results/FN_analyses/C123_pred_eff_st1_st1C_delay_onset_st1_v4")


tuning_res<- as.data.frame(t(tuning_res))
summary(tuning_res)

performance<- as.data.frame(t(performance))
summary (performance)

var_imp<- as.data.frame(var_imp)
var_imp$factors<- rownames(var_imp)
imp<- var_imp%>%
  pivot_longer(cols=1:10, names_to="boot_it", values_to = "importance")
ggplot(data=imp)+ geom_violin(aes(x=importance, y=factors))
ggplot(data=imp)+ geom_boxplot(aes(x=importance, y=factors))

imp_sum<- imp%>%
  select(importance, factors)%>%
  group_by(factors)%>%
  summarise(cummulated_importance=sum(importance), 
            avg_importance=mean(importance), 
            sd_importance=sd(importance))%>%
  arrange(.,cummulated_importance)
positions<- imp_sum$factors


#scaled-up importance
imp_sum$scaled_imp<- (imp_sum$cummulated_importance/sum(imp_sum$cummulated_importance))*100
ggplot(imp_sum)+geom_col(aes(y=factors, x=scaled_imp))  + 
  scale_y_discrete(limits = positions, labels=c(
    "nOPV2 activities in the last 6 months",
    "nb of contacts by AFP index case",
    "year",
    "delay AFP’s stools to contact’s stools",
    "delay AFP onset to AFP’s stools",
    "nb of TP AFP cases in the last month",
    "age of AFP (months)"
  ))+
  labs(x="relative contribution (%)", y="factors")+
  scale_fill_brewer(palette = "Paired") + theme_bw()
ggsave("paper/figs_tables/raw/plots_FN/scaled_factors.png", width=4, height = 6)

### marginal effects
# age
pred_eff_age<- as.data.frame(pred_eff_age)
eff_age_sum <- data.frame(mean_proba=apply(pred_eff_age, 1, FUN="mean", na.rm=T),
                          sd_proba=apply(pred_eff_age, 1, FUN="sd", na.rm=T),
                          median_proba=apply(pred_eff_age, 1, FUN="median", na.rm=T),
                          Q25=apply(pred_eff_age, 1, FUN="quantile", na.rm=T)[2,],
                          Q75=apply(pred_eff_age, 1, FUN="quantile", na.rm=T)[4,])


eff_age_sum<- cbind(eff_age_sum,eff_age )

ggplot(data=eff_age_sum)+ geom_line(aes(y=median_proba, x=age))+
  geom_ribbon(aes(ymin=Q25, ymax=Q75, x=age), alpha=0.1)+
  labs(x="age of AFP (months)", y="probability of FN AFP")+
  coord_cartesian(xlim=c(0, 100), ylim = c(0,0.7))+
  theme_bw()
ggsave("paper/figs_tables/raw/plots_FN/ME_age.png", width=3, height = 3)


# epidemic
pred_eff_epidemic<- as.data.frame(pred_eff_epidemic)
eff_epidemic_sum <- data.frame(mean_proba=apply(pred_eff_epidemic, 1, FUN="mean", na.rm=T),
                               sd_proba=apply(pred_eff_epidemic, 1, FUN="sd", na.rm=T),
                               median_proba=apply(pred_eff_epidemic, 1, FUN="median", na.rm=T),
                               Q25=apply(pred_eff_epidemic, 1, FUN="quantile", na.rm=T)[2,],
                               Q75=apply(pred_eff_epidemic, 1, FUN="quantile", na.rm=T)[4,])


eff_epidemic_sum<- cbind(eff_epidemic_sum,eff_epidemic )

ggplot(data=eff_epidemic_sum)+ geom_line(aes(y=median_proba, x=epidemicC))+
  geom_ribbon(aes(ymin=Q25, ymax=Q75, x=epidemicC), alpha=0.1)+
  labs(x="nb of TP AFP cases in the last month", y="probability of FN AFP")+
  coord_cartesian(xlim=c(0,20), ylim = c(0,0.7))+
  theme_bw()
ggsave("paper/figs_tables/raw/plots_FN/ME_epi.png", width=3, height = 3)

# delay onset_St1
pred_eff_delay_onset_st1<- as.data.frame(pred_eff_delay_onset_st1)
eff_delay_onset_st1_sum <- data.frame(mean_proba=apply(pred_eff_delay_onset_st1, 1, FUN="mean", na.rm=T),
                                      sd_proba=apply(pred_eff_delay_onset_st1, 1, FUN="sd", na.rm=T),
                                      median_proba=apply(pred_eff_delay_onset_st1, 1, FUN="median", na.rm=T),
                                      Q25=apply(pred_eff_delay_onset_st1, 1, FUN="quantile", na.rm=T)[2,],
                                      Q75=apply(pred_eff_delay_onset_st1, 1, FUN="quantile", na.rm=T)[4,])


eff_delay_onset_st1_sum<- cbind(eff_delay_onset_st1_sum,eff_delay_onset_st1 )

ggplot(data=eff_delay_onset_st1_sum)+ geom_line(aes(y=median_proba, x=days_onset_st1))+
  geom_ribbon(aes(ymin=Q25, ymax=Q75, x=days_onset_st1), alpha=0.1)+
  labs(x="delay AFP onset to AFP’s stools", y="probability of FN AFP")+
  coord_cartesian(xlim=c(0,40), ylim = c(0,0.7))+
  theme_bw()
ggsave("paper/figs_tables/raw/plots_FN/ME_onset-st1.png", width=3, height = 3)



# delay st1-st1C
pred_eff_delay_st1_st1C<- as.data.frame(pred_eff_delay_st1_st1C)
eff_delay_st1_st1C_sum <- data.frame(mean_proba=apply(pred_eff_delay_st1_st1C, 1, FUN="mean", na.rm=T),
                                     sd_proba=apply(pred_eff_delay_st1_st1C, 1, FUN="sd", na.rm=T),
                                     median_proba=apply(pred_eff_delay_st1_st1C, 1, FUN="median", na.rm=T),
                                     Q25=apply(pred_eff_delay_st1_st1C, 1, FUN="quantile", na.rm=T)[2,],
                                     Q75=apply(pred_eff_delay_st1_st1C, 1, FUN="quantile", na.rm=T)[4,])


eff_delay_st1_st1C_sum<- cbind(eff_delay_st1_st1C_sum,eff_delay_st1_st1C )

ggplot(data=eff_delay_st1_st1C_sum)+ geom_line(aes(y=median_proba, x=delay_st1_st1C))+
  geom_ribbon(aes(ymin=Q25, ymax=Q75, x=delay_st1_st1C), alpha=0.1)+
  labs(x="delay AFP’s stools to contact’s stools", y="probability of FN AFP")+
  coord_cartesian(xlim=c(0,20), ylim = c(0,0.7))+
  theme_bw()
ggsave("paper/figs_tables/raw/plots_FN/ME_st1-st1C.png", width=3, height = 3)

# year
pred_eff_year<- as.data.frame(pred_eff_year)
eff_year_sum <- data.frame(mean_proba=apply(pred_eff_year, 1, FUN="mean", na.rm=T),
                           sd_proba=apply(pred_eff_year, 1, FUN="sd", na.rm=T),
                           median_proba=apply(pred_eff_year, 1, FUN="median", na.rm=T),
                           Q25=apply(pred_eff_year, 1, FUN="quantile", na.rm=T)[2,],
                           Q75=apply(pred_eff_year, 1, FUN="quantile", na.rm=T)[4,])


eff_year_sum<- cbind(eff_year_sum,eff_year )

ggplot(data=eff_year_sum)+ geom_boxplot(aes(y=median_proba, x=as.factor(year)))+
  geom_errorbar(aes(ymin=Q25, ymax=Q75, x=as.factor(year)), alpha=0.5)+
  labs(x="year", y="probability of FN AFP")+
  coord_cartesian( ylim = c(0,0.7))+
  theme_bw()
ggsave("paper/figs_tables/raw/plots_FN/ME_year.png", width=3, height = 3)



# nb contact sampled
pred_eff_NbContact<- as.data.frame(pred_eff_NbContact)
eff_NbContact_sum <- data.frame(mean_proba=apply(pred_eff_NbContact, 1, FUN="mean", na.rm=T),
                                sd_proba=apply(pred_eff_NbContact, 1, FUN="sd", na.rm=T),
                                median_proba=apply(pred_eff_NbContact, 1, FUN="median", na.rm=T),
                                Q25=apply(pred_eff_NbContact, 1, FUN="quantile", na.rm=T)[2,],
                                Q75=apply(pred_eff_NbContact, 1, FUN="quantile", na.rm=T)[4,])


eff_NbContact_sum<- cbind(eff_NbContact_sum,eff_NbContact )

ggplot(data=eff_NbContact_sum)+ geom_boxplot(aes(y=median_proba, x=as.factor(nb_contact_collected)))+
  geom_errorbar(aes(ymin=Q25, ymax=Q75, x=as.factor(nb_contact_collected)), alpha=0.5)+
  labs(x="nb of contacts by AFP index case", y="probability of FN AFP")+
  coord_cartesian( ylim = c(0,0.7))+
  theme_bw()
ggsave("paper/figs_tables/raw/plots_FN/ME_contactNB.png", width=3, height = 3)

# post nOPV
pred_eff_post_nOPV<- as.data.frame(pred_eff_post_nOPV)
eff_post_nOPV_sum <- data.frame(mean_proba=apply(pred_eff_post_nOPV, 1, FUN="mean", na.rm=T),
                                sd_proba=apply(pred_eff_post_nOPV, 1, FUN="sd", na.rm=T),
                                median_proba=apply(pred_eff_post_nOPV, 1, FUN="median", na.rm=T),
                                Q25=apply(pred_eff_post_nOPV, 1, FUN="quantile", na.rm=T)[2,],
                                Q75=apply(pred_eff_post_nOPV, 1, FUN="quantile", na.rm=T)[4,])


eff_post_nOPV_sum<- cbind(eff_post_nOPV_sum,eff_post_nOPV )

ggplot(data=eff_post_nOPV_sum)+ geom_boxplot(aes(y=median_proba, x=as.factor(post_nOPV)))+
  geom_errorbar(aes(ymin=Q25, ymax=Q75, x=as.factor(post_nOPV)), alpha=0.5)+
  labs(x="nOPV2 activities in the last 6 months", y="probability of FN AFP")+
  coord_cartesian( ylim = c(0,0.7))+
  scale_x_discrete( labels=c(
    "never", "within 6 months", ">6 months"))+
  theme_bw()
ggsave("paper/figs_tables/raw/plots_FN/ME_nOPV.png", width=3, height = 3)

# interactions

## eff contact sampling timing and age
pred_eff_age_delay_onset_st1<- as.data.frame(pred_eff_age_delay_onset_st1)
eff_age_delay_onset_st1_sum <- data.frame(mean_proba=apply(pred_eff_age_delay_onset_st1, 1, FUN="mean", na.rm=T),
                                          sd_proba=apply(pred_eff_age_delay_onset_st1, 1, FUN="sd", na.rm=T),
                                          median_proba=apply(pred_eff_age_delay_onset_st1, 1, FUN="median", na.rm=T),
                                          Q25=apply(pred_eff_age_delay_onset_st1, 1, FUN="quantile", na.rm=T)[2,],
                                          Q75=apply(pred_eff_age_delay_onset_st1, 1, FUN="quantile", na.rm=T)[4,])

eff_age_delay_onset_st1<- cbind(eff_age_delay_onset_st1,eff_age_delay_onset_st1_sum )

ggplot(data=eff_age_delay_onset_st1) +
  geom_line(aes(y=median_proba, x=age, colour=as.factor(days_onset_st1)))+
  geom_ribbon(aes(ymin=Q25, ymax=Q75, x=age, fill= as.factor(days_onset_st1)), alpha=0.1)+
  labs(x="age (months)", y="probability of FN AFP", color="days between AFP onset and AFP stool", 
       fill="days between AFP onset and AFP stool")+
  coord_cartesian( ylim = c(0,0.7))+
  theme_bw()
ggsave("paper/figs_tables/raw/plots_FN/ME_age_x_onset_st1.png", width=6, height = 4)



## eff contact sampling and epidemic
pred_eff_contact_epi<- as.data.frame(pred_eff_contact_epi)
eff_contact_epi_sum <- data.frame(mean_proba=apply(pred_eff_contact_epi, 1, FUN="mean", na.rm=T),
                                  sd_proba=apply(pred_eff_contact_epi, 1, FUN="sd", na.rm=T),
                                  median_proba=apply(pred_eff_contact_epi, 1, FUN="median", na.rm=T),
                                  Q25=apply(pred_eff_contact_epi, 1, FUN="quantile", na.rm=T)[2,],
                                  Q75=apply(pred_eff_contact_epi, 1, FUN="quantile", na.rm=T)[4,])

eff_contact_epi<- cbind(eff_contact_epi,eff_contact_epi_sum )

ggplot(data=eff_contact_epi) +
  geom_line(aes(y=median_proba, x=epidemicC, colour=as.factor(nb_contact_collected)))+
  geom_ribbon(aes(ymin=Q25, ymax=Q75, x=epidemicC, fill= as.factor(nb_contact_collected)), alpha=0.1)+
  labs(x="number of TP cVDPV AFP in the last month", y="probability of FN AFP", color="number of contact sampled")+
  theme_bw()
ggsave("paper/figs_tables/raw/plots_FN/ME_epi_x_contactNB.png", width=6, height = 4)

## eff contact sampling timing and epidemic
pred_eff_epi_delay_onset_st1<- as.data.frame(pred_eff_epi_delay_onset_st1)
eff_epi_delay_onset_st1_sum <- data.frame(mean_proba=apply(pred_eff_epi_delay_onset_st1, 1, FUN="mean", na.rm=T),
                                          sd_proba=apply(pred_eff_epi_delay_onset_st1, 1, FUN="sd", na.rm=T),
                                          median_proba=apply(pred_eff_epi_delay_onset_st1, 1, FUN="median", na.rm=T),
                                          Q25=apply(pred_eff_epi_delay_onset_st1, 1, FUN="quantile", na.rm=T)[2,],
                                          Q75=apply(pred_eff_epi_delay_onset_st1, 1, FUN="quantile", na.rm=T)[4,])

eff_epi_delay_onset_st1<- cbind(eff_epi_delay_onset_st1,eff_epi_delay_onset_st1_sum )

ggplot(data=eff_epi_delay_onset_st1) +
  geom_line(aes(y=median_proba, x=epidemicC, colour=as.factor(days_onset_st1)))+
  geom_ribbon(aes(ymin=Q25, ymax=Q75, x=epidemicC, fill= as.factor(days_onset_st1)), alpha=0.1)+
  labs(x="number of TP cVDPV AFP in the last month", y="probability of finding FN AFP", 
       color="days between AFP onset and AFP stool", 
       fill="days between AFP onset and AFP stool")+
  coord_cartesian( ylim = c(0,0.7))+
  theme_bw()
ggsave("paper/figs_tables/raw/plots_FN/ME_epi_onset-st1.png", width=6, height = 4)

## eff contact sampling timing for AFP and contact
pred_eff_st1_st1C_delay_onset_st1<- as.data.frame(pred_eff_st1_st1C_delay_onset_st1)
eff_st1_st1C_delay_onset_st1_sum <- data.frame(mean_proba=apply(pred_eff_st1_st1C_delay_onset_st1, 1, FUN="mean", na.rm=T),
                                               sd_proba=apply(pred_eff_st1_st1C_delay_onset_st1, 1, FUN="sd", na.rm=T),
                                               median_proba=apply(pred_eff_st1_st1C_delay_onset_st1, 1, FUN="median", na.rm=T),
                                               Q25=apply(pred_eff_st1_st1C_delay_onset_st1, 1, FUN="quantile", na.rm=T)[2,],
                                               Q75=apply(pred_eff_st1_st1C_delay_onset_st1, 1, FUN="quantile", na.rm=T)[4,])

eff_st1_st1C_delay_onset_st1_sum<- cbind(eff_st1_st1C_delay_onset_st1,eff_st1_st1C_delay_onset_st1_sum )

ggplot(data=eff_st1_st1C_delay_onset_st1_sum) +
  geom_line(aes(y=median_proba, x=days_onset_st1, colour=as.factor(delay_st1_st1C)))+
  geom_ribbon(aes(ymin=Q25, ymax=Q75, x=days_onset_st1, fill= as.factor(delay_st1_st1C)), alpha=0.1)+
  labs(x="delay AFP onset to AFP’s stools", y="probability of FN AFP", 
       color="delay AFP’s stools to contact’s stools", 
       fill="delay AFP’s stools to contact’s stools")+
  coord_cartesian( ylim = c(0,0.7))+ theme_bw()+
  theme(legend.position = "bottom")
 
ggsave("paper/figs_tables/raw/plots_FN/ME_onset-st1_x_st1-st1C.png", width=6, height = 4)

