##### Analyses of the chance of having a positive contact
### Julia Ledien
## 03/10/2023
### data restricted to those having onset and stool1 of the contact within 40 days
# data

# packages
library(mefa)
library(tidyr)
library(dplyr)
library(ggplot2)
library(lubridate)
library(readxl)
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


AFP<- readRDS("data/generated/cleaned_afp_Nigeria_2016-2023.rds")

# eliminate data from 2016 and pendings
afp<- AFP%>%
  filter(year>2016 & !classif=="Pending")%>%

###################################################################################
# Bootstrap loop resampling

## define the dataset
afp<- afp%>%
  filter(nb_contact_collected>0)%>%
  filter(nb_contact_collected<4)%>%
  filter(classif=="VDPV")%>%
  filter(fn==0)%>%
  select(epid,  contact_seq_result,age, sex,  post_nOPV,  
         days_onset_st1, delay_onset_st1_contact, delay_st1_st1C,
         nb_contact_collected, epidemicC, coord_X, coord_Y)

afp$sex<-as.factor(afp$sex)
afp$post_nOPV<-as.factor(afp$post_nOPV)
afp$days_onset_st1<- as.numeric(afp$days_onset_st1)
afp$contact_seq_result<-as.factor(afp$contact_seq_result)

## build the matrix to store the results from each loop:

###list of epids used in the loop
loop_data<- matrix (0, nrow(afp), 100)
colnames(loop_data)<- 1:100
rownames(loop_data)<- afp$epid

### tuning results
tuning_res<- matrix (NA, 4, 100)
colnames(tuning_res)<- 1:100
rownames(tuning_res)<- c("n.trees", "interaction.depth", "tuning_CE_mean", "tuning_CE_sd")

### variable importance
var_imp<- matrix(NA, ncol(afp)-4, 100)
colnames(var_imp)<- 1:100
rownames(var_imp)<- colnames(afp)[3:(ncol(afp)-2)]

### internal CE (test data CE)
performance<- matrix(NA, 3, 100)
colnames(performance)<- 1:100
rownames(performance)<- c("spatial_test_set_CE_mean", "random_test_set_CE_sd", "CV_CE")

### New datasets to predict on:

#### afp with contacts
pred_afp_contact<- matrix(NA, nrow(afp), 100)
colnames(pred_afp_contact)<- 1:100
rownames(pred_afp_contact)<- afp$epid

#### AFP
pred_afp_all<- matrix(NA, nrow(AFP), 100)
colnames(pred_afp_all)<- 1:100
rownames(pred_afp_all)<- AFP$epid

#### Simulated data
data_pred<- as.data.frame(matrix(NA, nrow=400, ncol=ncol(afp)))
colnames(data_pred)<- colnames(afp)

data_pred$delay_onset_st1_contact<-c(1:100, 1:100, 1:100, 1:100)
data_pred$nb_contact_collected<- c(rep(1, 100), rep(2, 100), rep(3, 100), rep(4, 100))
data_pred$age<- mean(afp$age)
data_pred$days_onset_st1<- mean(afp$days_onset_st1)
data_pred$sex<- "Female"
data_pred$post_nOPV<- 0
data_pred$epidemicC<- mean(afp$epidemicC)
data_pred$delay_st1_st1C<-0

data_pred2<- as.data.frame(matrix(NA, nrow=400, ncol=ncol(afp)))
colnames(data_pred2)<- colnames(afp)

data_pred2$delay_onset_st1_contact<-c(1:100, 1:100, 1:100, 1:100)
data_pred2$nb_contact_collected<- c(rep(1, 100), rep(2, 100), rep(3, 100), rep(4, 100))
data_pred2$age<- mean(afp$age)
data_pred2$days_onset_st1<- mean(afp$days_onset_st1)
data_pred2$sex<- "Female"
data_pred2$post_nOPV<- 2
data_pred2$epidemicC<- mean(afp$epidemicC)
data_pred2$delay_st1_st1C<-0

data_pred<- rbind(data_pred, data_pred2)
pred_sim_data1<- matrix(NA, nrow(data_pred), 100)
colnames(pred_sim_data1)<- 1:100

data_pred3<- as.data.frame(matrix(NA, nrow=248, ncol=ncol(afp)))
colnames(data_pred3)<- colnames(afp)

data_pred3$delay_onset_st1_contact<-c(rep(5, 31), rep(10,31), rep(15,31), rep(20, 31), rep(5, 31), rep(10,31), rep(15,31), rep(20, 31))
data_pred3$nb_contact_collected<- 3
data_pred3$age<- mean(afp$age)
data_pred3$days_onset_st1<- mean(afp$days_onset_st1)
data_pred3$sex<- "Female"
data_pred3$post_nOPV<- c(rep(0, 124), rep(2, 124))
data_pred3$epidemicC<- mean(afp$epidemicC)
data_pred3$delay_st1_st1C<-0

pred_sim_data_vac<- matrix(NA, nrow(data_pred3), 100)
colnames(pred_sim_data_vac)<- 1:100

### marginal effects plot predictions
  # vector of fixed values
fix<- as.data.frame(matrix(NA, nrow=1, ncol=ncol(afp)))
colnames(fix)<- colnames(afp)

fix$delay_onset_st1_contact<-10
fix$nb_contact_collected<- 3
fix$age<- median(afp$age, na.rm=T)
fix$days_onset_st1<- median(afp$days_onset_st1)
fix$sex<- "Female"
fix$post_nOPV<- 0
fix$epidemicC<- 0
fix$delay_st1_st1C<-0

  #sex
eff_sex<-rep(fix, time=2)
eff_sex$sex[2]<-"Male"
pred_eff_sex<- matrix(NA, nrow(eff_sex), 100)
colnames(pred_eff_sex)<- 1:100

  #post nOPV
eff_post_nOPV<-rep(fix, time=3)
eff_post_nOPV$post_nOPV[2:3]<-1:2
pred_eff_post_nOPV<- matrix(NA, nrow(eff_post_nOPV), 100)
colnames(pred_eff_post_nOPV)<- 1:100

 
  #nb sampled contact
eff_NbContact<-rep(fix, time=3)
eff_NbContact$nb_contact_collected<- c(1:3)
pred_eff_NbContact<- matrix(NA, nrow(eff_NbContact), 100)
colnames(pred_eff_NbContact)<- 1:100

  # epidemic
eff_epidemic<-rep(fix, time=max(afp$epidemicC)-min(afp$epidemicC)+1)
eff_epidemic$epidemicC<- min(afp$epidemicC):max(afp$epidemicC)
pred_eff_epidemic<- matrix(NA, nrow(eff_epidemic), 100)
colnames(pred_eff_epidemic)<- 1:100

  # delay onset to contact stool
eff_delay_contact_sp<- rep(fix, time=201)
eff_delay_contact_sp$delay_onset_st1_contact <- 0:200
pred_eff_delay_contact_sp<- matrix(NA, nrow(eff_delay_contact_sp), 100)
colnames(pred_eff_delay_contact_sp)<- 1:100

  #delay onset to afp stool
eff_delay_afp_sp<- rep(fix, time=201)
eff_delay_afp_sp$days_onset_st1 <- 0:200
pred_eff_delay_afp_sp<- matrix(NA, nrow(eff_delay_afp_sp), 100)
colnames(pred_eff_delay_afp_sp)<- 1:100

  # delay afp stool to contact stool
eff_delay_st1_st1C<- rep(fix, time=201)
eff_delay_st1_st1C$delay_st1_st1C<- 0:200
pred_eff_delay_st1_st1C<-matrix(NA, nrow(eff_delay_st1_st1C), 100)
colnames(pred_eff_delay_st1_st1C)<- 1:100

  # age
eff_age<- rep(fix, time= max(afp$age, na.rm=T)+1)
eff_age$age<- 0:max(afp$age, na.rm=T)
pred_eff_age<- matrix(NA, nrow(eff_age), 100)
colnames(pred_eff_age)<- 1:100

  # interaction of delays
eff_delays<- rep(fix, time=400)
eff_delays$days_onset_st1 <-rep(0:99, 4)
eff_delays$delay_onset_st1_contact <-c(rep(2, 100), rep(7, 100), rep(15, 100), rep(25, 100))
pred_eff_delays<- matrix(NA, nrow(eff_delays), 100)
colnames(pred_eff_delays)<- 1:100

# interaction of delays stools
eff_delaysST<- rep(fix, time=300)
eff_delaysST$delay_st1_st1C <-rep(0:99, 3)
eff_delaysST$delay_onset_st1_contact <-c(rep(2, 100), rep(7, 100), rep(25, 100))
pred_eff_delaysST<- matrix(NA, nrow(eff_delaysST), 100)
colnames(pred_eff_delaysST)<- 1:100

  # interaction epidemic and nb contact
eff_contact_epi<-rep(fix, time=20*3)
eff_contact_epi$nb_contact_collected<- c(rep(1, 20), rep(2, 20), rep(3, 20))
eff_contact_epi$epidemicC<- rep(1:20, 3)
pred_eff_contact_epi<- matrix(NA, nrow(eff_contact_epi), 100)
colnames(pred_eff_contact_epi)<- 1:100

# interaction epidemic and delay onset st1C
eff_epi_delay_onset_st1C<-rep(fix, time=20*4)
eff_epi_delay_onset_st1C$delay_onset_st1_contact<- c(rep(2, 20), rep(7, 20), rep(15, 20), rep(25, 20))
eff_epi_delay_onset_st1C$epidemicC<- rep(1:20, 4)
pred_eff_epi_delay_onset_st1C<- matrix(NA, nrow(eff_epi_delay_onset_st1C), 100)
colnames(pred_eff_epi_delay_onset_st1C)<- 1:100

### prediction on afp without contacts
  ## if they had 1 contact:
no_contact_1<- AFP %>%
  filter(nb_contact_collected==0)%>%
  filter(classif=="VDPV")
no_contact_1$days_onset_st1<-1
no_contact_1$delay_onset_st1_contact<- 10
no_contact_1$delay_st1_st1C<-2
no_contact_1$nb_contact_collected<-1
pred_no_contact_1<- matrix(NA, nrow(no_contact_1), 100)
colnames(pred_no_contact_1)<- 1:100

  ## if they had 2 contacts
no_contact_2<-no_contact_1
no_contact_2$nb_contact_collected<-2
pred_no_contact_2<- matrix(NA, nrow(no_contact_2), 100)
colnames(pred_no_contact_2)<- 1:100

  ## if they had 3 contacts
no_contact_3<-no_contact_1
no_contact_3$nb_contact_collected<-3
pred_no_contact_3<- matrix(NA, nrow(no_contact_3), 100)
colnames(pred_no_contact_3)<- 1:100

## prediction data save
saveRDS(data_pred, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/data_pred")
saveRDS(data_pred3, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/data_pred3")
saveRDS(no_contact_1, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/no_contact_1")
saveRDS(eff_age, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/eff_age")
saveRDS(eff_sex, "results/contact_BRT_model/eff_sex")
saveRDS(eff_post_nOPV, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/eff_post_nOPV")
saveRDS(eff_epi_delay_onset_st1C, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/eff_epi_delay_onset_st1C")
saveRDS(eff_NbContact, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/eff_NbContact")
saveRDS(eff_epidemic, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/eff_epidemic")
saveRDS(eff_delay_afp_sp, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/eff_delay_afp_sp")
saveRDS(eff_delay_contact_sp, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/eff_delay_contact_sp")
saveRDS(eff_delays, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/eff_delays")
saveRDS(eff_delay_st1_st1C, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/eff_delay_st1_st1C")
saveRDS(eff_contact_epi, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/eff_contact_epi")
saveRDS(eff_delaysST, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/eff_delaysST")


## BRT BOOTSTRAP LOOP
for (i in 1:100){
  ## select the data for the loop:
  ###sample in negative to get balanced dataset
  neg<- rownames(afp)[which(afp$contact_seq_result==0)]
  pos<- rownames(afp)[which(afp$contact_seq_result==1)]
  spos<- sample(pos, length(pos)-20)
  sneg<- sample(neg, length(spos))
  sampled<- c(spos, sneg)
  data_s<- afp[ sampled,2:ncol(afp)]
  
  ### store sampling information
  loop_data[which(rownames(loop_data) %in% afp$epid[which(rownames(afp) %in% 
                                                            sampled)]),i]<-1
  
  ## define the model
  ### learners
  class_BRT<-lrn("classif.gbm", predict_type="prob")
  
  ### Measures of performances and resampling
  resampling_rand =  rsmp("repeated_cv", folds = 10, repeats = 2)
  resampling_sp_coord = rsmp("repeated_spcv_coords", folds = 10, repeats = 2)
  
  ###task
  Task_Class_con<- TaskClassifST$new(id =  "Risk_con",data_s, target = "contact_seq_result", positive ="1"
                    , coordinate_names = c("coord_X", "coord_Y"),coords_as_features = F)
  
  ## tuning of the hyperparameters
  ###Auto-tune system details
  terminator <-trm("evals", n_evals = 15)
  tuner <- tnr("grid_search")
  tune_ps_brt <- ParamSet$new(list(#ParamDbl$new("shrinkage ", lower = 0.00001, upper = 0.01),
    ParamInt$new("n.trees", lower = 50, upper =3000 )
    , ParamInt$new("interaction.depth", lower=1, upper=5)
  ))
  
  ###Nested resampling coord:
  at_presence_brt1 <- AutoTuner$new(
    learner = class_BRT,
    resampling = resampling_sp_coord,
    measure =  mlr3::msr("classif.ce"),
    search_space = tune_ps_brt,
    terminator = terminator,
    tuner = tuner,
    store_models = TRUE
  )
  
  at_presence_brt1$train(Task_Class_con)
  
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
  
  class_BRT$train(Task_Class_con)
  
  ## Importance of variables
  filt_class_con_BRT<- flt("importance", learner=class_BRT)
  filt_class_con_BRT$calculate(Task_Class_con)
  imp<- as.data.frame(filt_class_con_BRT$scores)
  
  for (v in rownames(var_imp)){
    var_imp[v,i]<- imp$`filt_class_con_BRT$scores`[rownames(imp)==v]
  }
  
  ## performances
  ### resampling
  rr_sp_BRT = resample( # spatial resampling
    task = Task_Class_con, 
    learner = class_BRT,
    resampling = resampling_sp_coord)
  
  rr_nsp_BRT = resample(
    task = Task_Class_con, 
    learner = class_BRT, #non-spatial resampling to compare with
    resampling = resampling_rand)
  
  ### resampling CE for the test set
  perfo<-rr_sp_BRT$score()
  perfo_rand<-rr_nsp_BRT$score()
  performance[1,i]<-mean(perfo$classif.ce)
  performance[2,i]<-mean(perfo_rand$classif.ce)
  
  ### cross-validation
  cv_pred<- afp[which(!rownames(afp) %in% sampled), 2:ncol(afp)]
  cv<- class_BRT$predict_newdata(cv_pred)
  performance[3,i]<-cv$score()  
  
  
  ## predictions
  
  ###afp with contacts
  pred_all<-class_BRT$predict_newdata(afp)
  pred_afp_contact[,i]<- pred_all$prob[,1]
  
  ### AFP
  pred_afp<-class_BRT$predict_newdata(AFP)
  pred_afp_all[,i]<- pred_afp$prob[,1]
  
  ### simulated data1
  pred_sim1<- class_BRT$predict_newdata(data_pred)
  pred_sim_data1[,i]<- pred_sim1$prob[,1]
  
  ### simulated data vac
  pred_sim2<- class_BRT$predict_newdata(data_pred3)
  pred_sim_data_vac[,i]<- pred_sim2$prob[,1]
  
  ### marginal effects
  p1<- class_BRT$predict_newdata(eff_age)
  pred_eff_age[,i]<- p1$prob[,1]
  
  p2<- class_BRT$predict_newdata(eff_sex)
  pred_eff_sex[,i]<- p2$prob[,1]
  
  p3<- class_BRT$predict_newdata(eff_post_nOPV)
  pred_eff_post_nOPV[,i]<- p3$prob[,1]
  
  p5<- class_BRT$predict_newdata(eff_epi_delay_onset_st1C)
  pred_eff_epi_delay_onset_st1C[,i]<- p5$prob[,1]
  
  p6<- class_BRT$predict_newdata(eff_NbContact)
  pred_eff_NbContact[,i]<- p6$prob[,1]
  
  p9<- class_BRT$predict_newdata(eff_epidemic)
  pred_eff_epidemic[,i]<- p9$prob[,1]
  
  p10<- class_BRT$predict_newdata(eff_delay_afp_sp)
  pred_eff_delay_afp_sp[,i]<- p10$prob[,1]
  
  p11<- class_BRT$predict_newdata(eff_delay_contact_sp)
  pred_eff_delay_contact_sp[,i]<- p11$prob[,1]
  
  p12<-class_BRT$predict_newdata(eff_delays)
  pred_eff_delays[,i]<- p12$prob[,1]
  
  p13<- class_BRT$predict_newdata(eff_delay_st1_st1C)
  pred_eff_delay_st1_st1C[,i]<-p13$prob[,1]
  
  p14<- class_BRT$predict_newdata(eff_contact_epi)
  pred_eff_contact_epi[,i]<-p14$prob[,1]
    
  p15<-class_BRT$predict_newdata(eff_delaysST)
  pred_eff_delaysST[,i]<- p15$prob[,1]
  
  ### get number of false negative on AFP without contact
  pc1<- class_BRT$predict_newdata(no_contact_1)
  pred_no_contact_1[,i]<- pc1$prob[,1]
  
  pc2<- class_BRT$predict_newdata(no_contact_2)
  pred_no_contact_2[,i]<- pc2$prob[,1]
  
  pc3<- class_BRT$predict_newdata(no_contact_3)
  pred_no_contact_3[,i]<- pc3$prob[,1]
}


saveRDS(loop_data, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/C123_loop_data")
saveRDS(tuning_res, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/C123_tuning_res")
saveRDS(performance, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/C123_performance")
saveRDS(var_imp, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/C123_var_imp")
saveRDS(pred_sim_data_vac, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/C123_pred_sim_data_vac")
saveRDS(pred_sim_data1, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/C123_pred_sim_data1")
saveRDS(pred_afp_all, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/C123_pred_afp_all")
saveRDS(pred_afp_contact, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/C123_pred_afp_contact")
saveRDS(pred_no_contact_1, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/C123_pred_no_contact_1")
saveRDS(pred_no_contact_2, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/C123_pred_no_contact_2")
saveRDS(pred_no_contact_3, "results/contact_BRT_model/C123_pred_no_contact_3")
saveRDS(pred_eff_age, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/C123_pred_eff_age")
saveRDS(pred_eff_delay_afp_sp, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/C123_pred_eff_delay_afp_sp")
saveRDS(pred_eff_delay_contact_sp, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/C123_pred_eff_delay_contact_sp")
saveRDS(pred_eff_epidemic, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/C123_pred_eff_epidemic")
saveRDS(pred_eff_NbContact, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/C123_pred_eff_NbContact")
saveRDS(pred_eff_epi_delay_onset_st1C, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/C123_pred_eff_epi_delay_onset_st1C")
saveRDS(pred_eff_post_nOPV, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/C123_pred_eff_post_nOPV")
saveRDS(pred_eff_sex, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/C123_pred_eff_sex")
saveRDS(pred_eff_delays, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/C123_pred_eff_delays")
saveRDS(pred_eff_delay_st1_st1C, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/C123_pred_eff_delay_st1_st1C")
saveRDS(pred_eff_contact_epi, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/C123_pred_eff_contact_epi")
saveRDS(pred_eff_delaysST, "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/C123_pred_eff_delaysST")




tuning_res<- as.data.frame(t(tuning_res))
summary(tuning_res)

performance<- as.data.frame(t(performance))
t1<-summary(performance)
t1
write.csv(t1, "paper/figs_tables/raw/BRT_contact_table1.csv")

var_imp<- as.data.frame(var_imp)
var_imp$factors<- rownames(var_imp)
imp<- var_imp%>%
  pivot_longer(cols=1:100, names_to="boot_it", values_to = "importance")
ggplot(data=imp)+ geom_violin(aes(x=importance, y=factors))
ggplot(data=imp)+ geom_boxplot(aes(x=importance, y=factors))

imp_sum<- imp%>%
  select(importance, factors)%>%
  group_by(factors)%>%
  summarise(cummulated_importance=sum(importance, na.rm=T), 
            avg_importance=mean(importance, na.rm=T), 
            sd_importance=sd(importance, na.rm=T))%>%
  arrange(.,cummulated_importance)
positions<- imp_sum$factors

imp_sum$scaled_imp<- (imp_sum$cummulated_importance/sum(imp_sum$cummulated_importance))*100
ggplot(imp_sum)+geom_col(aes(y=factors, x=scaled_imp))  + 
  scale_y_discrete(limits = positions, labels=c(
    "nb of contacts by AFP index case",
    "nOPV2 activities in the last 6 months",
    "sex of AFP",
    "delay AFP’s stools to contact’s stools",
    "delay AFP onset to AFP’s stools",
    "nb of TP AFP cases in the last months",
    "age of AFP (months)", 
    "delay AFP onset to contact’s stools"
  ))+
  labs(x="relative contribution (%)", y="factors")+
  theme_bw()
ggsave("paper/figs_tables/raw/scaled_BRT_contact_importance_fig2.2.png", height = 3, width=8)


### Marginal effect plots
theme_bw()+ coord_cartesian(ylim=c(0,0.7), xlim=c(0,50))
# delay onset_contact_sample
pred_eff_delay_contact_sp<- as.data.frame(pred_eff_delay_contact_sp)
eff_delay_contact_sp_sum <- data.frame(mean_proba=apply(pred_eff_delay_contact_sp, 1, FUN="mean", na.rm=T),
                                       sd_proba=apply(pred_eff_delay_contact_sp, 1, FUN="sd", na.rm=T),
                                       median_proba=apply(pred_eff_delay_contact_sp, 1, FUN="median", na.rm=T),
                                       Q25=apply(pred_eff_delay_contact_sp, 1, FUN="quantile", na.rm=T)[2,],
                                       Q75=apply(pred_eff_delay_contact_sp, 1, FUN="quantile", na.rm=T)[4,])


eff_delay_contact_sp_sum<- cbind(eff_delay_contact_sp_sum,eff_delay_contact_sp )

ggplot(data=eff_delay_contact_sp_sum)+ geom_line(aes(y=median_proba, x=delay_onset_st1_contact))+
  geom_ribbon(aes(ymin=Q25, ymax=Q75, x=delay_onset_st1_contact), alpha=0.1)+
  labs(x="delay AFP onset to contact’s stools", y="probability of cVDPV2 contact")+
  theme_bw()+ coord_cartesian(ylim=c(0,0.7), xlim=c(0,50))
ggsave("paper/figs_tables/raw/BRT_contact_effect_delay_o_st1c.png", height = 3, width=3)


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
  labs(x="age of AFP (months)", y="probability of cVDPV2 contact")+
  theme_bw()+ coord_cartesian(ylim=c(0,0.7),xlim=c(0, 100))
ggsave("paper/figs_tables/raw/BRT_contact_effect_age.png", height = 3, width=3)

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
  labs(x="nb of TP AFP cases in the last months", y="probability of cVDPV2 contact")+
  theme_bw()+ coord_cartesian(ylim=c(0,0.7))
ggsave("paper/figs_tables/raw/BRT_contact_effect_delay_epidemic.png", height = 3, width=3)


# delay onset_afp_sample
pred_eff_delay_afp_sp<- as.data.frame(pred_eff_delay_afp_sp)
eff_delay_afp_sp_sum <- data.frame(mean_proba=apply(pred_eff_delay_afp_sp, 1, FUN="mean", na.rm=T),
                                       sd_proba=apply(pred_eff_delay_afp_sp, 1, FUN="sd", na.rm=T),
                                       median_proba=apply(pred_eff_delay_afp_sp, 1, FUN="median", na.rm=T),
                                       Q25=apply(pred_eff_delay_afp_sp, 1, FUN="quantile", na.rm=T)[2,],
                                       Q75=apply(pred_eff_delay_afp_sp, 1, FUN="quantile", na.rm=T)[4,])


eff_delay_afp_sp_sum<- cbind(eff_delay_afp_sp_sum,eff_delay_afp_sp )

ggplot(data=eff_delay_afp_sp_sum)+ geom_line(aes(y=median_proba, x=days_onset_st1))+
  geom_ribbon(aes(ymin=Q25, ymax=Q75, x=days_onset_st1), alpha=0.1)+
  labs(x="delay AFP onset to AFP’s stools", y="probability of cVDPV2 contact")+
  theme_bw()+ coord_cartesian(ylim=c(0,0.7),xlim=c(0,50))
ggsave("paper/figs_tables/raw/BRT_contact_effect_delay_o_st1.png", height = 3, width=3)

# delay afp stool contact stool
pred_eff_delay_st1_st1C<- as.data.frame(pred_eff_delay_st1_st1C)
eff_delay_st1_st1C_sum <- data.frame(mean_proba=apply(pred_eff_delay_st1_st1C, 1, FUN="mean", na.rm=T),
                                     sd_proba=apply(pred_eff_delay_st1_st1C, 1, FUN="sd", na.rm=T),
                                     median_proba=apply(pred_eff_delay_st1_st1C, 1, FUN="median", na.rm=T),
                                     Q25=apply(pred_eff_delay_st1_st1C, 1, FUN="quantile", na.rm=T)[2,],
                                     Q75=apply(pred_eff_delay_st1_st1C, 1, FUN="quantile", na.rm=T)[4,])


eff_delay_st1_st1C_sum<- cbind(eff_delay_st1_st1C_sum,eff_delay_st1_st1C )

ggplot(data=eff_delay_st1_st1C_sum)+ geom_line(aes(y=median_proba, x=delay_st1_st1C))+
  geom_ribbon(aes(ymin=Q25, ymax=Q75, x=delay_st1_st1C), alpha=0.1)+
  labs(x="delay AFP’s stools to contact’s stools", y="probability of cVDPV2 contact")+
  theme_bw()+ coord_cartesian(ylim=c(0,0.7),xlim=c(0,30))
  ggsave("paper/figs_tables/raw/BRT_contact_effect_delay_st1_st1c.png", height = 3, width=3)

#sex
pred_eff_sex<- as.data.frame(pred_eff_sex)
eff_sex_sum <- data.frame(mean_proba=apply(pred_eff_sex, 1, FUN="mean", na.rm=T),
                          sd_proba=apply(pred_eff_sex, 1, FUN="sd", na.rm=T),
                          median_proba=apply(pred_eff_sex, 1, FUN="median", na.rm=T),
                          Q25=apply(pred_eff_sex, 1, FUN="quantile", na.rm=T)[2,],
                          Q75=apply(pred_eff_sex, 1, FUN="quantile", na.rm=T)[4,])


eff_sex_sum<- cbind(eff_sex_sum,eff_sex )

ggplot(data=eff_sex_sum)+ geom_boxplot(aes(y=median_proba, x=as.factor(sex)))+
  geom_errorbar(aes(ymin=Q25, ymax=Q75, x=as.factor(sex)), alpha=0.5)+
  labs(x="sex of AFP", y="probability of cVDPV2 contact")+
  theme_bw()+ coord_cartesian(ylim=c(0,0.7))
ggsave("paper/figs_tables/raw/BRT_contact_effect_sex.png", height = 3, width=3)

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
  labs(x="nOPV2 activities in the area", y="probability of cVDPV2 contact")+
  scale_x_discrete( labels=c(
    "never", "within 6 months", ">6 months"))+
  theme_bw()+ coord_cartesian(ylim=c(0,0.7))
ggsave("paper/figs_tables/raw/BRT_contact_effect_nOPV.png", height = 3, width=3)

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
  labs(x="nb of contacts by AFP index case", y="probability of cVDPV2 contact")+
  theme_bw()+ coord_cartesian(ylim=c(0,0.7))
ggsave("paper/figs_tables/raw/BRT_contact_effect_nb_contact.png", height = 3, width=3)



## interactions
pred_afp_all<- as.data.frame(pred_afp_all)
afp_prediction<- pred_afp_all %>%
  mutate(epid=rownames(pred_afp_all))%>%
  pivot_longer(cols=1:100, names_to="boot_it", values_to = "prob")%>%
  mutate(truth=ifelse(epid %in% afp$epid[which(afp$contact_seq_result==1)], "cVDPV2 contact", "negative contact"))%>%
  arrange(.,truth)
table(afp_prediction$truth)

afp_pred_sum<- afp_prediction%>%
  select(epid, prob, truth)%>%
  group_by(epid, truth)%>%
  summarise(mean_prob=mean(prob, na.rm=T), sd_prob=sd(prob, na.rm=T), median_prob=median(prob, na.rm=T), Q25=quantile(prob, 0.25, na.rm=T), Q75=quantile(prob, 0.75, na.rm=T))%>%
  arrange(.,mean_prob)

positions2<-afp_pred_sum$epid
ggplot(afp_prediction)+ geom_point(aes(x=prob, y=epid, color=truth), size=0.5)+ 
  geom_vline(aes(xintercept=0.5), linewidth=2)+
  scale_y_discrete(limits = positions2)+
  geom_point(data=afp_pred_sum, aes(x=median_prob, y=epid))

pred_sim_data1<- as.data.frame(pred_sim_data1)

sim_data1 <- data.frame(mean_proba=apply(pred_sim_data1, 1, FUN="mean", na.rm=T),
                        sd_proba=apply(pred_sim_data1, 1, FUN="sd", na.rm=T),
                        median_proba=apply(pred_sim_data1, 1, FUN="median", na.rm=T),
                        Q25=apply(pred_sim_data1, 1, FUN="quantile", na.rm=T)[2,],
                        Q75=apply(pred_sim_data1, 1, FUN="quantile", na.rm=T)[4,])

data_pred<- cbind(data_pred, sim_data1) 
data_pred$nOPV<- NA
data_pred$nOPV[data_pred$post_nOPV==0]<- "no nOPV"
data_pred$nOPV[data_pred$post_nOPV==2]<- "post nOPV"


ggplot(data=data_pred[which(data_pred$nb_contact_collected<4),]) +
  geom_line(aes(y=mean_proba, x=delay_onset_st1_contact, colour= as.factor(nOPV)))+
  geom_ribbon(aes(ymin=mean_proba-sd_proba, ymax=mean_proba+sd_proba, x=delay_onset_st1_contact, fill= as.factor(nOPV)), alpha=0.2)+
  facet_grid(~nb_contact_collected)+
  labs(x="days between onset of symptoms and contacts' stool sample", y="probability of finding cVDPV2 contacts", color="nOPV activities")+
  theme_bw()+ coord_cartesian(ylim=c(0,0.7))

ggplot(data=data_pred[which(data_pred$nb_contact_collected<4),]) +
  geom_line(aes(y=median_proba, x=delay_onset_st1_contact, colour= as.factor(nOPV)))+
  geom_ribbon(aes(ymin=Q25, ymax=Q75, x=delay_onset_st1_contact, fill= as.factor(nOPV)), alpha=0.2)+
  facet_grid(~nb_contact_collected)+
  labs(x="days between onset of symptoms and contacts' stool sample", y="probability of finding cVDPV2 contacts", color="nOPV activities")+
  theme_bw()+ coord_cartesian(ylim=c(0,0.7))



ggplot(data=data_pred[which(data_pred$nb_contact_collected<4),]) +
  geom_line(aes(y=mean_proba, x=delay_onset_st1_contact, colour=as.factor(nb_contact_collected)))+
  geom_ribbon(aes(ymin=mean_proba-sd_proba, ymax=mean_proba+sd_proba, x=delay_onset_st1_contact, fill= as.factor(nb_contact_collected)), alpha=0.2)+
  facet_grid(~nOPV)+
  labs(x="days between onset of symptoms and contacts' stool sample", y="probability of finding cVDPV2 contacts", color="number of contact sampled")+
  theme_bw()+ coord_cartesian(ylim=c(0,0.7))

pred_sim_data_vac<- as.data.frame(pred_sim_data_vac)
sim_data_vac <- data.frame(mean_proba=apply(pred_sim_data_vac, 1, FUN="mean", na.rm=T),
                           sd_proba=apply(pred_sim_data_vac, 1, FUN="sd", na.rm=T),
                           median_proba=apply(pred_sim_data_vac, 1, FUN="median", na.rm=T),
                           Q25=apply(pred_sim_data_vac, 1, FUN="quantile", na.rm=T)[2,],
                           Q75=apply(pred_sim_data_vac, 1, FUN="quantile", na.rm=T)[4,])

data_pred3<- cbind(data_pred3,sim_data_vac )


ggplot(AFP)+ geom_bar(aes(y=name_adm1, fill=as.factor(OVP_doses_all)))+
  facet_grid(~cVDPV2)

data_pred3$nOPV<- NA
data_pred3$nOPV[data_pred3$post_nOPV==0]<- "no nOPV"
data_pred3$nOPV[data_pred3$post_nOPV==2]<- "post nOPV"


## eff delays
pred_eff_delays<- as.data.frame(pred_eff_delays)
eff_delays_sum <- data.frame(mean_proba=apply(pred_eff_delays, 1, FUN="mean", na.rm=T),
                           sd_proba=apply(pred_eff_delays, 1, FUN="sd", na.rm=T),
                           median_proba=apply(pred_eff_delays, 1, FUN="median", na.rm=T),
                           Q25=apply(pred_eff_delays, 1, FUN="quantile", na.rm=T)[2,],
                           Q75=apply(pred_eff_delays, 1, FUN="quantile", na.rm=T)[4,])

eff_delays<- cbind(eff_delays,eff_delays_sum )

ggplot(data=eff_delays) +
  geom_line(aes(y=median_proba, x=days_onset_st1, colour=as.factor(delay_onset_st1_contact)))+
  geom_ribbon(aes(ymin=Q25, ymax=Q75, x=days_onset_st1, fill= as.factor(delay_onset_st1_contact)), alpha=0.1)+
  labs(x="delay onset to AFP sampling", y="probability of finding cVDPV2 contacts", color="delay onset to sampling")+
  theme_bw()+ coord_cartesian(ylim=c(0,0.7))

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
  labs(x="number of TP cVDPV AFP in the last month", y="probability of finding cVDPV2 contacts", color="number of contact sampled")+
  theme_bw()+ coord_cartesian(ylim=c(0,0.7))

## eff delays stools
pred_eff_delaysST<- as.data.frame(pred_eff_delaysST)
eff_delaysST_sum <- data.frame(mean_proba=apply(pred_eff_delaysST, 1, FUN="mean", na.rm=T),
                             sd_proba=apply(pred_eff_delaysST, 1, FUN="sd", na.rm=T),
                             median_proba=apply(pred_eff_delaysST, 1, FUN="median", na.rm=T),
                             Q25=apply(pred_eff_delaysST, 1, FUN="quantile", na.rm=T)[2,],
                             Q75=apply(pred_eff_delaysST, 1, FUN="quantile", na.rm=T)[4,])

eff_delaysST<- cbind(eff_delaysST,eff_delaysST_sum )

ggplot(data=eff_delaysST) +
  geom_line(aes(y=median_proba, x=delay_st1_st1C , colour=as.factor(delay_onset_st1_contact)))+
  geom_ribbon(aes(ymin=Q25, ymax=Q75, x=delay_st1_st1C , fill= as.factor(delay_onset_st1_contact)), alpha=0.1)+
  labs(x="delay AFP sampling to contact sampling", y="probability of finding cVDPV2 contacts", color="delay AFP onset to contact sampling")+
  theme_bw()+ coord_cartesian(ylim=c(0,0.7))



### overall accuracy
pred_afp_contact<- as.data.frame(pred_afp_contact)
afp_contact_sum <- data.frame(mean_proba=apply(pred_afp_contact, 1, FUN="mean", na.rm=T),
                               sd_proba=apply(pred_afp_contact, 1, FUN="sd", na.rm=T),
                               median_proba=apply(pred_afp_contact, 1, FUN="median", na.rm=T),
                               Q25=apply(pred_afp_contact, 1, FUN="quantile", na.rm=T)[2,],
                               Q75=apply(pred_afp_contact, 1, FUN="quantile", na.rm=T)[4,])

afp_contact<- cbind(afp,afp_contact_sum )
afp_contact$pro<- ifelse(afp_contact$median_proba>0.5, "cVDPV contact", "negative contact")

afp_contact$cVDPV_AFP<- ifelse(afp_contact$epid %in% AFP$epid[which(AFP$classif=="VDPV")], "cVDPV AFP", "non-polio AFP")
table(afp_contact$cVDPV_AFP)
table(afp_contact$cVDPV_AFP, afp_contact$contact_seq_result)

ggplot(afp_contact)+ geom_violin(aes(x=contact_seq_result, y=median_proba))+
  geom_hline(aes(yintercept=0.5))+  
  labs(x="observed contact results", y="predicted probability of cVDPV contact")+
  facet_grid(~cVDPV_AFP)+
  theme_bw()

table(afp_contact$contact_seq_result, afp_contact$pro)


