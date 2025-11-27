# AFP contact data importance
# create new variables
# 14/09/2023
# Julia Ledien
# V1

#packages
library(readxl)
library(tidyr)
library(dplyr)
library(ggplot2)
library(lubridate)
source("scripts/fun_get_post_nOPV_var.R")

#data
AFP<- readRDS("data/generated/01_AFP_Nigeria_2016-2023.rds")
contact<-  readRDS("data/generated/01_contact_Nigeria_2016-2023.rds")
fn_tes <- read_excel("data/AFP_surveillance_index/from Tesfaye/Updated_cVDPV2 List_12082023.xlsx")

# 1. AFP data
### year and month
AFP$year<- year(ymd(AFP$date_onset))
AFP$month <- month(ymd(AFP$date_onset))

### count the number of contacts by AFP
  ### nb contact that had their stool collected (including those not tested)
AFP$nb_contact_collected<- NA

for(i in 1:nrow(AFP)){
  c<- contact %>%
    filter(epid_afp_match == AFP$epid[i])
  AFP$nb_contact_collected[i]<- nrow(c) 
}
table(AFP$nb_contact_collected)


### viruses serotype data
table(AFP$viruses)
AFP$cell_cult_res<-"neg"
AFP$cell_cult_res[which(AFP$viruses=="cVDPV2")] <-"V2"
AFP$cell_cult_res[which(AFP$viruses=="cVDPV2, VACCINE1")] <-"V1+V2"
AFP$cell_cult_res[which(AFP$viruses=="cVDPV2, VACCINE1, VACCINE3")] <-"V1+V2+V3"
AFP$cell_cult_res[which(AFP$viruses=="cVDPV2, VACCINE2-n")] <-"V2"
AFP$cell_cult_res[which(AFP$viruses=="cVDPV2, VACCINE3")] <-"V2+V3"
AFP$cell_cult_res[which(AFP$viruses=="NPEV")] <-"NPENT"
AFP$cell_cult_res[which(AFP$viruses=="VACCINE1")] <-"V1"
AFP$cell_cult_res[which(AFP$viruses=="VACCINE1, VACCINE2")] <-"V1+V2"
AFP$cell_cult_res[which(AFP$viruses=="VACCINE1, VACCINE2, VACCINE3")] <-"V1+V2+V3"
AFP$cell_cult_res[which(AFP$viruses=="VACCINE1, VACCINE3")] <-"V1+V3"
AFP$cell_cult_res[which(AFP$viruses=="VACCINE1, VACCINE3, VDPV2")] <-"V1+V2+V3"
AFP$cell_cult_res[which(AFP$viruses=="VACCINE2")] <-"V2"
AFP$cell_cult_res[which(AFP$viruses=="VACCINE2-n")] <-"V2"
AFP$cell_cult_res[which(AFP$viruses=="VACCINE2-n, VACCINE3")] <-"V2+V3"
AFP$cell_cult_res[which(AFP$viruses=="VACCINE2, VACCINE3")] <-"V2+V3"
AFP$cell_cult_res[which(AFP$viruses=="VACCINE3")] <-"V3"
AFP$cell_cult_res[which(AFP$viruses=="VDPV2")] <-"V2"
table(AFP$cell_cult_res)


### calculate days since onset for the AFP:
AFP$days_onset_st1<- as.Date(AFP$date_stool1) - as.Date(AFP$date_onset)

#### create the new variables for contact surveillance:
AFP$post_nOPV<- get_post_nOPV_var(AFP)

### false negative
fn_tes <- fn_tes %>%
  filter(`Linked with`%in% c("Contact is cVDPV2", "Index for Contact") | Neclotide %in% c("Index for Contact", "Index to Contact cVDPV2"))#n=123
AFP$fn<- ifelse(AFP$epid %in% fn_tes$EPIDNUM, 1, 0)
table(AFP$fn)

#################################################################################
# contact data
### year and month
contact$year<- year(ymd(contact$date_stool1))
contact$month<- month(ymd(contact$date_stool1))

####### Add the FN data
AFP_with_contact_pos<- unique(contact$epid_afp_match[which(contact$test_results== "Pos")]) #n=1645
contact$fn<- ifelse(contact$epid_afp_match %in% fn_tes$EPIDNUM, 1, 0)
table(contact$fn)

### calculate time between AFP onset and stool collection of contact:
contact$delay_onset_st1C<- NA

for (i in 1: nrow(contact)){
  if(!contact$epid_afp_match[i]=="" &
     length(AFP$date_onset[which(AFP$epid==contact$epid_afp_match[i])])>0){
    
    contact$delay_onset_st1C[i]<- as.Date(contact$date_stool1[i])- as.Date(
      AFP$date_onset[which(AFP$epid==contact$epid_afp_match[i])])
    
  }
}

summary(contact$delay_onset_st1C)

delay_errors2<- contact %>%
  filter(delay_onset_st1C<0 | delay_onset_st1C>200)## 61 contact with suspicious dates


### variable to show if the AFP is polio positive for each contact
polio_AFP<- AFP$epid[which(AFP$classif=="VDPV")] 
contact$afp_polio<- ifelse(contact$epid_afp_match %in% polio_AFP, "positive", "negative")
table(contact$afp_polio)


### create a variable to assess if the contact has been fully tested, partially or not.
contact$testing<- "incomplete"
contact$testing[which(is.na(contact$nucleotide_diff_Sabin2)==F)]<- "complete"
contact$testing[which(is.na(contact$nucleotide_diff_VDPV2)==F)]<- "complete"
contact$testing[which(contact$final_cell_result %in% c("2-Negative","3-NPENT" ))]<- "complete"
contact$testing[which(contact$cell_culture_results %in% c("V1", "V3", "V1+V3" ))]<- "complete"
contact$testing[which(contact$cell_culture_results == "NPENT+polio" & contact$v2== "4-nOPV2")]<- "complete"
contact$testing[which(contact$v2== "2-No")]<- "complete"

table(contact$testing)


### nb of contact tested 
AFP$nb_contact<- NA

for(i in 1:nrow(AFP)){
  c<- contact %>%
    filter(!testing=="incomplete")%>%
    filter(epid_afp_match == AFP$epid[i])
  AFP$nb_contact[i]<- nrow(c) 
}
table(AFP$nb_contact)


### AFP variable of the delay between onset and contact stool sample
AFP$delay_onset_st1_contact<-NA
for (i in 1:nrow(AFP)){
  if(AFP$nb_contact[i]>0){
    AFP$delay_onset_st1_contact[i]<- as.Date(min(
      contact$date_stool1[which(contact$epid_afp_match==AFP$epid[i])]))- 
      as.Date(AFP$date_onset[i])
  }
}

summary(AFP$delay_onset_st1_contact)

## epidemics based on contact stool sample
AFP$epidemicC<- NA
for (i in 1:nrow(AFP)){
  con_date<-  contact$date_stool1[which(contact$epid_afp_match==AFP$epid[i])]
  
  if(length(con_date)>0){
  temp<- AFP%>%
    filter(classif=="VDPV" &
             fn==0 &
             name_adm1== AFP$name_adm1[i] &
             as.Date(date_stool1)<as.Date(min(con_date)) &
             as.Date(date_stool1)>=as.Date(min(con_date)%m-% months(1))  ) %>%
    select(epid)
  
   AFP$epidemicC[i]<- nrow(temp) 
}}

table(AFP$epidemicC)

### count the number of cVDPV2 contact by AFP
#### AFP having at least one positive contact (positive for Sabin, PV or nOPV2)
pos_con<- contact%>%
  filter(test_results=="Pos")
AFP$contact_result<- ifelse(AFP$epid %in% pos_con$epid_afp_match, 1, 0)

#### AFP having at least one contact with a sequence defining a cVDPV2
seq_pos_con<- contact %>%
  filter(seq_result=="Pos")
AFP$contact_seq_result<- ifelse(AFP$epid %in% seq_pos_con$epid_afp_match, 1, 0)


### variable of the average delay between the stool collection of the AFP and the contact
AFP$delay_st1_st1C<- NA
for (i in 1:nrow(AFP)){
  AFP$delay_st1_st1C[i]<-as.Date(mean(contact$date_stool1[which(contact$epid_afp_match==AFP$epid[i])])) -as.Date(AFP$date_stool1[i])
  
}

table(AFP$delay_st1_st1C)
summary(AFP$delay_st1_st1C)

saveRDS(AFP,"data/generated/cleaned_afp_Nigeria_2016-2023.rds")
saveRDS(contact,"data/generated/cleaned_contact_Nigeria_2016-2023.rds")

