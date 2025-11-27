# AFP contact data importance
# data download and cleaning for nOPV2 activities Nigeria after 2016 
# 17/07/2023
# Julia Ledien
# V1

#packages
library(readxl)
library(tidyr)
library(dplyr)
library(ggplot2)
library(lubridate)


#data
nOPV_activities<- read_excel("data/nOPV_activities/Activity_Data_With_All_Sub-Activities_12-07-2023_12-11-15.xlsx", sheet = 1)

#data cleaning
##nOPV_activities
colnames(nOPV_activities)
table(nOPV_activities$Country)
table(nOPV_activities$`Activity Type`)
table(nOPV_activities$`Vaccine Type`)
table(nOPV_activities$Phase)

###select variables of interest
nopv_polis_names<- colnames(nOPV_activities)[c(1:4,7:9,13:19)]
nopv_easy_names<-c("sia_code",
                   "sia_sub_act_code",
                   "adm0",
                   "adm0_iso3",
                   "act_type",
                   "date_start_act",
                   "date_end_act",
                   "date_start_sub_act",
                   "date_end_sub_act",
                   "age_gp",
                   "vacc",
                   "adm1",
                   "adm2",
                   "status")

nOPV_activities<- nOPV_activities %>%
  select (c(nopv_polis_names))

colnames(nOPV_activities)<- nopv_easy_names

### select activities in Nigeria
nOPV_activities <- nOPV_activities%>%
  filter(adm0=="NIGERIA")

### check date errors
nopv_date_errors<- nOPV_activities %>%
  filter(date_end_act<date_start_act | 
           date_end_sub_act<date_start_sub_act|
           date_start_sub_act<date_start_act) #no error

### cleaning admin names
length(nOPV_activities$sia_code[which(is.na(nOPV_activities$adm0)==T)])
length(nOPV_activities$sia_code[which(is.na(nOPV_activities$adm1)==T)])
length(nOPV_activities$sia_code[which(is.na(nOPV_activities$adm2)==T)])
    ### no missing data on location

### Keep only the sub-activities that have been done already
table(nOPV_activities$status)
nOPV_activities <- nOPV_activities %>%
  filter(status== "Done")

