# AFP contact data importance
# data download and cleaning for AFP Nigeria after 2016 
# 12/07/2023
# Julia Ledien
# V2

#packages
library(readxl)
library(tidyr)
library(dplyr)
library(ggplot2)
library(lubridate)

#data
AFP<- read_excel("data/AFP_surveillance_index/from polis/AFP_Only_Nigeria_1dec2016_30nov2023.xlsx", sheet = 1) 

##AFP
colnames(AFP)

###check EPID is a unique key
length(unique(AFP$EPID))-nrow(AFP) #good

###keep only AFP cases
table(AFP$Classification)
non_AFP<- AFP %>%
  filter(Classification %in% c("Not an AFP", "Not Applicable"))%>%
  select(EPID, Classification, `Date Onset`, `Stool 1 Collection Date`, `Surveillance Type`) 

#AFP<- AFP %>%
 # filter(!Classification %in% c("Not an AFP", "Not Applicable"))
 table(AFP$Classification) 
 table(AFP$`Virus Type(s)`)

 ###select variables of interest
polis_names<- colnames(AFP)[c(1:9, 13, 16, 20:24, 28:30, 35:46, 84,98, 124:126, 136:138, 167, 33, 34)]
easy_names<-c("epid",
              "polis_id", 
              "ad_notif", 
              "name_adm0", 
              "name_adm1", 
              "name_adm2",
              "guid_adm0", 
              "guid_adm1",
              "guid_adm2",
              "viruses",
              "classif",
              "date_onset",
              "date_stool1",
              "surv_type",
              "age",
              "vaccin_doses",
              "date_stool2",
              "stool_adeq",
              "stool_adeq_condi",
              "sex",
              "date_notif_hq",
              "date_specimen",
              "date_case",
              "date_notif_who", 
              "date_invest",
              "condi_stool1",
              "condi_stool2",
              "date_stool_sent_lab", 
              "date_stool_sent_iclab", 
              "hosp", 
              "date_hosp",
              "OVP_doses_all",
              "comment_event",
              "shapeid_adm0", 
              "shapeid_adm1",
              "shapeid_adm2",
              "pons_epid",
              "pons_epid_formatted",
              "polis_epid",
              "comment_lab", 
              "coord_X", 
              "coord_Y")

recode_var_names<- data.frame(polis_names= polis_names, easy_names=easy_names)

AFP<- AFP %>%
  select (c(polis_names))

colnames(AFP)<- easy_names

###data description
####epid
######### Need to remove the contact data from the AFP ###########################
##error notice: NIE-KDS-TRK-21--21

contact_epid<-unique(c(grep("[CHN]+[0123456789]", AFP$epid), grep("[0123456789]+[CHN]", AFP$epid)))
AFP$epid[contact_epid] #n=6

AFP_CC<-  AFP %>%
  filter(epid %in% AFP$epid[contact_epid])

env_epid<- grep("ENV", AFP$epid)
epid_ENV<-AFP$epid[env_epid]


CC<- grep("[0123456789]+CC", AFP_CC$epid)
N<- unique(c(grep("[N]+[C]+[0123456789]", AFP_CC$epid),grep("[0123456789]+[N]", AFP_CC$epid)))
HC<-  unique(c(grep("[H]+[C]+[0123456789]", AFP_CC$epid),grep("[0123456789]+[H]+[C]", AFP_CC$epid)))

AFP_contacts<- AFP_CC %>%
  filter(!epid %in% c(AFP_CC$epid[HC], AFP_CC$epid[N], AFP_CC$epid[CC], epid_ENV))
 

####surv_type
table(AFP$surv_type) 
#AFP<- AFP %>%
# filter(surv_type=="AFP")

contact_surv<- AFP$epid[which(AFP$surv_type%in% c("Contact", "Healthy"))] 

remove_epid<- unique(c(AFP$epid[contact_epid],AFP$epid[env_epid], contact_surv))

AFP <- AFP %>%
  filter(!epid %in% remove_epid)

saveRDS(AFP_contacts,"data/generated/contacts_from_AFP.rds")
table(AFP_contacts$classif)
table(AFP$classif)


####date_onset
class(AFP$date_onset) 
summary(AFP$date_onset)
length(AFP$date_onset[which(is.na(AFP$date_onset)==T)]) #0 missing values
length(AFP$date_onset[which(is.na(AFP$date_onset)==T & AFP$classif=="Pending")]) #0 missing values for the onset have pending lab results (classif)

   ############# Are "pending" cases new cases or lost in the system? ################

  
pending<- AFP %>%
  filter(classif=="Pending")%>%
  mutate(onset=ifelse(as.Date(date_onset)< as.Date("2023-05-30"), "onset>6months", "onset_in_last_6months"))
table(pending$onset) 

lost<- pending %>%
  filter(onset=="onset>6months" | is.na(onset)==T)
summary(lost$date_stool1)
length(lost$date_stool1[which(is.na(lost$date_stool1)==T )]) #2/48 have no stool 2
length(lost$date_stool2[which(is.na(lost$date_stool2)==T )]) #5/48 have no stool 2
table(lost$stool_adeq)

######## the two APF cases with adequate stool but pending since years need to be recoded:

potential_lost_contacts<- lost%>%
  filter(is.na(date_onset)==T & is.na(age)==T) # no observation



 
#### extract cases with stool collection before onset
date_error<- AFP %>%
  filter(as.Date(date_stool1)< as.Date(date_onset)) %>% # n=2
  select(epid, date_onset, date_stool1, date_stool2, stool_adeq, date_specimen, date_notif_who, date_stool_sent_lab, date_notif_hq, date_invest, date_stool_sent_iclab)

AFP$date_onset[which(AFP$epid=="NIE-YBS-FKA-20-010")]<-as.Date("2020-12-06")
AFP$date_stool1[which(AFP$epid=="NIE-KNS-MDB-17-004")]<-as.Date("2017-02-15")

  ### if the error is not clearly visible, recode as NAs
#AFP$date_onset[which(AFP$epid %in% date_error$epid)]<- NA

#### extract cases with stool collection 2 before stool collection 1
date_error_st<- AFP %>% #n=0
  filter(as.Date(date_stool2)< as.Date(date_stool1)) %>%
  select(epid, date_onset, date_stool1, date_stool2, stool_adeq, date_specimen, date_notif_who, date_stool_sent_lab, date_notif_hq, date_invest, date_stool_sent_iclab)
  ### if the error is not clearly visible, recode as NAs

#### extract AFP cases with stool1 collected more than 6 months after onset
date_error_6months<- AFP %>% #n=2
  filter(as.Date(date_stool1)> as.Date(date_onset %m+% months(6)) |
           as.Date(date_stool2)> as.Date(date_onset %m+% months(6))) #n=2

#AFP$date_onset[which(AFP$epid %in% date_error_6months$epid)]<- NA


saveRDS(AFP,"data/generated/01_AFP_Nigeria_2016-2023.rds")
