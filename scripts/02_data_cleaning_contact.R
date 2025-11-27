# AFP contact data importance
# data download and cleaning for AFP contacts in  Nigeria after 2016 
# 12/12/2023
# Julia Ledien
# V2 data source changed

#packages
library(readxl)
library(tidyr)
library(dplyr)
library(ggplot2)
library(lubridate)
source("scripts/01_data_cleaning_AFP_concordance.R")
source("scripts/fun_find_index_AFP_v2.R")

#data
contact<-read.table("data/contact_data/from_Tesfaye/Contact DB_Nigeria/NIG_Contact_DB_2017_23.txt", sep=",", header=T) #n=51,303

###select variables of interest
contact_Tes_names<- colnames(contact)[c(1,4,8, 9,10,11,21, 23, 27, 30, 33, 32, 34, 35, 38, 37, 40, 41,
                                        50, 51, 52, 53, 54, 55, 56, 57, 94, 95, 113)]
contact_easy_names<-c("nucleotide_diff_Sabin2",
                      "nucleotide_diff_VDPV2",
                    "sabin1",
                    "date_sent_for_seq",
                    "date_rcvd_for_seq",
                    "date_seq_result",
                    "date_sent_for_ITD",
                   "stool_cond",
                   "epid",
                   "date_onset_contact",
                   "name_adm1",
                   "name_adm2",
                   "sp_nb",
                   "date_stool1",
                   "date_stool_lab_received",
                   "date_last_OPV",
                   "date_stool_sent",
                   "final_cell_result",
                   "w1",
                   "w2",
                   "w3",
                   "v1",
                   "v2",
                   "surv_type", 
                   "sent_for_sequencing",
                   "v3", 
                   "sabin2", 
                   "sabin3", 
                   "total_OPV_doses")

contact<- contact %>%
  select (c(contact_Tes_names))

colnames(contact)<- contact_easy_names

################################################################################
### remove duplicates
################################################################################
# 1. check the number of specimen
table (contact$sp_nb)

c2sp<- contact %>%
  filter(sp_nb==2) #n=41

contact_2sp<- contact %>%
  filter(epid %in% c2sp$epid) #n=41 so there is only 1 specimen for each contact

# 2. remove the duplicates
nrow(contact) #n=51,303
contact<- contact %>%
  distinct(epid, .keep_all = TRUE)
nrow(contact) #n=51,100


###############################################################################
### check the EPID
################################################################################

#  contacts linked to environmental index
env_epid_contact<- grep("ENV", contact$epid) ## 0

#  CC cases
polis2_CC<- grep("[0123456789]+CC", contact$epid) 
contact_CC<- contact %>%
  filter(epid %in% epid[polis2_CC]) # n=3 (2 typing mistakes + 1 that is probably a wrong spelling because there is only one contact associated with a AFP with inadequate stools)
contact$epid[which(contact$epid=="NIE-ABS-KWU-21-002CC3")]<-"NIE-ABS-KWU-21-002C3"
contact$epid[which(contact$epid=="NIE-ABS-KWU-21-002CC2")]<-"NIE-ABS-KWU-21-002C2"
contact$epid[which(contact$epid=="NIE-BOS-MGM-23-005CC")]<-"NIE-BOS-MGM-23-005C1"

# look at NC cases
polis2_N<- unique(c(grep("[0123456789]+[N]",  contact$epid),
                    grep("[N]+[0123456789]",  contact$epid),
                    grep("[N]+[C]+[0123456789]",  contact$epid)))
epid_N_contact<-contact$epid[polis2_N] 
contact_N<- contact %>%
  filter(epid %in% epid_N_contact)# n=6 (3 are NC contacts of a same AFP,probably misspelling, and 3 are the same misspelled epid)
contact$epid[which(contact$epid=="NIE-TRS-KLD-18-006NC1")]<-"NIE-TRS-KLD-18-006C1"
contact$epid[which(contact$epid=="NIE-TRS-KLD-18-006NC2")]<-"NIE-TRS-KLD-18-006C2"
contact$epid[which(contact$epid=="NIE-TRS-KLD-18-006NC3")]<-"NIE-TRS-KLD-18-006C3"
contact$epid[which(contact$epid=="NIE-ZAS-KRN21-011C1")]<-"NIE-ZAS-KRN-21-011C1"
contact$epid[which(contact$epid=="NIE-ZAS-KRN21-011C2")]<-"NIE-ZAS-KRN-21-011C2"
contact$epid[which(contact$epid=="NIE-ZAS-KRN21-011C3")]<-"NIE-ZAS-KRN-21-011C3"


# look at HC cases
polis2_HC<- unique(c(grep("[H]+[C]+[0123456789]", contact$epid),
                     grep("[0123456789]+[H]+[C]", contact$epid)))
epid_HC_contact<-contact$epid[polis2_HC]

contact_HC<- contact %>%
  filter(epid %in% epid[polis2_HC]) # n=29


################################################################################
# variable to know if the contact has been tested
################################################################################
table (contact$sabin1)
table (contact$sabin2)
table (contact$sabin3)
table (contact$w1)
table (contact$w2)
table (contact$w3)
table (contact$v1)
table (contact$v2)
table (contact$v3)

# create a variable that summurise positive cell culture results:
contact$temp_cell<- paste(contact$sabin1, contact$sabin2, contact$sabin3, contact$v1, contact$v2, contact$v3, sep="+")
table(contact$temp_cell)
table(contact$final_cell_result)

contact$cell_culture_results<- NA
contact$cell_culture_results[which(contact$final_cell_result== "")]<- "Not_tested"
contact$cell_culture_results[which(contact$final_cell_result== "2-Negative")]<- "Neg"
contact$cell_culture_results[which(contact$final_cell_result== "3-NPENT")]<- "NPENT"
contact$cell_culture_results[which(contact$final_cell_result== "4-Suspected Poliovirus + NPENT")]<- "NPENT+polio"

contact$cell_culture_results[which(contact$final_cell_result== "1-Suspected Poliovirus" & contact$sabin2== "1-Yes")]<-"V2"
contact$cell_culture_results[which(contact$final_cell_result== "1-Suspected Poliovirus" & contact$sabin3== "1-Yes")]<-"V3"
contact$cell_culture_results[which(contact$final_cell_result== "1-Suspected Poliovirus" & contact$v1== "1-Yes")]<-"V1"
contact$cell_culture_results[which(contact$final_cell_result== "1-Suspected Poliovirus" & contact$v3== "1-Yes")]<-"V3"
contact$cell_culture_results[which(contact$final_cell_result== "1-Suspected Poliovirus" & contact$v2 %in% c("1-Yes", "3-PV2", "4-nOPV2"))]<-"V2"

contact$cell_culture_results[which(contact$final_cell_result== "1-Suspected Poliovirus" & contact$temp_cell== "+++1-Yes+2-No+1-Yes")]<-"V1+V3"
contact$cell_culture_results[which(contact$final_cell_result== "1-Suspected Poliovirus" & contact$temp_cell== "+++2-No+3-PV2+1-Yes")]<-"V2+V3"
contact$cell_culture_results[which(contact$final_cell_result== "1-Suspected Poliovirus" & contact$temp_cell== "++1-Yes+2-No+2-No+1-Yes")]<-"V3"
contact$cell_culture_results[which(contact$final_cell_result== "1-Suspected Poliovirus" & contact$temp_cell== "+1-Yes++2-No+1-Yes+2-No")]<-"V2"
contact$cell_culture_results[which(contact$final_cell_result== "1-Suspected Poliovirus" & contact$temp_cell== "+1-Yes++2-No+3-PV2+2-No")]<-"V2"
contact$cell_culture_results[which(contact$final_cell_result== "1-Suspected Poliovirus" & contact$temp_cell== "+1-Yes++2-No+4-nOPV2+2-No")]<-"V2"
contact$cell_culture_results[which(contact$final_cell_result== "1-Suspected Poliovirus" & contact$temp_cell== "2-No+1-Yes+2-No+1-Yes+3-PV2+1-Yes")]<-"V1+V2+V3"
contact$cell_culture_results[which(contact$final_cell_result== "1-Suspected Poliovirus" & contact$temp_cell== "2-No+1-Yes+2-No+2-No+3-PV2+1-Yes")]<-"V2+V3"
contact$cell_culture_results[which(contact$final_cell_result== "1-Suspected Poliovirus" & contact$temp_cell== "2-No+1-Yes+2-No+2-No+3-PV2+2-No")]<-"V2"
contact$cell_culture_results[which(contact$final_cell_result== "1-Suspected Poliovirus" & contact$temp_cell== "2-No+1-Yes+2-No+2-No+4-nOPV2+2-No")]<-"V2"
contact$cell_culture_results[which(contact$final_cell_result== "1-Suspected Poliovirus" & contact$temp_cell== "2-No+2-No+2-No+1-Yes+3-PV2+1-Yes")]<-"V1+V2+V3"
contact$cell_culture_results[which(contact$final_cell_result== "1-Suspected Poliovirus" & contact$temp_cell== "2-No+2-No+2-No+2-No+3-PV2+1-Yes")]<-"V2+V3"

table(contact$cell_culture_results)
length(contact$epid[which(is.na(contact$cell_culture_results)==T)])
temp<- contact %>% filter(is.na(cell_culture_results)==T)
contact$cell_culture_results[which(is.na(contact$cell_culture_results)==T)]<- "Neg"

################################################################################
# recode the results of the cell-culture tests
################################################################################

contact$test_results<- "Neg"
contact$test_results[which(contact$sabin2== "1-Yes")]<-"Pos"
contact$test_results[which(contact$sabin3== "1-Yes")]<-"Pos"
contact$test_results[which(contact$v1== "1-Yes")]<-"Pos"
contact$test_results[which(contact$v3== "1-Yes")]<-"Pos"
contact$test_results[which(contact$v2 %in% c("1-Yes", "3-PV2", "4-nOPV2"))]<-"Pos"

table(contact$test_results) # 2,225 positive contacts



#########################
## Results of the test based on Tesfaye data

tes<-  read_excel("data/AFP_surveillance_index/from Tesfaye/Updated_cVDPV2 List_12082023.xlsx")
contact$seq_result<- ifelse(contact$epid %in% tes$EPIDNUM, "Pos", "Neg")
table( contact$seq_result)


################################################################################
# find index in the AFP dataset
################################################################################
contact$epid_afp_match<- find_index_AFP(contact$epid, AFP$epid)
 length(contact$epid[which(contact$epid_afp_match=="")])
### there are 166 contacts that are not found in the AFP dataset
 

 unmatched_contact<- contact %>%
   filter( epid_afp_match=="" )
 unmatched_contact$epid 
    ## most of them are from 2023 
    ## correct the formatting errors:
 
 contact$epid[which(contact$epid=="NIE-KBS-BES-21019C1")]<-"NIE-KBS-BES-21-019C1"
 contact$epid[which(contact$epid=="NIE-KDS-KJR-18-0022")]<-"NIE-KDS-KJR-18-002C2"
 contact$epid[which(contact$epid=="NIE-SOS-WMK18-015C1")]<-"NIE-SOS-WMK-18-015C1"
 contact$epid[which(contact$epid=="NIE-SOS-WMK18-015C2")]<-"NIE-SOS-WMK-18-015C2"
 contact$epid[which(contact$epid=="NIE-SOS-WMK18-015C3")]<-"NIE-SOS-WMK-18-015C3"
 contact$epid[which(contact$epid=="NIE-SOS-TBW-18-0101")]<-"NIE-SOS-TBW-18-010C1"
 contact$epid[which(contact$epid=="NIE-ABS-NGK-18-0052")]<-"NIE-ABS-NGK-18-005C2"
 contact$epid[which(contact$epid=="NIE-ABS-NGK-18-0053")]<-"NIE-ABS-NGK-18-005C3"
 contact$epid[which(contact$epid=="NIE-SOS-GRY-18-0103")]<-"NIE-SOS-GRY-18-010C3"
 contact$epid[which(contact$epid=="NIE-BOS-GUB-18-009c2")]<-"NIE-BOS-GUB-18-009C2"
 contact$epid[which(contact$epid=="NIE-KDS-DKA-19-0041")]<-"NIE-KDS-DKA-19-004C1"
 contact$epid[which(contact$epid=="NIE-SOS-WMK-19-0023")]<-"NIE-SOS-WMK-19-002C3"
 contact$epid[which(contact$epid=="NIE-SOS-WMK-19-0082C")]<-"NIE-SOS-WMK-19-008C2"
 contact$epid[which(contact$epid=="NIE-OGS-EDE-19-0082")]<-"NIE-OGS-EDE-19-008C2"
 contact$epid[which(contact$epid=="NIE-ENS-NKW-19-09C1")]<-"NIE-ENS-NKW-19-009C1"
 contact$epid[which(contact$epid=="NIE-ENS-NKW-19-09C2")]<-"NIE-ENS-NKW-19-009C2"
 contact$epid[which(contact$epid=="NIE-SOS-SBN-19-15C2")]<-"NIE-SOS-SBN-19-015C2"
 contact$epid[which(contact$epid=="NIE-ADS-MDG-19-013")]<-"NIE-ADS-MDG-19-013C3"
 contact$epid[which(contact$epid=="NIE-SOS-RBA-2-006C1")]<-"NIE-SOS-RBA-20-006C1"
 contact$epid[which(contact$epid=="NIE-SOS-RBA-2-006C2")]<-"NIE-SOS-RBA-20-006C2"
 contact$epid[which(contact$epid=="NIE-SOS-RBA-2-006C3")]<-"NIE-SOS-RBA-20-006C3"
 contact$epid[which(contact$epid=="NIE-NAS-LFA-20004C3")]<-"NIE-NAS-LFA-20-004C3"
 contact$epid[which(contact$epid=="NIE-SOS-BNJ-20005C2")]<-"NIE-SOS-BNJ-20-005C2"
 contact$epid[which(contact$epid=="NIE-BNS-WNN-20-01C1")]<-"NIE-BNS-WNN-20-001C1"
 contact$epid[which(contact$epid=="NIE-BNS-WNN-20-01C2")]<-"NIE-BNS-WNN-20-001C2"
 contact$epid[which(contact$epid=="NIE-BNS-WNN-20-01C3")]<-"NIE-BNS-WNN-20-001C3"
 contact$epid[which(contact$epid=="NIE-FCT-ABC-20-0012C1")]<-"NIE-FCT-ABC-20-012C1"
 contact$epid[which(contact$epid=="NIE-FCT-ABC-20-0012C2")]<-"NIE-FCT-ABC-20-012C2"
 contact$epid[which(contact$epid=="NIE-FCT-ABC-20-0012C3")]<-"NIE-FCT-ABC-20-012C3"
 contact$epid[which(contact$epid=="NIE-SOS-SKK-20-0062")]<-"NIE-SOS-SKK-20-006C2"
 contact$epid[which(contact$epid=="NIE-KBS-BES-21019C3")]<-"NIE-KBS-BES-21-019C3"
 contact$epid[which(contact$epid=="NIE-NIS-KUT-210913C1")]<-"NIE-NIS-KUT-21-013C1"
 contact$epid[which(contact$epid=="NIE-NIS-KUT-210913C2")]<-"NIE-NIS-KUT-21-013C2"
 contact$epid[which(contact$epid=="NIE-NIS-KUT-210913C3")]<-"NIE-NIS-KUT-21-013C3"
 contact$epid[which(contact$epid=="NIE-SOS-GRY-1-007C1")]<-"NIE-SOS-GRY-21-007C1"
 contact$epid[which(contact$epid=="NIE-SOS-GRY-1-007C2")]<-"NIE-SOS-GRY-21-007C2"
 contact$epid[which(contact$epid=="NIE-SOS-GRY-1-007C3")]<-"NIE-SOS-GRY-21-007C3"
 contact$epid[which(contact$epid=="NIE-KWS-KSB-021C3")]<-"NIE-KWS-KSB-21-021C3"
 contact$epid[which(contact$epid=="NIE-KBS-JEG-12-042C1")]<-"NIE-KBS-JEG-21-042C1"
 contact$epid[which(contact$epid=="NIE-KBS-JEG-12-042C2")]<-"NIE-KBS-JEG-21-042C2"
 contact$epid[which(contact$epid=="NIE-KBS-JEG-12-042C3")]<-"NIE-KBS-JEG-21-042C3"
 contact$epid[which(contact$epid=="NIE-KBS-BES-21019C2")]<-"NIE-KBS-BES-21-019C2"
 contact$epid[which(contact$epid=="NIE-SOS-GRY-22-0013")]<-"NIE-SOS-GRY-22-001C3"
 contact$epid[which(contact$epid=="NIE-KBS-MYM-22-0041")]<-"NIE-KBS-MYM-22-004C1"
 contact$epid[which(contact$epid=="NIE-BYS-SAG-22-0021")]<-"NIE-BYS-SAG-22-002C1"
 contact$epid[which(contact$epid=="NIE-FCT-BWR-22-0061")]<-"NIE-FCT-BWR-22-006C1"
 contact$epid[which(contact$epid=="NIE-FCT-ABJ-22-0053")]<-"NIE-FCT-ABJ-22-005C3"
 contact$epid[which(contact$epid=="NIE-KBS-MHT-22-0072")]<-"NIE-KBS-MHT-22-007C2"
 contact$epid[which(contact$epid=="NIE-ZAS0TMA-22-014C2")]<-"NIE-ZAS-TMA-22-014C2"
 contact$epid[which(contact$epid=="NIE-KBS0BES-22-011C2")]<-"NIE-KBS-BES-22-011C2"
 contact$epid[which(contact$epid=="NIE-KDS-KAF-22-0061")]<-"NIE-KDS-KAF-22-006C1"
 contact$epid[which(contact$epid=="NIE-FCT-BWR-22-0161")]<-"NIE-FCT-BWR-22-016C1"
 contact$epid[which(contact$epid=="NIE-KTS-MSW-22-004")]<-"NIE-KTS-MSW-22-004C1"
 contact$epid[which(contact$epid=="NIE-KTS-CRC-22-003")]<-"NIE-KTS-CRC-22-003C1"
 contact$epid[which(contact$epid=="NIE-BAS-ZAK-22-014")]<-"NIE-BAS-ZAK-22-014C1"
 contact$epid[which(contact$epid=="NIE-ADS-GYL-22-016")]<-"NIE-ADS-GYL-22-016C1"
 contact$epid[which(contact$epid=="NIE-BNS-PKG-20-06C3")]<-"NIE-BNS-PKG-20-006C3"
 contact$epid[which(contact$epid=="NIE-ZAS-GMM-011C1")]<-"NIE-ZAS-GMM-21-011C1"
 contact$epid[which(contact$epid=="NIE-ZAS-GMM-011C2")]<-"NIE-ZAS-GMM-21-011C2"
 contact$epid[which(contact$epid=="NIE-ZAS-GMM-011C3")]<-"NIE-ZAS-GMM-21-011C3"
 contact$epid[which(contact$epid=="NIE-ZAS-GUS-21-21-004C1")]<-"NIE-ZAS-GUS-21-004C1"
 contact$epid[which(contact$epid=="NIE-ZAS-GUS-21-21-004C2")]<-"NIE-ZAS-GUS-21-004C2"
 contact$epid[which(contact$epid=="NIE-ZAS-GUS-21-21-004C3")]<-"NIE-ZAS-GUS-21-004C3"
 contact$epid[which(contact$epid=="NIE-RVS SKN-21-007C2")]<-"NIE-RVS-SKN-21-007C2"
 contact$epid[which(contact$epid=="NIE-ZAS-BKA-21-00C1")]<-"NIE-ZAS-BKA-21-005C1"
 contact$epid[which(contact$epid=="NIE-ZAS-BKA-21-00C2")]<-"NIE-ZAS-BKA-21-005C2"
 contact$epid[which(contact$epid=="NIE-ZAS-BKA-21-00C3")]<-"NIE-ZAS-BKA-21-005C3"
 contact$epid[which(contact$epid=="NIE-KBS-BES-21-29C1")]<-"NIE-KBS-BES-21-029C1"
 contact$epid[which(contact$epid=="NIE-KBS-BES-21-29C2")]<-"NIE-KBS-BES-21-029C2"
 contact$epid[which(contact$epid=="NIE-KBS-BES-21-29C3")]<-"NIE-KBS-BES-21-029C3"
 contact$epid[which(contact$epid=="NIE-FCT BWR-21-013C1")]<-"NIE-FCT-BWR-21-013C1"
 contact$epid[which(contact$epid=="NIE-FCT BWR-21-013C2")]<-"NIE-FCT-BWR-21-013C2"
 contact$epid[which(contact$epid=="NIE-FCT BWR-21-013C3")]<-"NIE-FCT-BWR-21-013C3"
 contact$epid[which(contact$epid=="NIE-KDS-SBG-21-0086C1")]<-"NIE-KDS-SBG-21-008C1"
 contact$epid[which(contact$epid=="NIE-KDS-SBG-21-0086C2")]<-"NIE-KDS-SBG-21-008C2"
 contact$epid[which(contact$epid=="NIE-KDS-SBG-21-0086C3")]<-"NIE-KDS-SBG-21-008C3"
 contact$epid[which(contact$epid=="NIE-OYS SHK-21-014C1")]<-"NIE-OYS-SHK-21-014C1"
 contact$epid[which(contact$epid=="NIE-OYS SHK-21-014C2")]<-"NIE-OYS-SHK-21-014C2"
 contact$epid[which(contact$epid=="NIE-OYS SHK-21-014C3")]<-"NIE-OYS-SHK-21-014C3"
 contact$epid[which(contact$epid=="NIE-KWS-LRN-21-0082")]<-"NIE-KWS-LRN-21-008C2"
 contact$epid[which(contact$epid=="NIE-BOS-SHN-21-005")]<-"NIE-BOS-SHN-21-005C1"
 contact$epid[which(contact$epid=="")]<-""
 
 contact$epid_afp_match<- find_index_AFP(contact$epid, AFP$epid)
 length(contact$epid[which(contact$epid_afp_match=="")])
 
 ### there are 86 contacts that are not found in the AFP dataset
 
 unmatched_contact<- contact %>%
   filter( epid_afp_match=="" )
 unmatched_contact$epid # 86 contact are not matched
 
 
 unmatched_contact$epid_non_AFP<- find_index_AFP(unmatched_contact$epid, non_AFP$EPID)
 length( unmatched_contact$epid_non_AFP[which( !unmatched_contact$epid_non_AFP=="")])# 0
 
 unmatched_contact$epid_CCHN_AFP<- find_index_AFP(unmatched_contact$epid, AFP_CC$epid)
 length( unmatched_contact$epid_CCHN_AFP[which( !unmatched_contact$epid_CCHN_AFP=="")])# 0
 
  table(unmatched_contact$test_results) 
 
  #################################################################################
 ### check the dates
 ################################################################################
 # 1. date of stool collection
 
 contact$date_stool1<- as.Date(contact$date_stool1, format="%m/%d/%Y")
 summary(contact$date_stool1)
 
 #### contacts with stool collected before 2016:
 contact %>% 
   filter(date_stool1<as.Date("2016-01-01"))   ##8 contact with error on the date of stool
 contact$date_stool1[which(contact$epid=="NIE-KBS-SNA-22-001C1")]<-as.Date("2022-01-07")
 contact$date_stool1[which(contact$epid=="NIE-KBS-SNA-22-001C3")]<-as.Date("2022-01-07")
 contact$date_stool1[which(contact$epid=="NIE-SOS-TRT-22-001C2")]<-as.Date("2022-01-07")
 contact$date_stool1[which(contact$epid=="NIE-ZAS-SKF-22-001C3")]<-as.Date("2022-02-01")
 contact$date_stool1[which(contact$epid=="NIE-KBS-SNA-22-001C1")]<-as.Date("2022-01-07")
 contact$date_stool1[which(contact$epid=="NIE-KBS-SNA-22-001C3")]<-as.Date("2022-01-07")
 contact$date_stool1[which(contact$epid=="NIE-SOS-TRT-22-001C2")]<-as.Date("2022-01-07")
 contact$date_stool1[which(contact$epid=="NIE-ZAS-SKF-22-001C3")]<-as.Date("2022-02-01")
 
 # 2. date of stool sent to lab
 contact$date_stool_sent<- as.Date(contact$date_stool_sent, format="%m/%d/%Y")
 summary(contact$date_stool_sent)
 
 #### contact with a date of stool sent to the lab before stool collection
 contact %>% filter(date_stool_sent< date_stool1) ## 4 errors
 contact$date_stool1[which(contact$epid=="NIE-PLS-QAP-22-008C2")]<-as.Date("2022-04-09")
 contact$date_stool_sent[which(contact$epid=="NIE-KNS-ABS-22-015C2")]<-as.Date("2022-10-25")
 contact$date_stool_sent[which(contact$epid=="NIE-KNS-ABS-22-015C3")]<-as.Date("2022-10-25")
 contact$date_stool_sent[which(contact$epid=="NIE-KNS-ABS-22-015C1")]<-as.Date("2022-10-25")
 
 #### contacts with stool send more than 20 days after stool collection
 contact %>%
   filter (date_stool_sent>  as.Date(date_stool1 %m+% days(20)) )#n=209
 
  # 3. date of stool received by the lab
 contact$date_stool_lab_received <- as.Date(contact$date_stool_lab_received , format="%m/%d/%Y")
 summary(contact$date_stool_lab_received )
 
 #### contact that have lab recieved date before sending the sample
 contact %>%
   filter(date_stool_lab_received < date_stool_sent) # n=0
 
 #### samples that need more than 5 days to travel
 contact %>%
   filter (date_stool_lab_received>  as.Date(date_stool_sent %m+% days(5)) )#n=860
 
 #### check cases of long delays
 delay_before_sending<- contact %>%
   filter(date_stool_sent-date_stool1 > 20) %>%
   mutate(delay=date_stool_sent-date_stool1 ) %>%
   arrange(-delay) #n=209
 
 
 d300<- delay_before_sending$epid[which(delay_before_sending$delay>300)] #n=2
 
 for (i in 1:length(d300)){
   old<- contact$date_stool1 [which(contact$epid==d300[i])]
   new<- as.Date(old %m+% months(12))
   sent<- contact$date_stool_sent [which(contact$epid==d300[i])]
   if (sent-new >=0 & sent-new <15){
     contact$date_stool1 [which(contact$epid==d300[i])]<- new
   }
 }
 
 
 delay_before_sending<- contact %>%
   filter(date_stool_sent-date_stool1 > 20) %>%
   mutate(delay=date_stool_sent-date_stool1 ) %>%
   arrange(-delay) #n= 202
 
 contact$date_stool1[which(contact$epid=="NIE-ZAS-TSF-22-006C2")]<-as.Date("2022-04-24")
 
 d30<- delay_before_sending$epid
 
 for (i in 1:length(d30)){
   old<- contact$date_stool1 [which(contact$epid==d30[i])]
   sent<- contact$date_stool_sent [which(contact$epid==d30[i])]
   lab<- contact$date_stool_lab_received [which(contact$epid==d30[i])]
   
   if (lab-sent<10){
     
     mm<- month(sent)
     mo<- ifelse(mm<10, paste0("0",mm), mm)
     dt<- day(old)
     do<- ifelse(dt<10. ,paste0("0",dt), dt)
     yo<- year(old)
     
     impossible_date<- c("02-29", "02-30", "02-31", "04-31", "06-31", "09-31", "11-31")
     
     if (!paste(mo,do, sep="-") %in% impossible_date){
       new<-as.Date(paste(yo,mo,do, sep="-"))
       
       if (sent-new >=0 & sent-new <15){
         contact$date_stool1 [which(contact$epid==d30[i])]<- new
       }}}}
 
 delay_before_sending<- contact %>%
   filter(date_stool_sent-date_stool1 > 20) %>%
   mutate(delay=date_stool_sent-date_stool1 ) %>%
   arrange(-delay) #n= 100
 
 # 4. date of onset of the index AFP
 contact$date_onset_AFP<- NA
 for (i in 1:nrow(contact)){
   if(is.na(contact$epid_afp_match[i])==F){
     onset<-as.Date(AFP$date_onset[which(AFP$epid== contact$epid_afp_match[i])]
                    , format="%Y-%m-%d")
     if(length(onset)>0){
       contact$date_onset_AFP[i]<- onset
     }
   }
 }
 contact$date_onset_AFP<- as.Date(contact$date_onset_AFP)
 summary(contact$date_onset_AFP )
 
 ### samples collected before the onset of the index AFP
 onset_mi<-contact %>%
   filter (date_stool1<  date_onset_AFP ) #n=178
 
 ### manual date corrections of the dates

 contact$date_stool1[which(contact$epid=="NIE-ZAS-TSF-22-006C2")]<-as.Date("2022-05-08")
 contact$date_stool1[which(contact$epid=="NIE-JIS-AUY-23-028C3")]<-as.Date("2023-09-29")
 contact$date_stool1[which(contact$epid=="NIE-ADS-MDG-23-011C3")]<-as.Date("2023-10-26")
 contact$date_stool1[which(contact$epid=="NIE-KTS-MDW-23-013C3")]<-as.Date("2023-10-30")
 contact$date_stool1[which(contact$epid=="NIE-ADS-MDG-23-012C2")]<-as.Date("2023-11-06")
 contact$date_stool1[which(contact$epid=="NIE-PLS-BUU-22-002C3")]<-as.Date("2022-01-25")
 contact$date_stool1[which(contact$epid=="NIE-BAS-DBM-22-002C2")]<-as.Date("2022-01-13")
 contact$date_stool1[which(contact$epid=="NIE-BAS-DBM-22-002C3")]<-as.Date("2022-01-13")
 contact$date_stool1[which(contact$epid=="NIE-ZAS-TSF-22-006C2")]<-as.Date("2022-05-08")
 contact$date_stool1[which(contact$epid=="NIE-LAS-LSD-22-007C1")]<-as.Date("2022-06-07")
 contact$date_stool1[which(contact$epid=="NIE-LAS-LSD-22-007C2")]<-as.Date("2022-06-07")
 contact$date_stool1[which(contact$epid=="NIE-LAS-LSD-22-007C3")]<-as.Date("2022-06-07")
 contact$date_stool1[which(contact$epid=="NIE-ANS-GDD-18-005C1")]<-as.Date("2018-08-02")
 contact$date_stool1[which(contact$epid=="NIE-SOS-WMK-18-016C3")]<-as.Date("2018-11-21")
 contact$date_stool1[which(contact$epid=="NIE-ADS-DSA-18-006C1")]<-as.Date("2018-09-22")
 contact$date_stool1[which(contact$epid=="NIE-BOS-MGM-19-025C1")]<-as.Date("2019-06-19")
 contact$date_stool1[which(contact$epid=="NIE-SOS-BNJ-19-005C1")]<-as.Date("2019-09-12")
 contact$date_stool1[which(contact$epid=="NIE-YBS-GJB-19-010C1")]<-as.Date("2019-04-22")
 contact$date_stool1[which(contact$epid=="NIE-YBS-GJB-19-016C1")]<-as.Date("2019-08-14")
 contact$date_stool1[which(contact$epid=="NIE-YBS-FKA-18-009C2")]<-as.Date("2018-10-08")
 contact$date_stool1[which(contact$epid=="NIE-SOS-SAA-20-004C1")]<-as.Date("2020-08-06")
 contact$date_stool1[which(contact$epid=="NIE-SOS-SAA-20-005C3")]<-as.Date("2020-11-02")
 contact$date_stool1[which(contact$epid=="NIE-YBS-NGU-20-001C3")]<-as.Date("2020-03-06")
 contact$date_stool1[which(contact$epid=="NIE-ZAS-TSF-22-006C2")]<-as.Date("2022-04-24")
 contact$date_stool1[which(contact$epid=="NIE-PLS-JJN-21-021C3")]<-as.Date("2022-01-17")
 contact$date_stool1[which(contact$epid=="NIE-ADS-DSA-21-007C2")]<-as.Date("2021-10-04")
 contact$date_stool1[which(contact$epid=="NIE-ADS-GMB-23-004C2")]<-as.Date("2023-05-19")
 contact$date_stool1[which(contact$epid=="NIE-ADS-GYL-20-010C3")]<-as.Date("2020-12-30")
 contact$date_stool1[which(contact$epid=="NIE-EKS-DEA-21-006C3")]<-as.Date("2022-01-10")
 contact$date_stool1[which(contact$epid=="NIE-BAS-TSG-22-012C3")]<-as.Date("2022-05-29")
 contact$date_stool1[which(contact$epid=="NIE-JIS-GGW-21-016C2")]<-as.Date("2021-07-06")
 contact$date_stool1[which(contact$epid=="NIE-JIS-GGW-21-016C3")]<-as.Date("2021-07-06")
 contact$date_stool1[which(contact$epid=="NIE-ZAS-ZRM-22-002C1")]<-as.Date("2022-04-02")
 contact$date_stool1[which(contact$epid=="NIE-ZAS-SKF-22-006C2")]<-as.Date("2022-05-30")
 contact$date_stool1[which(contact$epid=="NIE-ZAS-GUS-22-005C2")]<-as.Date("2022-03-24")
 contact$date_stool1[which(contact$epid=="NIE-YBS-YUN-22-010C2")]<-as.Date("2022-07-04")
 contact$date_stool1[which(contact$epid=="NIE-YBS-YUN-22-010C1")]<-as.Date("2022-07-04")
 contact$date_stool1[which(contact$epid=="NIE-TRS-GAS-22-018C1")]<-as.Date("2022-09-07")
 contact$date_stool1[which(contact$epid=="NIE-SOS-WMK-22-009C1")]<-as.Date("2022-08-27")
 contact$date_stool1[which(contact$epid=="NIE-SOS-WMK-21-005C1")]<-as.Date("2021-10-03")
 contact$date_stool1[which(contact$epid=="NIE-SOS-SBN-21-013C3")]<-as.Date("2021-12-26")
 contact$date_stool1[which(contact$epid=="NIE-SOS-RBA-21-006C1")]<-as.Date("2021-11-07")
 contact$date_stool1[which(contact$epid=="NIE-SOS-BLE-21-004C3")]<-as.Date("2021-11-01")
 contact$date_stool1[which(contact$epid=="NIE-RVS-SKN-21-010C1")]<-as.Date("2021-11-04")
 contact$date_stool1[which(contact$epid=="NIE-RVS-BRR-21-007C2")]<-as.Date("2021-09-11")
 contact$date_stool1[which(contact$epid=="NIE-RVS-KPR-22-004C3")]<-as.Date("2022-05-31")
 contact$date_stool1[which(contact$epid=="NIE-RVS-BGM-22-006C1")]<-as.Date("2022-05-01")
 contact$date_stool1[which(contact$epid=="NIE-PLS-BUU-22-010C3")]<-as.Date("2022-06-02")
 contact$date_stool1[which(contact$epid=="NIE-PLS-BKK-22-006C3")]<-as.Date("2022-04-03")
 contact$date_stool1[which(contact$epid=="NIE-PLS-BKK-22-006C1")]<-as.Date("2022-04-03")
 contact$date_stool1[which(contact$epid=="NIE-NIS-NAS-22-008C3")]<-as.Date("2022-05-22")
 contact$date_stool1[which(contact$epid=="NIE-BAS-DRZ-22-019C3")]<-as.Date("2022-05-26")
 contact$date_stool1[which(contact$epid=="NIE-BOS-BAM-22-017C1")]<-as.Date("2022-08-02")
 contact$date_stool1[which(contact$epid=="NIE-BOS-BAM-22-019C1")]<-as.Date("2022-08-16")#
 contact$date_stool1[which(contact$epid=="NIE-BOS-DAM-22-013C3")]<-as.Date("2022-06-04")#
 contact$date_stool1[which(contact$epid=="NIE-BOS-DAM-22-018C3")]<-as.Date("2022-09-25")#
 contact$date_stool1[which(contact$epid=="NIE-BOS-GBL-22-011C1")]<-as.Date("2022-08-07")#
 contact$date_stool1[which(contact$epid=="NIE-DTS-ASB-21-003C1")]<-as.Date("2021-04-18")#
 contact$date_stool1[which(contact$epid=="NIE-DTS-ASB-21-003C2")]<-as.Date("2021-04-18")#
 contact$date_stool1[which(contact$epid=="NIE-DTS-ALA-21-001C2")]<-as.Date("2021-02-03")#
 contact$date_stool1[which(contact$epid=="NIE-GMS-BLG-21-016C2")]<-as.Date("2021-10-27")#
 contact$date_stool1[which(contact$epid=="NIE-GMS-BLG-21-016C1")]<-as.Date("2021-10-26")#
 contact$date_stool1[which(contact$epid=="NIE-GMS-BLG-21-016C3")]<-as.Date("2021-10-26")#
 contact$date_stool1[which(contact$epid=="NIE-GMS-BLR-22-016C3")]<-as.Date("2022-06-22")#
 contact$date_stool1[which(contact$epid=="NIE-GMS-FKY-22-021C2")]<-as.Date("2022-05-27")#
 contact$date_stool1[which(contact$epid=="NIE-GMS-FKY-22-021C1")]<-as.Date("2022-05-28")#
 contact$date_stool1[which(contact$epid=="NIE-GMS-FKY-22-021C3")]<-as.Date("2022-05-28")#
 contact$date_stool1[which(contact$epid=="NIE-GMS-NFD-22-010C3")]<-as.Date("2022-04-26")#
 contact$date_stool1[which(contact$epid=="NIE-JIS-AUY-22-018C1")]<-as.Date("2022-08-26")##
 contact$date_stool1[which(contact$epid=="NIE-JIS-AUY-22-018C3")]<-as.Date("2022-08-26")##
 contact$date_stool1[which(contact$epid=="NIE-JIS-AUY-22-018C2")]<-as.Date("2022-08-27")##
 contact$date_stool1[which(contact$epid=="NIE-JIS-AUY-23-005C3")]<-as.Date("2023-03-02")#
 contact$date_stool1[which(contact$epid=="NIE-JIS-AUY-23-006C3")]<-as.Date("2023-03-06")#
 contact$date_stool1[which(contact$epid=="NIE-JIS-BKD-22-007C1")]<-as.Date("2022-02-04")#
 contact$date_stool1[which(contact$epid=="NIE-JIS-BUJ-23-005C3")]<-as.Date("2023-03-05")#
 contact$date_stool1[which(contact$epid=="NIE-JIS-BUJ-23-013C1")]<-as.Date("2023-05-12")#
 contact$date_stool1[which(contact$epid=="NIE-JIS-DUT-22-043C2")]<-as.Date("2022-02-04")#
 contact$date_stool1[which(contact$epid=="NIE-JIS-KGM-21-012C2")]<-as.Date("2021-08-05")#
 contact$date_stool1[which(contact$epid=="NIE-JIS-KGM-21-012C3")]<-as.Date("2021-08-05")#
 contact$date_stool1[which(contact$epid=="NIE-JIS-MGR-23-007C3")]<-as.Date("2023-05-03")#
 contact$date_stool1[which(contact$epid=="NIE-JIS-RNG-21-019C1")]<-as.Date("2021-08-14")#
 contact$date_stool1[which(contact$epid=="NIE-KNS-ABS-21-007C1")]<-as.Date("2021-12-24")#
 contact$date_stool1[which(contact$epid=="NIE-KNS-ABS-21-007C2")]<-as.Date("2021-12-24")#
 contact$date_stool1[which(contact$epid=="NIE-KNS-ABS-21-007C3")]<-as.Date("2021-12-25")#
 contact$date_stool1[which(contact$epid=="NIE-KNS-BGW-21-004C3")]<-as.Date("2021-09-02")#
 contact$date_stool1[which(contact$epid=="NIE-KNS-BGW-22-003C3")]<-as.Date("2022-05-10")#
 contact$date_stool1[which(contact$epid=="NIE-KTS-KAT-23-004C2")]<-as.Date("2023-05-19")#
 contact$date_stool1[which(contact$epid=="NIE-KTS-KKR-21-008C2")]<-as.Date("2021-09-19")#
 contact$date_stool1[which(contact$epid=="NIE-KTS-KKR-21-008C3")]<-as.Date("2021-09-19")#
 contact$date_stool1[which(contact$epid=="NIE-KTS-MAN-22-004C2")]<-as.Date("2022-08-13")#
 contact$date_stool1[which(contact$epid=="NIE-KTS-MTZ-23-004C2")]<-as.Date("2023-06-16")#
 contact$date_stool1[which(contact$epid=="NIE-KBS-KGW-22-019C2")]<-as.Date("2022-05-10")#
 contact$date_stool_sent[which(contact$epid=="NIE-KBS-KGW-22-019C2")]<-as.Date("2022-05-11")#
 contact$date_stool_lab_received[which(contact$epid=="NIE-KBS-KGW-22-019C2")]<-as.Date("2022-05-12")#
 contact$date_stool1[which(contact$epid=="NIE-KBS-ARG-21-033C2")]<-as.Date("2021-11-21")#
 contact$date_stool1[which(contact$epid=="NIE-KBS-ARG-21-033C3")]<-as.Date("2021-11-21")#
 contact$date_stool1[which(contact$epid=="NIE-KBS-BGD-21-039C3")]<-as.Date("2021-10-09")#
 contact$date_stool1[which(contact$epid=="NIE-KBS-BGD-21-046C2")]<-as.Date("2021-11-01")#
 contact$date_stool1[which(contact$epid=="NIE-KBS-MHT-22-003C1")]<-as.Date("2022-02-25")#
 contact$date_stool1[which(contact$epid=="NIE-KBS-SNA-22-015C1")]<-as.Date("2022-05-10")#
 contact$date_stool_sent[which(contact$epid=="NIE-KBS-SNA-22-015C1")]<-as.Date("2022-05-11")#
 contact$date_stool_lab_received[which(contact$epid=="NIE-KBS-SNA-22-015C1")]<-as.Date("2022-05-12")#
 contact$date_stool1[which(contact$epid=="NIE-NIS-LAP-21-001C1")]<-as.Date("2021-07-09")#
 contact$date_stool1[which(contact$epid=="NIE-KWS-BDU-22-007C2")]<-as.Date("2022-07-25")#
 contact$date_stool1[which(contact$epid=="NIE-ADS-TNG-23-005C3")]<-as.Date("2023-06-19")#
 contact$date_stool1[which(contact$epid=="NIE-KNS-KMC-23-004C2")]<-as.Date("2023-05-19")#
 contact$date_stool1[which(contact$epid=="NIE-ADS-TNG-22-004C3")]<-as.Date("2022-09-05")#
 contact$date_stool1[which(contact$epid=="NIE-ADS-TNG-23-005C3")]<-as.Date("2023-06-19")#
 contact$date_stool_sent[which(contact$epid=="NIE-EKS-DEA-21-006C3")]<-as.Date("2022-01-10")#
 contact$date_stool_lab_received[which(contact$epid=="NIE-EKS-DEA-21-006C3")]<-as.Date("2022-01-11")#
  contact$date_stool1[which(contact$epid=="NIE-ZAS-GUS-22-005C2")]<-as.Date("2022-03-20")#
  contact$date_stool_sent[which(contact$epid=="NIE-SOS-WMK-22-009C1")]<-as.Date("2022-08-27")#

  onset_mi<-contact %>%
    filter (date_stool1<  date_onset_AFP ) #n=134
  
 #epid
 contact$epid[which(contact$epid=="NIE-NIS-SUL-21-021-014C1")]<-"NIE-NIS-SUL-21-014C1"
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-21-014C1")]<-"NIE-NIS-SUL-21-014"
 contact$epid[which(contact$epid=="NIE-NIS-SUL-21-021-014C2")]<-"NIE-NIS-SUL-21-014C2"
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-21-014C2")]<-"NIE-NIS-SUL-21-014"
 contact$epid[which(contact$epid=="NIE-NIS-SUL-21-021-014C3")]<-"NIE-NIS-SUL-21-014C3"
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-21-014C3")]<-"NIE-NIS-SUL-21-014"
 contact$epid[which(contact$epid=="NIE-NIS-SUL-21-021-015C1")]<-"NIE-NIS-SUL-21-015C1"
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-21-015C1")]<-"NIE-NIS-SUL-21-015"
 contact$epid[which(contact$epid=="NIE-NIS-SUL-21-021-015C2")]<-"NIE-NIS-SUL-21-015C2"
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-21-015C2")]<-"NIE-NIS-SUL-21-015"
 contact$epid[which(contact$epid=="NIE-NIS-SUL-21-021-015C3")]<-"NIE-NIS-SUL-21-015C3"
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-21-015C3")]<-"NIE-NIS-SUL-21-015"
 contact$epid[which(contact$epid=="NIE-BYS-SPR-21-004C1")]<-"NIE-BYS-SPR-21-003C1"
 contact$epid[which(contact$epid=="NIE-BYS-SPR-21-004C2")]<-"NIE-BYS-SPR-21-003C2"
 contact$epid_afp_match[which(contact$epid=="NIE-BYS-SPR-21-003C2")]<-"NIE-BYS-SPR-21-003"
 contact$epid_afp_match[which(contact$epid=="NIE-BYS-SPR-21-003C1")]<-"NIE-BYS-SPR-21-003"

 contact$epid_afp_match[which(contact$epid=="NIE-KWS-KSB-21-025C1")]<-"NIE-KWS-KSB-21-024"#
 contact$epid_afp_match[which(contact$epid=="NIE-KWS-KSB-21-025C2")]<-"NIE-KWS-KSB-21-024"#
 contact$epid_afp_match[which(contact$epid=="NIE-KWS-KSB-21-025C3")]<-"NIE-KWS-KSB-21-024"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-005C1")]<-"NIE-NIS-SUL-22-003"#
 contact$epid_afp_match[which(contact$epid=="NIE-ANS-GDD-19-002C1")]<-"NIE-ANS-GDD-18-008"#
 contact$epid_afp_match[which(contact$epid=="NIE-ANS-GDD-19-002C2")]<-"NIE-ANS-GDD-18-008"#
 contact$epid_afp_match[which(contact$epid=="NIE-ANS-GDD-19-002C3")]<-"NIE-ANS-GDD-18-008"#
 contact$epid_afp_match[which(contact$epid=="NIE-BNS-GKP-22-001C1")]<-"NIE-BNS-GKP-22-002"#
 contact$epid_afp_match[which(contact$epid=="NIE-BNS-GKP-22-003C3")]<-"NIE-BNS-GKP-22-002"#
 contact$epid_afp_match[which(contact$epid=="NIE-BYS-GBB-21-001C1")]<-"NIE-BYS-GBB-21-009"#
 contact$epid_afp_match[which(contact$epid=="NIE-BYS-GBB-21-001C3")]<-"NIE-BYS-GBB-21-009"#
 contact$epid_afp_match[which(contact$epid=="NIE-BYS-GBB-21-001C2")]<-"NIE-BYS-GBB-21-009"#
 contact$epid_afp_match[which(contact$epid=="NIE-CRS-GEP-21-001C3")]<-"NIE-CRS-GEP-21-003"#
 contact$epid_afp_match[which(contact$epid=="NIE-CRS-GEP-21-001C2")]<-"NIE-CRS-GEP-21-003"#
 contact$epid_afp_match[which(contact$epid=="NIE-CRS-GEP-21-001C1")]<-"NIE-CRS-GEP-21-003"#
 contact$epid_afp_match[which(contact$epid=="NIE-IMS-NGN-18-006C1")]<-"NIE-IMS-NGN-18-005"#
 contact$epid_afp_match[which(contact$epid=="NIE-IMS-NGN-18-006C2")]<-"NIE-IMS-NGN-18-005"#
 contact$epid_afp_match[which(contact$epid=="NIE-IMS-NGN-18-006C3")]<-"NIE-IMS-NGN-18-005"#
 contact$epid_afp_match[which(contact$epid=="NIE-SOS-SKK-18-018C3")]<-"NIE-SOS-SKK-18-011"#
 contact$epid_afp_match[which(contact$epid=="NIE-SOS-SKK-18-018C1")]<-"NIE-SOS-SKK-18-011"#
 contact$epid_afp_match[which(contact$epid=="NIE-SOS-SKK-18-018C2")]<-"NIE-SOS-SKK-18-011"#
 
 contact$epid_afp_match[which(contact$epid=="NIE-EDS-RRU-22-002C2")]<-"NIE-EDS-RRU-22-001"#
 contact$epid_afp_match[which(contact$epid=="NIE-SOS-WRN-21-009C3")]<-"NIE-SOS-WRN-21-007"#
 contact$epid_afp_match[which(contact$epid=="NIE-SOS-WRN-21-009C2")]<-"NIE-SOS-WRN-21-007"#
 contact$epid_afp_match[which(contact$epid=="NIE-SOS-WRN-21-009C1")]<-"NIE-SOS-WRN-21-007"#
 contact$epid_afp_match[which(contact$epid=="NIE-SOS-BDN-22-006C1")]<-"NIE-SOS-BDN-22-005"#
 contact$epid_afp_match[which(contact$epid=="NIE-SOS-BDN-22-006C2")]<-"NIE-SOS-BDN-22-005"#
 contact$epid_afp_match[which(contact$epid=="NIE-SOS-BDN-22-006C3")]<-"NIE-SOS-BDN-22-005"#
 contact$epid_afp_match[which(contact$epid=="NIE-SOS-BDN-22-005C1")]<-"NIE-SOS-BDN-22-004"#
 contact$epid_afp_match[which(contact$epid=="NIE-SOS-BDN-22-005C2")]<-"NIE-SOS-BDN-22-004"#
 contact$epid_afp_match[which(contact$epid=="NIE-SOS-BDN-22-005C3")]<-"NIE-SOS-BDN-22-004"#
 contact$epid_afp_match[which(contact$epid=="NIE-SOS-BDN-22-004C3")]<-"NIE-SOS-BDN-22-003"#
 contact$epid_afp_match[which(contact$epid=="NIE-SOS-BDN-22-004C2")]<-"NIE-SOS-BDN-22-003"#
 contact$epid_afp_match[which(contact$epid=="NIE-SOS-BDN-22-004C1")]<-"NIE-SOS-BDN-22-003"#
 
 
 contact$epid_afp_match[which(contact$epid=="NIE-OYS-YRE-21-001C2")]<-"NIE-OYS-YRE-22-001"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-025C2")]<-"NIE-NIS-SUL-22-023"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-025C1")]<-"NIE-NIS-SUL-22-023"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-024C2")]<-"NIE-NIS-SUL-22-022"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-024C1")]<-"NIE-NIS-SUL-22-022"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-024C3")]<-"NIE-NIS-SUL-22-022"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-023C3")]<-"NIE-NIS-SUL-22-021"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-023C2")]<-"NIE-NIS-SUL-22-021"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-023C1")]<-"NIE-NIS-SUL-22-021"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-022C1")]<-"NIE-NIS-SUL-22-020"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-022C2")]<-"NIE-NIS-SUL-22-020"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-022C3")]<-"NIE-NIS-SUL-22-020"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-021C3")]<-"NIE-NIS-SUL-22-019"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-021C2")]<-"NIE-NIS-SUL-22-019"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-021C1")]<-"NIE-NIS-SUL-22-019"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-021C1")]<-"NIE-NIS-SUL-22-019"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-020C2")]<-"NIE-NIS-SUL-22-018"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-020C1")]<-"NIE-NIS-SUL-22-018"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-020C3")]<-"NIE-NIS-SUL-22-018"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-019C2")]<-"NIE-NIS-SUL-22-017"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-019C1")]<-"NIE-NIS-SUL-22-017"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-019C3")]<-"NIE-NIS-SUL-22-017"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-018C2")]<-"NIE-NIS-SUL-22-016"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-018C3")]<-"NIE-NIS-SUL-22-016"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-018C1")]<-"NIE-NIS-SUL-22-016"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-017C1")]<-"NIE-NIS-SUL-22-015"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-017C2")]<-"NIE-NIS-SUL-22-015"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-017C3")]<-"NIE-NIS-SUL-22-015"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-016C3")]<-"NIE-NIS-SUL-22-014"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-016C2")]<-"NIE-NIS-SUL-22-014"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-016C1")]<-"NIE-NIS-SUL-22-014"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-015C1")]<-"NIE-NIS-SUL-22-013"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-015C2")]<-"NIE-NIS-SUL-22-013"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-015C3")]<-"NIE-NIS-SUL-22-013"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-014C3")]<-"NIE-NIS-SUL-22-012"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-014C2")]<-"NIE-NIS-SUL-22-012"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-014C1")]<-"NIE-NIS-SUL-22-012"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-013C1")]<-"NIE-NIS-SUL-22-011"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-013C2")]<-"NIE-NIS-SUL-22-011"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-013C3")]<-"NIE-NIS-SUL-22-011"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-012C3")]<-"NIE-NIS-SUL-22-010"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-012C2")]<-"NIE-NIS-SUL-22-010"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-012C1")]<-"NIE-NIS-SUL-22-010"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-011C1")]<-"NIE-NIS-SUL-22-009"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-011C2")]<-"NIE-NIS-SUL-22-009"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-011C3")]<-"NIE-NIS-SUL-22-009"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-010C3")]<-"NIE-NIS-SUL-22-008"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-010C2")]<-"NIE-NIS-SUL-22-008"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-010C1")]<-"NIE-NIS-SUL-22-008"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-009C3")]<-"NIE-NIS-SUL-22-007"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-009C2")]<-"NIE-NIS-SUL-22-007"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-009C1")]<-"NIE-NIS-SUL-22-007"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-008C1")]<-"NIE-NIS-SUL-22-006"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-008C2")]<-"NIE-NIS-SUL-22-006"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-008C3")]<-"NIE-NIS-SUL-22-006"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-007C3")]<-"NIE-NIS-SUL-22-005"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-007C2")]<-"NIE-NIS-SUL-22-005"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-007C1")]<-"NIE-NIS-SUL-22-005"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-006C1")]<-"NIE-NIS-SUL-22-004"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-006C2")]<-"NIE-NIS-SUL-22-004"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-006C3")]<-"NIE-NIS-SUL-22-004"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-005C3")]<-"NIE-NIS-SUL-22-003"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-005C2")]<-"NIE-NIS-SUL-22-003"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-004C3")]<-"NIE-NIS-SUL-22-002"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-004C2")]<-"NIE-NIS-SUL-22-002"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-004C1")]<-"NIE-NIS-SUL-22-002"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-003C1")]<-"NIE-NIS-SUL-22-001"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-003C2")]<-"NIE-NIS-SUL-22-001"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-003C3")]<-"NIE-NIS-SUL-22-001"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-002C3")]<-"NIE-NIS-SUL-21-022"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-002C2")]<-"NIE-NIS-SUL-21-022"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-002C1")]<-"NIE-NIS-SUL-21-022"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-001C1")]<-"NIE-NIS-SUL-21-021"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-001C2")]<-"NIE-NIS-SUL-21-021"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-SUL-22-001C3")]<-"NIE-NIS-SUL-21-021"#
 
 contact$epid_afp_match[which(contact$epid=="NIE-EDS-USL-22-001C2")]<-"NIE-EDS-USL-21-003"#
 contact$epid_afp_match[which(contact$epid=="NIE-EDS-USL-22-001C1")]<-"NIE-EDS-USL-21-003"#
 contact$epid_afp_match[which(contact$epid=="NIE-EDS-USL-22-001C3")]<-"NIE-EDS-USL-21-003"#
 contact$epid_afp_match[which(contact$epid=="NIE-EDS-GBZ-21-016C1")]<-"NIE-EDS-GBZ-21-015"#
 contact$epid_afp_match[which(contact$epid=="NIE-EDS-GBZ-21-016C2")]<-"NIE-EDS-GBZ-21-015"#
 contact$epid_afp_match[which(contact$epid=="NIE-LAS-AKD-22-003C3")]<-"NIE-LAS-AKD-22-002"#
 contact$epid_afp_match[which(contact$epid=="NIE-LAS-AKD-22-001C1")]<-"NIE-LAS-AKD-22-002"#
 contact$epid_afp_match[which(contact$epid=="NIE-NAS-NSW-21-003C2")]<-"NIE-NAS-NSW-21-036"#
 contact$epid_afp_match[which(contact$epid=="NIE-NAS-NSW-21-003C1")]<-"NIE-NAS-NSW-21-036"#
 contact$epid_afp_match[which(contact$epid=="NIE-NAS-NSW-21-003C3")]<-"NIE-NAS-NSW-21-036"#
 contact$epid_afp_match[which(contact$epid=="NIE-NAS-NTT-21-026C2")]<-"NIE-NAS-NTT-21-025"#
 contact$epid_afp_match[which(contact$epid=="NIE-NAS-NTT-21-026C1")]<-"NIE-NAS-NTT-21-025"#
 contact$epid_afp_match[which(contact$epid=="NIE-NAS-NTT-21-026C3")]<-"NIE-NAS-NTT-21-025"#
 contact$epid_afp_match[which(contact$epid=="NIE-NAS-NTT-21-025C3")]<-"NIE-NAS-NTT-21-026"#
 contact$epid_afp_match[which(contact$epid=="NIE-NAS-NTT-21-025C2")]<-"NIE-NAS-NTT-21-026"#
 contact$epid_afp_match[which(contact$epid=="NIE-NAS-NTT-21-025C1")]<-"NIE-NAS-NTT-21-026"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-LAP-22-001C2")]<-"NIE-NIS-LAP-21-004"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-LAP-22-001C1")]<-"NIE-NIS-LAP-21-004"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-LAP-22-001C3")]<-"NIE-NIS-LAP-21-004"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-LAP-22-003C1")]<-"NIE-NIS-LAP-22-002"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-LAP-22-003C2")]<-"NIE-NIS-LAP-22-002"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-LAP-22-003C3")]<-"NIE-NIS-LAP-22-002"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-LAP-22-002C3")]<-"NIE-NIS-LAP-22-001"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-LAP-22-002C2")]<-"NIE-NIS-LAP-22-001"#
 contact$epid_afp_match[which(contact$epid=="NIE-NIS-LAP-22-002C1")]<-"NIE-NIS-LAP-22-001"#
 contact$epid_afp_match[which(contact$epid=="NIE-PLS-DNG-21-004C1")]<-"NIE-PLS-DNG-21-020"#
 contact$epid_afp_match[which(contact$epid=="NIE-PLS-DNG-21-004C2")]<-"NIE-PLS-DNG-21-020"#
 contact$epid_afp_match[which(contact$epid=="NIE-PLS-DNG-21-004C3")]<-"NIE-PLS-DNG-21-020"#
 contact$epid_afp_match[which(contact$epid=="NIE-SOS-BDN-22-003C1")]<-"NIE-SOS-BDN-21-011"#
 contact$epid_afp_match[which(contact$epid=="NIE-SOS-BDN-22-003C2")]<-"NIE-SOS-BDN-21-011"#
 contact$epid_afp_match[which(contact$epid=="NIE-SOS-BDN-22-003C3")]<-"NIE-SOS-BDN-21-011"#
 contact$epid_afp_match[which(contact$epid=="NIE-ZAS-BMJ-21-001C3")]<-"NIE-ZAS-BMJ-21-005"#
 contact$epid_afp_match[which(contact$epid=="NIE-ZAS-BMJ-21-001C2")]<-"NIE-ZAS-BMJ-21-005"#
 contact$epid_afp_match[which(contact$epid=="NIE-ZAS-BMJ-21-001C1")]<-"NIE-ZAS-BMJ-21-005"#
 contact$epid_afp_match[which(contact$epid=="NIE-ZAS-GMM-21-001C1")]<-"NIE-ZAS-GMM-21-025"#
 contact$epid_afp_match[which(contact$epid=="NIE-ZAS-GMM-21-001C3")]<-"NIE-ZAS-GMM-21-025"#
 contact$epid_afp_match[which(contact$epid=="NIE-ZAS-GMM-21-001C2")]<-"NIE-ZAS-GMM-21-025"#
 contact$epid_afp_match[which(contact$epid=="NIE-EDS-USL-22-001C2")]<-NA
 contact$epid_afp_match[which(contact$epid=="NIE-EDS-USL-22-001C1")]<-NA
 contact$epid_afp_match[which(contact$epid=="NIE-EDS-USL-22-001C3")]<-NA
 contact$epid_afp_match[which(contact$epid=="NIE-RVS-RUM-22-008C2")]<-"NIE-RVS-RGM-22-008"#
 
 contact$epid_afp_match[which(contact$epid=="NIE-EDS-USL-22-002C1")]<-"NIE-EDS-USL-22-001"#
 contact$epid_afp_match[which(contact$epid=="NIE-EDS-USL-22-002C2")]<-"NIE-EDS-USL-22-001"#
 contact$epid_afp_match[which(contact$epid=="NIE-EDS-USL-22-002C3")]<-"NIE-EDS-USL-22-001"#
 
 
 ### redo calculation
 
 delay_before_sending<- contact %>%
   filter(date_stool_sent-date_stool1 > 20) %>%
   mutate(delay=date_stool_sent-date_stool1 ) %>%
   arrange(-delay) #n= 86
 
 contact$date_onset_AFP<- NA
 for (i in 1:nrow(contact)){
   if(is.na(contact$epid_afp_match[i])==F){
     onset<-as.Date(AFP$date_onset[which(AFP$epid== contact$epid_afp_match[i])]
                    , format="%Y-%m-%d")
     if(length(onset)>0){
       contact$date_onset_AFP[i]<- onset
     }
   }
 }
 contact$date_onset_AFP<- as.Date(contact$date_onset_AFP)
 summary(contact$date_onset_AFP )
 
 onset_mi<-contact %>%
   filter (date_stool1<  date_onset_AFP ) #n=14
 
 #### plots of the delays;
 
 ggplot(contact) +
   geom_bar(aes(date_stool1))
 
 ggplot(contact) +
   geom_bar(aes(date_stool_sent))
 
 ggplot(contact) +
   geom_bar(aes(date_stool_lab_received))
 
 ggplot(contact) +
   geom_bar(aes(date_stool_sent-date_stool1, fill=stool_cond)) 
 
 ggplot(contact) +
   geom_bar(aes(date_stool_lab_received-date_stool_sent, fill=stool_cond)) 
 
 ### change NA to empty space in the match with AFP variable:
 contact$epid_afp_match[which(is.na(contact$epid_afp_match)==T)]<-""
  
 # save the cleaned data
 saveRDS(contact,"data/generated/01_contact_Nigeria_2016-2023.rds")
 
 