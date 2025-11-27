################################################################################
#####  concordance model
##### Julia ledien 14/02/2024

# packages
library(tidyr)
library(dplyr)
library(ggplot2)
library(lubridate)

# data
AFP<- readRDS("data/generated/cleaned_afp_Nigeria_2016-2023.rds") #71002
contact<- readRDS("data/generated/cleaned_contact_Nigeria_2016-2023.rds")# 51100

# remove contact that are not matched to an AFP
contact <- contact %>% 
  filter(! epid_afp_match=="")#51011

# remove contacts that don't have a cell test
contact<- contact %>%
  filter(!cell_culture_results=="Not_tested")#50,448?

## select AFP that have at least one contact
afp<- AFP %>%
  filter(nb_contact_collected>0) %>%#17,917
  filter(nb_contact_collected<4)#17,907
afp$cell_cult_res[which(afp$cell_cult_res=="neg")]<- "Neg"


################################################################################
############ data description

# descriptive table:
## reduce the contact data to the AFP used in the analyses
contact<- contact %>%
  filter(epid_afp_match %in% afp$epid)# 50,398

## add the viruses of the AFP to the table with the contacts:
contact$AFP_viruses<- NA
for (i in 1: nrow(contact)){
  contact$AFP_viruses[i]<- AFP$cell_cult_res[which(AFP$epid==contact$epid_afp_match[i])]
}

table(contact$AFP_viruses)
length(contact$epid[which(is.na(contact$AFP_viruses)==T)])#0

### cVDPV2 contacts
table(contact$seq_result)# 2 cVDPV2 don't have a sequence and have been excluded
table(contact$afp_polio)
table(contact$afp_polio, contact$seq_result)

pos_contact<- contact%>% filter(seq_result=="Pos") # 400 cVDPV2 contact
length(unique(pos_contact$epid_afp_match)) # linked to 267  AFP
table(pos_contact$afp_polio) # 8 contacts are linked to negative AFP
pos_con_neg_afp<-pos_contact %>% filter(afp_polio=="negative")
length(unique(pos_con_neg_afp$epid_afp_match)) # linked to 6 AFP
table(contact$fn, contact$seq_result)

nb_afp<- pos_contact %>% group_by(epid_afp_match) %>% summarise(n=n())
table(nb_afp$n)

nb_fn<- pos_contact %>% filter(fn==1)%>% group_by(epid_afp_match) %>% summarise(n=n())
table(nb_fn$n)

nb_neg<- pos_contact %>% filter(afp_polio=="negative")%>% group_by(epid_afp_match) %>% summarise(n=n())
table(nb_neg$n)

nb_tp<- pos_contact %>% filter(!afp_polio=="negative")%>% 
filter(fn==0)%>%group_by(epid_afp_match) %>% summarise(n=n())
table(nb_tp$n)

### recode the NPEV+polio
nep<- contact %>% filter(cell_culture_results=="NPENT+polio")
table(nep$temp_cell)
contact$cell_culture_results[which(contact$epid %in% nep$epid & contact$temp_cell=="+++++")]<- "NPENT"
contact$cell_culture_results[which(contact$epid %in% nep$epid & contact$temp_cell=="+++1-Yes+2-No+2-No")]<- "NPENT+V1"
contact$cell_culture_results[which(contact$epid %in% nep$epid & contact$temp_cell=="+++1-Yes+2-No+1-Yes")]<- "NPENT+V1+V3"
contact$cell_culture_results[which(contact$epid %in% nep$epid & contact$temp_cell=="+1-Yes++2-No+4-nOPV2+2-No")]<- "NPENT+V2"
contact$cell_culture_results[which(contact$epid %in% nep$epid & contact$temp_cell=="+++2-No+2-No+1-Yes")]<- "NPENT+V3"
contact$cell_culture_results[which(contact$epid %in% nep$epid & contact$temp_cell=="+++2-No+2-No+2-No")]<- "NPENT"
contact$cell_culture_results[which(contact$epid %in% nep$epid & contact$temp_cell=="+++2-No+3-PV2+2-No")]<- "NPENT+V2"
contact$cell_culture_results[which(contact$epid %in% nep$epid & contact$temp_cell=="+++2-No+4-nOPV2+2-No")]<- "NPENT+V2"
contact$cell_culture_results[which(contact$epid %in% nep$epid & contact$temp_cell=="+1-Yes++2-No+3-PV2+2-No")]<- "NPENT+V2"
contact$cell_culture_results[which(contact$epid %in% nep$epid & contact$temp_cell=="2-No+1-Yes+2-No+2-No+4-nOPV2+2-No")]<- "NPENT+V2"
contact$cell_culture_results[which(contact$epid %in% nep$epid & contact$temp_cell=="2-No+1-Yes+2-No+2-No+3-PV2+2-No")]<- "NPENT+V2"

## create a summary table
tt<-table(contact$cell_culture_results, contact$AFP_viruses)
tt
colnames(tt)<- paste0("AFP_", colnames(tt))
rownames(tt)<- paste0("contacts_", rownames(tt))
tt
write.csv(tt, "paper/figs_tables/raw/concordance_table1_nb_contacts.csv")



###############################################################################
###### calculate concordance

# 1. concordance strict of at least one contact:
# concordance exact between the AFP and at least one contact for at all the viruses

afp$concor_strict<- NA

for (i in 1: nrow(afp)){
  con<- contact %>%
    filter(epid_afp_match== afp$epid[i])%>%
    select(cell_culture_results)
  afp$concor_strict[i]<- ifelse(afp$cell_cult_res[i] %in% con$cell_culture_results, 1, 0) 
}

table(afp$concor_strict)
table(afp$concor_strict, afp$cell_cult_res)

non_neg_afp<- afp %>%
  filter(concor_strict==0 & cell_cult_res=="Neg")
non_neg_con<- contact %>%
  filter(epid_afp_match %in% non_neg_afp$epid)
table(non_neg_con$cell_culture_results)


# 2. concordance large ( if at least one similar viruse is found)
v1<- c("V1", "V1+V2", "V1+V3", "V1+V2+V3", "NPENT+V1", "NPENT+V1+V3")
v2<- c("V2", "V1+V2", "V2+V3", "V1+V2+V3", "NPENT+V2")
v3<- c("V3", "V1+V3", "V2+V3", "V1+V2+V3", "NPENT+V1+V3", "NPENT+V3")
neg<-c("Neg", "neg", "NPENT")
#contact<- contact%>%
#  filter(!cell_culture_results=="Not_tested")#49,610

contact$concor_large<- NA

for (i in 1: nrow(contact)){
  af<- afp$cell_cult_res[which(afp$epid==contact$epid_afp_match[i])]
  co<- contact$cell_culture_results[i]
  
  contact$concor_large[i]<- ifelse(af %in% v1 & co %in% v1, 1, 
                                   ifelse(af %in% v2 & co %in% v2, 1,
                                          ifelse(af %in% v3 & co %in% v3, 1, 
                                                 ifelse(af=="Neg" & co=="Neg", 1, 
                                                        ifelse(af=="NPENT" & co %in% c("NPENT", "NPENT+polio"), 1,
                                                                                       0)))))
}

length(contact$epid[which(is.na(contact$concor_large)==T)])#0
table(contact$concor_large)

afp$sum_concor_large<- NA

for (i in 1: nrow(afp)){
  con<- contact %>%
    filter(epid_afp_match== afp$epid[i])%>%
    select(concor_large)
  afp$sum_concor_large[i]<- sum(con$concor_large)
}

table(afp$sum_concor_large)
table(afp$sum_concor_large, afp$nb_contact_collected)


# 3. concordance large excluding the NPEV( if at least one similar viruse is found)

contact$concor_large_no_npev<- NA

for (i in 1: nrow(contact)){
  af<- afp$cell_cult_res[which(afp$epid==contact$epid_afp_match[i])]
  co<- contact$cell_culture_results[i]
  
  contact$concor_large_no_npev[i]<- ifelse(af %in% v1 & co %in% v1, 1, 
                                   ifelse(af %in% v2 & co %in% v2, 1,
                                          ifelse(af %in% v3 & co %in% v3, 1, 
                                                 ifelse(af %in% neg & co %in% neg, 1, 
                                                               0))))
}

length(contact$epid[which(is.na(contact$concor_large_no_npev)==T)])#0
table(contact$concor_large_no_npev)
### nb concordant contacts: 46,626 out of 50,398 = 93%


afp$sum_concor_large_no_npev<- NA

for (i in 1: nrow(afp)){
  con<- contact %>%
    filter(epid_afp_match== afp$epid[i])%>%
    select(concor_large_no_npev)
  afp$sum_concor_large_no_npev[i]<- sum(con$concor_large_no_npev)
}

table(afp$sum_concor_large_no_npev)
# nb AFP with at least one concordant contact: 17,048 out of 17907 95%
t2<-table(afp$sum_concor_large_no_npev, afp$nb_contact_collected)
t2
colnames(t2)<-paste0("AFP with ", colnames(t2), " contacts")
rownames(t2)<- paste0(rownames(t2), " concordant contacts")
t2
write.csv(t2, "paper/figs_tables/raw/concordance_table2_nb_AFP.csv")

### data description S2. Fig
nrow(contact)
table(contact$final_cell_result)
  ## sent for ITD
length(contact$epid[which(contact$date_sent_for_ITD=="")] )# 48,693 have no date
length(contact$epid[which(!contact$date_sent_for_ITD=="")] )# 1,755 have a date
table(contact$final_cell_result[which(contact$date_sent_for_ITD=="")] )
table(contact$cell_culture_results[which(contact$date_sent_for_ITD=="")])
  ## should be sent for ITD
suspol<- contact %>%
  filter(final_cell_result %in% c("1-Suspected Poliovirus", "4-Suspected Poliovirus + NPENT"))
length(suspol$epid[which(suspol$date_sent_for_ITD=="")] )# 606 have no date
table(suspol$cell_culture_results[which(suspol$date_sent_for_ITD=="")]) ## all have ITD results
table(suspol$date_stool_lab_received)


  ## sent for ITD
sentITD<- contact %>%
  filter(epid %in% suspol$epid | !date_sent_for_ITD=="")
table(sentITD$date_sent_for_ITD) # 606 are missing
table(sentITD$final_cell_result) 
table(sentITD$cell_culture_results) 
table(sentITD$v1) 
table(sentITD$v2) 
table(sentITD$v3) 
table(sentITD$cell_culture_results[which(!sentITD$v3=="")])


table(contact$cell_culture_results[which(!contact$date_sent_for_ITD=="")])
table(contact$date_sent_for_seq[which(contact$cell_culture_results %in% c("V2", "V1+V2+V3", "V2+V3"))])
length(contact$epid[which(contact$date_sent_for_ITD=="" & contact$cell_culture_results %in% c("V2", "V1+V2+V3", "V2+V3"))])
v2ITD<- contact %>% 
  filter(cell_culture_results %in% c("V2", "V1+V2+V3", "V2+V3", "NPENT+polio") ) %>%
  filter(! v2=="2-No")%>%
  filter(!v2=="")
table(v2ITD$cell_culture_results)

table(v2ITD$date_sent_for_ITD) # 344 not sent but have a  pV2 results
length(v2ITD$date_sent_for_ITD[which(is.na(v2ITD$date_sent_for_ITD)==T)])# 0 NA

table(v2ITD$date_sent_for_seq) # 184 doesn't have a date for sending to seq
length(v2ITD$date_sent_for_seq[which(is.na(v2ITD$date_sent_for_seq)==T)])# 0 NA

table(v2ITD$date_rcvd_for_seq) # 241 not received for seq
table(v2ITD$date_seq_result) # 240 don't have a seq results date
table(v2ITD$nucleotide_diff_Sabin2, v2ITD$nucleotide_diff_VDPV2)
length(v2ITD$epid[which(is.na(v2ITD$nucleotide_diff_Sabin2)==F)]) # 233 have sabine results 
length(v2ITD$epid[which(is.na(v2ITD$nucleotide_diff_VDPV2)==F)]) # 329 have VDPV results 

length(contact$epid[which(is.na(contact$nucleotide_diff_Sabin2)==F)]) # 233 have sabine results 
length(contact$epid[which(is.na(contact$nucleotide_diff_VDPV2)==F)]) # 329 have VDPV results 

table(v2ITD$v2)

# pv2 not sent for seq
noSeqV2<- v2ITD %>%
  filter(date_sent_for_seq=="")
table(noSeqV2$v2)
table(noSeqV2$date_rcvd_for_seq) #6 have been received
table(noSeqV2$date_seq_result)#n=0
table(noSeqV2$nucleotide_diff_Sabin2)#n=0
table(noSeqV2$nucleotide_diff_VDPV2)#n=0
table(noSeqV2$date_sent_for_ITD)#n=34 no date sent for ITD

# pv2 bot received for seq
noSeqV22<- v2ITD %>%
  filter(date_rcvd_for_seq=="")
table(noSeqV22$date_sent_for_seq)# 178 have no date for sending to seq
table(noSeqV2$v2)
table(noSeqV2$date_seq_result)#n=0
table(noSeqV2$nucleotide_diff_Sabin2)#n=0
table(noSeqV2$nucleotide_diff_VDPV2)#n=0
table(noSeqV2$date_sent_for_ITD)#n=34 no date sent for ITD

# pv2 no sequencing results
noSeqV23<- v2ITD %>%
  filter(is.na(nucleotide_diff_Sabin2)==T & is.na(nucleotide_diff_VDPV2)==T)%>%
  filter(!date_rcvd_for_seq=="") #n=461


table(noSeqV22$date_sent_for_seq)# 178 have no date for sending to seq
table(noSeqV23$v2)
table(v2ITD$v2)
summary( noSeqV23$date_onset_AFP[which(noSeqV23$v2=="4-nOPV2")])


table(contact$v2[which(contact$date_sent_for_ITD=="" & contact$cell_culture_results %in% c("V2", "V1+V2+V3", "V2+V3"))])
table(contact$v2[which(is.na(contact$date_sent_for_ITD)==T & contact$cell_culture_results %in% c("V2", "V1+V2+V3", "V2+V3"))])

table(contact$date_rcvd_for_seq[which(contact$cell_culture_results %in% c("V2", "V1+V2+V3", "V2+V3"))])
table(contact$nucleotide_diff_Sabin2[which(!contact$date_rcvd_for_seq=="")])
length(contact$nucleotide_diff_VDPV2[which(is.na(contact$nucleotide_diff_VDPV2)==F)])

table(contact$seq_result)

length(is.na(contact$date_sent_for_seq[which(contact$cell_culture_results %in% c("V2", "V1+V2+V3", "V2+V3"))])==T)
length(is.na(contact$sent_for_sequencing[which(contact$cell_culture_results %in% c("V2", "V1+V2+V3", "V2+V3"))])==T)

