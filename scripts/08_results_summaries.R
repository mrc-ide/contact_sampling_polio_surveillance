#######
### drafet timeliness figure

# packages
library(mefa)
library(tidyr)
library(dplyr)
library(ggplot2)
library(lubridate)
library(readxl)
library(car)
library(sf)

##############################
# Fig. 1
################################
## geo
world<- st_read("data/geo/WHO_POLIO_GLOBAL_GEODATABASE.gdb/a00000089.gdbtable")
nig<- world %>%
  filter(ISO_2_CODE=="NG")

plot (st_geometry(nig))
# create a unique ID for each ADM2: ADM1_ADM2
nig$id<- paste(nig$ADM1_NAME, nig$ADM2_NAME, sep="_")
length(unique(nig$id))
## contact
# count the number of contact sampled by ADM2 for the total period
contact<- readRDS("data/generated/cleaned_contact_Nigeria_2016-2023.rds")

con<- contact%>%
  mutate(id=paste(name_adm1, name_adm2, sep="_"))%>%
  select(id)%>%
  group_by(id)%>%
  summarise(nb_contact=n())

# merge with the geo

nig<- left_join(nig, con)
plot(nig["nb_contact"]) 

nig$nb_contact[which(is.na(nig$nb_contact)==T)]<- 0
## AFP
AFP<- readRDS("data/generated/cleaned_afp_Nigeria_2016-2023.rds")
afp<- AFP %>%
  mutate(id=paste(name_adm1, name_adm2, sep="_"))%>%
  select(id)%>%
  group_by(id)%>%
  summarise(nb_AFP=n())

# merge with the geo
nig<- left_join(nig, afp)
plot(nig["nb_AFP"]) 


# AFP-contact ratio
nig$afp_con_ratio<- nig$nb_AFP/nig$nb_contact
plot(nig["afp_con_ratio"]) 

# FN
afp<- AFP %>%
  mutate(id=paste(name_adm1, name_adm2, sep="_"))%>%
  filter(fn==1)%>%
  select(id)%>%
  group_by(id)%>%
  summarise(nb_FN=n())

# merge with the geo
nig<- left_join(nig, afp)
plot(nig["nb_FN"]) 

# AFP-contact ratio
nig$fn_afp_ratio<- nig$nb_FN/nig$nb_AFP
plot(nig["fn_afp_ratio"]) 

# cVDPV2
afp<- AFP %>%
  mutate(id=paste(name_adm1, name_adm2, sep="_"))%>%
  filter(classif=="VDPV")%>%
  select(id)%>%
  group_by(id)%>%
  summarise(nb_cVDPV2=n())

# merge with the geo
nig<- left_join(nig, afp)
plot(nig["nb_cVDPV2"]) 

# AFP-contact ratio
nig$fn_cVDPV_ratio<- nig$nb_FN/nig$nb_cVDPV2
plot(nig["fn_cVDPV_ratio"]) 



# SIA data
# SIAs new file
sia<- read.csv("data/nOPV_activities/sias.csv")
table(sia$Status)
sia$Activity.Start.Date<- as.Date(sia$Activity.Start.Date, format="%d/%m/%Y")
summary(sia$Activity.Start.Date)
sia<- sia%>%
  filter(Status=="Done")%>%
  filter(Vaccine.Type=="nOPV2")%>%
  filter(Activity.Start.Date< as.Date("2023/12/01"))%>% #n=14,080
  mutate(id=paste(Admin1, Admin2, sep="_"))%>%
  select(id)%>%
  group_by(id)%>%
  summarise(nb_sias=n())

sum(sia$nb_sias) #n=14,080

# merge with the geo

nig<- left_join(nig, sia)
plot(nig["nb_sias"]) 

## save the data to build the map in qGIS
st_write(nig, "data/generated/activity_maps_v3.shp")

## write a ADM1 shapefile

adm1<- nig %>%
  group_by(ADM1_NAME)%>%
  summarise() %>%
  ungroup() %>% st_as_sf()
plot(adm1)
st_write(adm1, "data/generated/nigria_adm1_maps.shp")


###############################
# Fig. 4
###############################
# observed data
AFP<- readRDS("data/generated/cleaned_afp_Nigeria_2016-2023.rds") #71,002
contact<- readRDS("data/generated/cleaned_contact_Nigeria_2016-2023.rds")
AFP<- AFP %>%
  filter(nb_contact_collected<4) #70,992

# predicted data
# FN
eff_delay_onset_st1_sum<- readRDS( "results/FN_analyses/C123_eff_delay_onset_st1_sum")
# contact
pred_eff_delay_contact_sp<- readRDS( "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/C123_pred_eff_delay_contact_sp")
eff_delay_contact_sp<- readRDS( "results/contact_BRT_model/cVDPV2_AFP_BRT_100it_v5/eff_delay_contact_sp")

pred_eff_delay_contact_sp<- as.data.frame(pred_eff_delay_contact_sp)
eff_delay_contact_sp_sum <- data.frame(mean_proba=apply(pred_eff_delay_contact_sp, 1, FUN="mean", na.rm=T),
                                       sd_proba=apply(pred_eff_delay_contact_sp, 1, FUN="sd", na.rm=T),
                                       median_proba=apply(pred_eff_delay_contact_sp, 1, FUN="median", na.rm=T),
                                       Q25=apply(pred_eff_delay_contact_sp, 1, FUN="quantile", na.rm=T)[2,],
                                       Q75=apply(pred_eff_delay_contact_sp, 1, FUN="quantile", na.rm=T)[4,])


eff_delay_contact_sp_sum<- cbind(eff_delay_contact_sp_sum,eff_delay_contact_sp )

ggplot(data=eff_delay_contact_sp_sum)+ geom_line(aes(y=median_proba, x=delay_onset_st1_contact))+
  geom_ribbon(aes(ymin=Q25, ymax=Q75, x=delay_onset_st1_contact), alpha=0.1)+
  labs(x="delay onset to stool sampling of the contact", y="probability of finding a cVDPV2 contact")+
  theme_bw()+ coord_cartesian(ylim=c(0,0.7), xlim=c(0,75))


# plot observed
# calculate % of positive by day after onset
day_afp<- AFP %>%
  select(cVDPV2, fn, days_onset_st1)%>%
  mutate(delay_onset_stool= as.numeric(days_onset_st1))%>%
  select(cVDPV2, fn, delay_onset_stool)%>%
  group_by(delay_onset_stool)%>%
  summarise(AFP_total=n(), VDPV2_AFP_count= sum(cVDPV2), FN_AFP_count= sum(fn))%>%
  mutate(cVDPV2_AFP_prop= VDPV2_AFP_count/AFP_total, FN_AFP_prop=FN_AFP_count/AFP_total)

ggplot(day_afp) + geom_line(aes(x=delay_onset_stool, y=cVDPV2_AFP_prop)) +
  geom_line(aes(x=delay_onset_stool, y=FN_AFP_prop), colour="red")

day_contact<- contact %>%
  mutate(VDPV=ifelse(test_results=="Pos", 1, 0), delay_onset_stool=delay_onset_st1C)%>%
  select(VDPV, delay_onset_stool)%>%
  group_by(delay_onset_stool) %>%
  summarise(contact_total=n(), VDPV2_contact_count= sum(VDPV))%>%
  mutate(cVDPV2_contact_prop= VDPV2_contact_count/contact_total)

ggplot(day_contact) + geom_line(aes(x=delay_onset_stool, y=cVDPV2_contact_prop)) 

day<-full_join(day_afp, day_contact)

# fig 4.a : bar plot of samples made
fa<-ggplot(day) + geom_polygon(aes(x=delay_onset_stool, y=AFP_total, fill=  "AFP"),alpha=0.8)+
  geom_polygon(aes(x=delay_onset_stool, y=contact_total, fill="contact" ), alpha=0.7)+
  theme_bw()+
  coord_cartesian(xlim=c(0,50))+
  labs(x="days between AFP onset and stool sampling", y="number of samples", fill="",  tag="a.")+
  scale_fill_manual(values=c("#3399CC","#CC0066"), 
                    name="",
                    breaks=c("contact", "AFP"),
                    labels=c("contact", "AFP"))+
  geom_vline(aes(xintercept=5), colour="green", size=1, linetype="dashed")+
  geom_vline(aes(xintercept=15), colour="purple", size=1, linetype="dashed")+
  annotate(x=5,y=+Inf,label="5 days",vjust=2,geom="label",colour="green" )+
  annotate(x=15,y=+Inf,label="15 days",vjust=2,geom="label",colour="purple" )+
    theme(legend.position=c(0.8,.75))

# fig 4.b : bar plot of positive samples made
fb<-ggplot(day)+
  geom_polygon(aes(x=delay_onset_stool, y=VDPV2_contact_count, fill="VDPV2 contact" ), alpha=0.7)+
   geom_polygon(aes(x=delay_onset_stool, y=VDPV2_AFP_count, fill=  "VDPV2 AFP"),alpha=0.8)+
  geom_polygon(aes(x=delay_onset_stool, y=FN_AFP_count, fill=  "FN AFP"),alpha=0.8)+
  theme_bw()+
  coord_cartesian(xlim=c(0,50))+
  labs(x="days between AFP onset and stool sampling", y="number of VDPV2", fill="", tag="b.")+
  scale_fill_manual(values=c("#3399CC","#CC0066", "#CC9900"), 
                    name="",
                    breaks=c("VDPV2 contact", "VDPV2 AFP", "FN AFP"),
                    labels=c("VDPV2 contact", "VDPV2 AFP", "FN AFP"))+ 
  geom_vline(aes(xintercept=5), colour="green", size=1, linetype="dashed")+
  geom_vline(aes(xintercept=15), colour="purple", size=1, linetype="dashed")+
  annotate(x=5,y=+Inf,label="5 days",vjust=2,geom="label",colour="green" )+
  annotate(x=15,y=+Inf,label="15 days",vjust=2,geom="label",colour="purple" )+
  theme(legend.position=c(0.8,.7))


# fig 4.c: predictions
  eff_delay_contact_sp_sum
eff_delay_onset_st1_sum

fc<-ggplot()+ geom_line(data=eff_delay_contact_sp_sum,aes(y=median_proba, x=delay_onset_st1_contact, colour=  "contact"))+
  geom_ribbon(data=eff_delay_contact_sp_sum,aes(ymin=Q25, ymax=Q75, x=delay_onset_st1_contact, fill=  "contact"), alpha=0.3)+
  
  geom_line(data=eff_delay_onset_st1_sum,aes(y=median_proba, x=days_onset_st1 , colour=  "FN"))+
  geom_ribbon(data=eff_delay_onset_st1_sum,aes(ymin=Q25, ymax=Q75, x=days_onset_st1 , fill=  "FN"), alpha=0.3)+
  
  labs(x="days between AFP onset and stool sampling", y="probability of VDPV2", tag="c.")+
  theme_bw()+ coord_cartesian(ylim=c(0,0.7), xlim=c(0,50))+
  scale_colour_manual(values=c("#3399CC","#CC0066", "#CC9900"), 
                      name="",
                      breaks=c("contact", "AFP", "FN"),
                      labels=c("contact", "AFP", "FN"))+
  scale_fill_manual(values=c("#3399CC","#CC0066", "#CC9900"), 
                    name="",
                    breaks=c("contact", "AFP", "FN"),
                    labels=c("contact", "AFP", "FN"))+
  geom_vline(aes(xintercept=5), colour="green", size=1, linetype="dashed")+
  geom_vline(aes(xintercept=15), colour="purple", size=1, linetype="dashed")+
  annotate(x=5,y=+Inf,label="5 days",vjust=2,geom="label",colour="green" )+
  annotate(x=15,y=+Inf,label="15 days",vjust=2,geom="label",colour="purple" )+
  
  theme(legend.position=c(0.8,.75))

# save all
ggsave("paper/figs_tables/raw/timeliness_a.png", fa, height = 4, width = 4)
ggsave("paper/figs_tables/raw/timeliness_b.png", fb, height = 4, width = 4)
ggsave("paper/figs_tables/raw/timeliness_c.png", fc, height = 4, width = 4)

library(patchwork)
fig<-fa+fb+fc + plot_layout(ncol = 1)
ggsave("paper/figs_tables/raw/timeliness_all_mai25.png", fig, height = 8, width = 5)

################################
# S2 Fig.: contact lost in the lab process
#################################
contact<- readRDS("data/generated/cleaned_contact_Nigeria_2016-2023.rds")

table(contact$afp_polio)
table(contact$final_cell_result)
table(contact$sent_for_sequencing)
table(contact$sabin3)

sub<- contact %>%
  filter(final_cell_result%in% c("1-Suspected Poliovirus","4-Suspected Poliovirus + NPENT"))

table(sub$v2)

## PV2 neg
neg<- sub %>%
  filter(v2=="2-No")
table(neg$v1)
table(neg$v3)
table(neg$sabin1)
table(neg$sabin2)
table(neg$sabin3)

table(neg$sent_for_sequencing)

## PV2 NA
miss<- sub %>%
  filter(v2=="")
table(miss$v1)
table(miss$v3)
table(miss$sabin1)
table(miss$sabin2)
table(miss$sabin3)

table(miss$sent_for_sequencing)

## PV2 positive
pos<- sub %>% filter(v2 %in% c("1-Yes", "3-PV2"))
table(pos$sent_for_sequencing)
table(pos$nucleotide_diff_Sabin2)
table(pos$nucleotide_diff_VDPV2)

lost_seq<- pos %>%
  filter(is.na(nucleotide_diff_Sabin2)==T)%>%
  filter(is.na(nucleotide_diff_VDPV2)==T)


# contacts with sequence
seq<- contact %>%
  filter(is.na(nucleotide_diff_Sabin2)==F | is.na(nucleotide_diff_VDPV2)==F)
table(seq$v1)
table(seq$v3)
table(seq$v2)
table(seq$sabin1)
table(seq$sabin2)
table(seq$sabin3)

pv2<- seq %>% filter(v2=="3-PV2")
table(pv2$final_cell_result)

#############################
#### table 1:
#############################
AFP<- readRDS("data/generated/cleaned_afp_Nigeria_2016-2023.rds") #71,002
contact<- readRDS("data/generated/cleaned_contact_Nigeria_2016-2023.rds")


tt2<-AFP %>%
  select( year, epid)%>% filter(year>2016)%>%
  group_by(year)%>%
  summarise(nb=n())
sum(tt2$nb)

AFP %>%
  select( year, epid, classif)%>% filter(year>2016)%>% filter( classif=="VDPV")%>%
  group_by(year)%>%
  summarise(nb=n())

AFP %>%
  select( year, epid, classif, nb_contact_collected)%>% filter(year>2016)%>% filter( classif=="VDPV")%>%
  filter(nb_contact_collected>0)%>%
  group_by(year)%>%
  summarise(nb=n())

##############################
# S2 Table
###############################
# data
vir<- read.csv("data/virology/nigeria_2025_2023/Viruses_Detailed_Dataset_may_contain_sensitive_data_13-10-2023_11-03-20.csv", sep=";")

# data description: S2. Table
vir$year<- year(ymd(as.Date(vir$Virus.Date, format="%d/%m/%Y")))
vir$month<- month(ymd(as.Date(vir$Virus.Date, format="%d/%m/%Y")))

table(vir$Emergence.Group.s.)
vir %>% group_by(Emergence.Group.s., Surveillance.Type)%>% summarise(n=n())

emgr<- unique(vir$Emergence.Group.s.)
vir$date<- as.Date(vir$Virus.Date, format="%d/%m/%Y")
summary(vir$date)

first10<- matrix(NA, length(emgr), 7)
colnames(first10)<- c("emergence_group", "AFP", "contact", "ES", "other",
                      "first_detection_year", "total_nb_detections")
first10<- as.data.frame(first10)

for (e in 1: length(emgr)){
  tt<- vir%>% filter(Emergence.Group.s.== emgr[e])%>% arrange(date) %>% slice(1:10)%>%
    select(Surveillance.Type)%>% group_by(Surveillance.Type)%>% summarise(n=n())
  
  first10[e,1]<-emgr[e]
  first10[e,2]<- ifelse("AFP" %in% tt$Surveillance.Type, 
                        unlist(tt%>% filter(Surveillance.Type=="AFP")%>% select(n)),
                        0)
  first10[e,3]<- ifelse("Contact" %in% tt$Surveillance.Type, 
                        unlist(tt%>% filter(Surveillance.Type=="Contact")%>% select(n)),
                        0)
  first10[e,4]<- ifelse("Environmental" %in% tt$Surveillance.Type, 
                        unlist(tt%>% filter(Surveillance.Type=="Environmental")%>% select(n)),
                        0)
  first10[e,5]<- ifelse("Community" %in% tt$Surveillance.Type | "Healthy"%in% tt$Surveillance.Type, 
                        unlist(tt%>% filter(Surveillance.Type %in% c("Community", "Healthy"))%>% select(n)),
                        0)
  first10[e,6]<- as.Date(min(vir$year[which(vir$Emergence.Group.s.==emgr[e])])) 
  first10[e,7]<-nrow(vir%>%filter(Emergence.Group.s.== emgr[e]))
  
}
write.csv(first10,"results/first10_emergence_detection.csv")

######################
#S4 Fig
#####################
# remove AFP that have more than 3 contacts 
AFP<- AFP %>%
  filter(nb_contact_collected<4) #70,992

# create a variable to say if the FN was from a reasonable delay or collected very late (>= 30 jours after onset)
AFP$fn3<- NA
AFP$fn3[which(AFP$fn==0)]<- "non_FN"
AFP$fn3[which(AFP$fn==1 & AFP$delay_onset_st1_contact<=14 )]<- "ontime_FN"
AFP$fn3[which(AFP$fn==1 & AFP$delay_onset_st1_contact>14 & AFP$delay_onset_st1_contact<30)]<- "after_14_days_FN"
AFP$fn3[which(AFP$fn==1 & AFP$delay_onset_st1_contact>=30)]<- "late_FN"
table(AFP$fn3)

# Data description
## S4.a Fig
ggplot(data=AFP[which(AFP$classif %in%c("VDPV", "Confirmed (wild)")),]) + geom_bar(aes(x=delay_onset_st1_contact, fill=as.factor(fn)))+
  labs(x="days between onset of symptoms and contact stool sample", y="count of cVDPV2 AFP")+
  scale_fill_manual(values=c("#999999", "#E69F00"), 
                    name="",
                    breaks=c(0, 1),
                    labels=c("TP AFP", "FN AFP"))+
  theme_bw()+
  theme(legend.position = c(0.8,.8))
ggsave("paper/figs_tables/raw/FN_figS_delay_st1C.png", height = 4, width=5)

# Fig. 1.f
ggplot(data=AFP[which(AFP$classif %in%c("VDPV", "Confirmed (wild)")),]) + geom_bar(aes(x=year, fill=as.factor(fn)))+
  labs(x="year", y="count of cVDPV2 AFP")+
  scale_fill_manual(values=c("#999999", "#E69F00"), 
                    name="Stool samples results",
                    breaks=c(0, 1),
                    labels=c("AFP with VDPV2 stools", "FN AFP"))+
  theme_bw()+
  theme(legend.position = "bottom")
ggsave("paper/figs_tables/raw/FN_fig1.png", height = 4, width=4.4)

# S4.b Fig.
ggplot(data=AFP[which(AFP$fn==1),]) + geom_bar(aes(x=year, fill=fn3)) +  
  labs(x="year", y="count of FN AFP")+
  scale_fill_manual(values=c( "#CC0066","#FF9966", "#99CCCC"), 
                    name="Sample collection timing",
                    #breaks=c(0, 1),
                    labels=c("Late (>30 days)", "after_14_days", "Timely", "unknown"))+
  theme_bw()+
  theme(legend.position =  c(.7, .8))
ggsave("paper/figs_tables/raw/FN_figS_late_sampl_time_v2.png", height = 4, width=4)

#S4.b Fig.
ggplot(data=AFP[which(AFP$fn==1),]) + geom_bar(aes(y=name_adm1, fill=as.factor(fn3)))+
  labs(y="state", x="count of FN AFP")+
  scale_fill_manual(values=c( "#CC0066","#FF9966", "#99CCCC"), 
                    name="Sample collection timing",
                    #breaks=c(0, 1),
                    labels=c("Late (>30 days)", "after_14_days", "Timely", "unknown"))+
  theme_bw()+
  theme(legend.position = "none")
ggsave("paper/figs_tables/raw/FN_figS_late_sampl_geo_v2.png", height = 4, width=3)

