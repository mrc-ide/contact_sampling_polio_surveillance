# AFP contact data importance
# function to define post-nOPV period for each AFP case
# 25/07/2023
# Julia Ledien
# V1



get_post_nOPV_var<- function(AFP_data){
  source("scripts/contact_importance/03_data_cleaning_nOPV_act.R")

post_nOPV<- rep(0, nrow(AFP_data))
AFP_data$name_adm2[which(is.na(AFP_data$name_adm2)==T)]<-""
AFP_data$date_onset[which(is.na(AFP_data$date_onset)==T)]<-AFP_data$date_stool1[which(is.na(AFP_data$date_onset)==T)]

for(i in 1:nrow(AFP_data)){
  afp_adm1<- AFP_data$name_adm1[i]
  afp_adm2<- AFP_data$name_adm2[i]
  afp_adm2_all<-paste0("[",afp_adm1, "]+\\s+[(All)]")
  
  for (j in 1:nrow(nOPV_activities)){
    match_adm1<-grep(afp_adm1, nOPV_activities$adm1[j])
    match_adm2<-c(grep(afp_adm2, nOPV_activities$adm2[j]), 
                  grep(afp_adm2_all, nOPV_activities$adm2[j]))
    
    if (length(match_adm1)>0 &
        length(match_adm2)>0 &
        post_nOPV[i]<2 &
        as.Date(AFP_data$date_onset[i])>as.Date(nOPV_activities$date_start_sub_act[j])){
      
      post_nOPV[i]<- ifelse(as.Date(AFP_data$date_onset[i])< as.Date(nOPV_activities$date_start_sub_act[j] %m+% months(6)),
                                2, 1)
    }
    
  }
}

return(post_nOPV)
}