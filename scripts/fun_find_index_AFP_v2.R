# AFP contact data importance
# function to match case and contact
# 28/07/2023
# Julia Ledien
# V2

find_index_AFP<- function (contact_data_EPID, AFP_data_EPID){
  
  epid_case_match<- rep("", length(contact_data_EPID))

  for ( i in 1:length(AFP_data_EPID)){
    
    ep<- AFP_data_EPID[i]
    
    ep_string<-paste0(ep, "+[-HC]")

    matchies<-  grep(ep_string, contact_data_EPID)
    
    if(length(matchies)>0){
      for (j in 1:length(matchies)){
          epid_case_match[[matchies[j]]]<- ep 
        
      }
    }
  }
  
  return(epid_case_match)
}