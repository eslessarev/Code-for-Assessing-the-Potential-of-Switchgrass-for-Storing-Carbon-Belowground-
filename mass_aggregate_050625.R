# mass_aggregate
# Eric Slessarev
# 4/30/25

# function to aggregate depth data 
# query a single cumulative mass interval and obtain estimates

# inputs:
# ds = dataset
# mass_UB = mass upper bound (kg m-2)
# mass_LB = mass lower bound (kg m-2)
# properties = character vector, list of soil properties to be summarized
# quantities = character vector, list of quantities to be calculated (same length as properties)
#              (cumulative mass, mass weighted average, C-mass weighted average) 
# shortnames = variable names for outputs (same length as properties)
# na.rm = NA handling (default it to omit NAs)

# options for quantities:
# 1) cumulative_mass
# 2) mass_weighted_avg
# 3) C_mass_weighted_avg



mass_aggregate = function(ds,mass_UB,mass_LB,properties,quantities,shortnames,na_rm=T){
  ds = ds[!is.na(ds$CSM),]
  
  coreIDs = unique(ds$coreID)
  
  # preallocate output
  # 1-row data frame
  out = data.frame(matrix(NA,length(coreIDs),length(properties)+5))
  colnames(out) = c("coreID","site","cover","mass_UB","mass_LB",
                    paste(properties,quantities,sep="_"))
  
  for(i in 1:length(coreIDs)){
    coreID = coreIDs[i]
    
    # run calcs on a single core/profile
    DS = ds[ds$coreID==coreID,]
    out$coreID[i] = coreID
    out$site[i] =  DS$site[1]
    out$cover[i] =  DS$cover[1]
    out$mass_UB[i] = mass_UB
    out$mass_LB[i] = mass_LB
    
    for(p in 1:length(properties)){
      property = properties[p]
      quantity = quantities[p]
      address = paste(property,quantity,sep="_")
      
      TSM = DS[,"FSM_tot"][order(DS$LD)]
      SM = DS[,"FSM_min"][order(DS$LD)]
      PV = DS[,property][order(DS$LD)]
      
      # Cumulative (mineral) soil mass at bottom of each interval in kg m-2
      CSM = cumsum(SM)    
      
      if(quantity == "cumulative_mass"){
        
        # mass P in of each interval in kg m-2 (assumes wt% units)
        if(property %in% c("clay_tot","silt_tot","sand_tot")){
          Pinv = SM*(PV/100)
        }else{
          Pinv = TSM*(PV/100)
        }
        
        # Cumulative mass at bottom of each interval in kg m-2
        CPM = cumsum(Pinv)
        
        P_fun = splinefun(c(0,CSM),c(0,CPM),method="monoH.FC")
        
        out[i,address] = P_fun(mass_LB) - P_fun(mass_UB)
        
      }else if(quantity == "mass_weighted_avg"){
        
        # obtain weights
        SM_cen = ifelse(CSM < mass_LB & (CSM - SM) > mass_UB, SM, 0)
        # find lower interval that is bisected by the soil mass queried
        cutpoint_LB = CSM >= mass_LB & (CSM-SM) < mass_LB
        cutpoint_UB = CSM >= mass_UB & (CSM-SM) < mass_UB
        
        # get mass that falls above the query point
        SM_cen[cutpoint_LB] = mass_LB - (CSM-SM)[cutpoint_LB]
        SM_cen[cutpoint_UB] = (CSM)[cutpoint_UB] - mass_UB
        
        # obtain weights
        SM_wts = SM_cen/sum(SM_cen)
        
        # weighted average
        out[i,address] = sum(PV*SM_wts,na.rm=na_rm)
        
      }else if(quantity == "C_mass_weighted_avg"){
        
        OC = DS[,"pctOC"][order(DS$LD)]
        Cinv = TSM*(OC/100)
        
        # Cumulative C mass at bottom of each interval in kg m-2
        CCM = cumsum(Cinv)
        
        C_fun = splinefun(c(0,CSM),c(0,CCM),method="monoH.FC")
        
        Cinv_cen = ifelse(CSM < mass_LB & (CSM - SM) > mass_UB, Cinv, 0) 
        cutpoint_LB = CSM >= mass_LB & (CSM-SM) < mass_LB
        cutpoint_UB = CSM >= mass_UB & (CSM-SM) < mass_UB
        
        Cinv_cen[cutpoint_LB] = C_fun(mass_LB) - C_fun((CSM-SM)[cutpoint_LB])
        Cinv_cen[cutpoint_UB] = C_fun((CSM)[cutpoint_UB]) - C_fun(mass_UB)
        
        Cinv_wts = Cinv_cen/sum(Cinv_cen)

        out[i,address] = sum(PV*Cinv_wts,na.rm=na_rm)
      }
      
      if(max(CSM)<mass_LB){out[i,address] =NA}
    }
  }
  colnames(out)[6:ncol(out)] = shortnames
  return(out)
}