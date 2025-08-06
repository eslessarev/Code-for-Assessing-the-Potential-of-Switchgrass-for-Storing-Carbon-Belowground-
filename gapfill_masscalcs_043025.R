# gapfill_masscalcs
# Eric Slessarev
# 4/30/25

# this script performs some preparatory calculations before ESM analysis
# (1) gap fill a few missing values
# (2) get cumulative masses of roots, SOC, root C and fine (mineral) soil mass
# (3) estimate empirical D95, depth at which 95% of roots were encountered

#==============================================================================================
# gap filling

# gap fill first root sample at TX: set to mean of non-missing samples

# root mass inventory (kg m-2)
DR_dat$Rinv_gf = DR_dat$Rinv
mean_TX_DR_Rinv = mean(DR_dat$Rinv[DR_dat$site=="TX"&DR_dat$cover=="DR"&DR_dat$UD==0],na.rm=T)
DR_dat$Rinv_gf[grepl("217",DR_dat$SID)] = mean_TX_DR_Rinv

# root weight percentage
DR_dat$Rpct_gf = DR_dat$Rpct
mean_TX_DR_Rpct = mean(DR_dat$Rpct[DR_dat$site=="TX"&DR_dat$cover=="DR"&DR_dat$UD==0],na.rm=T)
DR_dat$Rpct_gf[grepl("217",DR_dat$SID)] = mean_TX_DR_Rpct

# gap fill root %C data: use global mean to fill all NAs
DR_dat$RootCpct_gf = DR_dat$RootCpct
DR_dat$RootCpct_gf[is.na(DR_dat$RootCpct_gf)] = mean(DR_dat$RootCpct,na.rm=T)

# Root C inventory
DR_dat$RCinv_gf = DR_dat$Rinv_gf*DR_dat$RootCpct_gf/100

# % root C in <2mm soil fraction
DR_dat$RCpct_gf = DR_dat$Rpct_gf*DR_dat$RootCpct_gf/100

# % root + SOC in < 2mm soil fraction
DR_dat$TOCpct_gf = DR_dat$RCpct_gf  + DR_dat$pctOC


#==============================================================================================
# Stock cumulation calculations 

# calculate mineral fraction
min_frac = 1 - 2*DR_dat$pctOC/100
min_frac[is.na(min_frac)] = 1

# calculate fine soil mass inventory (kg m-2), mineral component only
DR_dat$FSM_min = min_frac*DR_dat$FSM_tot 

# define function to obtain cumulative mass of an inventory on a core by core basis
cumulate_by_core = function(quantity,ds=DR_dat){
  coreIDs = unique(ds$coreID)
  ov = rep(NA,nrow(ds))
  for(i in 1:length(coreIDs)){
    cblock = ds[ds$coreID==coreIDs[i],]
    cblock = cblock[order(cblock$depth_interval),]
    rv = cblock[,quantity]
    cumul = cumsum(rv)
    ov[ds$SID%in%cblock$SID] = cumul[match(ds$SID[ds$SID%in%cblock$SID],cblock$SID)]
  }
  return(ov)
}

# cumulative carbon mass (kg m-2)
DR_dat$CCM = cumulate_by_core("Cinv")

# cumulative root mass (kg m-2)
DR_dat$CRM = cumulate_by_core("Rinv_gf")

# cumulative root C mass (kg m-2)
DR_dat$CRCM = cumulate_by_core("RCinv_gf")

# cumulative <2mm soil mass (kg m-2)
DR_dat$CSM = cumulate_by_core("FSM_min")


#==============================================================================================
# rooting distribution calculations

# obtain cumulative root mass for whole core
core_CRM = aggregate(DR_dat$CRM,list(coreID = DR_dat$coreID),max,na.rm=T)
DR_dat$CRM_tot = core_CRM$x[match(DR_dat$coreID,core_CRM$coreID)]

# fraction of whole core root mass in each interval
DR_dat$CRMR = DR_dat$CRM/DR_dat$CRM_tot

# set equal to 1 when there are no roots (no roots = 100% shallow)
DR_dat$CRMR[DR_dat$CRM_tot==0] = 1

# define function for getting empirical D95, depth at which 95% of roots were encountered
obtain_D95 = function(ds){
  coreIDs = unique(ds$coreID)
  ov = rep(NA,nrow(ds))
  for(i in 1:length(coreIDs)){
    cblock = ds[ds$coreID==coreIDs[i],]
    cblock = cblock[order(cblock$depth_interval),]
    if(min(cblock$CRMR,na.rm=T)<0.95){
      ov[ds$SID%in%cblock$SID] = approx(cblock$CRMR,cblock$LD,0.95,ties="ordered")$y
    }else{
      ov[ds$SID%in%cblock$SID] = 0
    }
  }
  return(ov)
}

# get interpolated depth at which 95% of the (observed) roots were encountered
DR_dat$D95_obs = obtain_D95(DR_dat)




# end


