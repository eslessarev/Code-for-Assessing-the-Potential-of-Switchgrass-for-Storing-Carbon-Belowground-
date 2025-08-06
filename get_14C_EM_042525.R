# get_14C_EM
# Eric Slessarev
# Deeply Rooted
# 5/5/25

# get_14C_EM()
# function to get the 14C value of switchgrass derived SOC
# uses a one pool model from soilR

# inputs: site_pts, a data frame with sites and time of switchgrass establishment

# outputs: site_pts is returned with new columns, 14C values assuming a fast (1 year) or slow (10 year) half life

get_14C_EM = function(site_pts){

    for(i in 1:nrow(site_pts)){
      tplant = site_pts$established[i]
      tsamp = site_pts$sampled[i]
      
      # Simulate Delta14C of switchgrass-derived SOC 
      # Use a one-pool 14C model
      
      library(SoilR)
      
      #=================================================================================
      # Model inputs
      
      # Create atmospheric Delta14CO2 time series
      
      # Extend to 2019 assuming a 5 permil annual decline (Hua et al. 2013) 
      C14Atm_extension = data.frame(YEAR=2011:2019,Atmosphere=33.3-5*1:9)
      
      # Extended time series
      C14Atm_NH_ex = rbind(C14Atm_NH,C14Atm_extension)
      
      # Vector of years to run model (from switchgrass establishment to sampling year)
      years = seq(tplant,tsamp,by=0.1)
      
      # Define arbitrary litter input (simulated isotope results are insensitive to this value)
      LitterInput = 1
      
      #=================================================================================
      # One-pool models
      
      # Decomposition rate extreme: slow
      Ex_k0 = OnepModel14(t=years, k=log(2)/10,C0=0,
                                F0=0,In=LitterInput,inputFc=C14Atm_NH_ex, lag=0)
      C14_k0 = getF14(Ex_k0)
      
      # Decomposition rate extreme: fast
      Ex_kln2=OnepModel14(t=years, k=log(2),C0=0,
                                F0=0,In=LitterInput,inputFc=C14Atm_NH_ex, lag=0)
      C14_kln2=getF14(Ex_kln2)
      
      # End point values for 14C under both cases
      # SG_fast = lower bound for 14C end member (fast decomposition) 
      # SG_slow = upper bound for 14C end member (slow decomposition) 
      SG_fast = C14_kln2[length(C14_kln2)] 
      SG_slow = C14_k0[length(C14_k0)] 
      site_pts$SG_slow[i] = SG_slow
      site_pts$SG_fast[i] = SG_fast
    }
    
   
    
  return(site_pts)
}
  


