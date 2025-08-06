# resampling_functions
# Eric Slessarev
# Deeply Rooted
# 5/5/25

# code for bootstrapping analysis
# this code is customized for mass-aggregated summary tables
# each row is a soil core
# this is not general purpose code!


# resample_cores()
# This function takes a list of sites and performs bootstrapping on the cores within each site
# the sample size under each vegetation type is maintained (n=3): cores are resampled within each type
# when cores were paired or blocked, pairs are resampled with replacement
# for each property in "properties" the corresponding calculation in "calcs" is performed at a site level
# cores within each site/veg type are mean summarized, with the na.rm policy applied
# the output is a data frame with each site as a row and the properties / calculations as columns
# bootstrapping can also be disabled, in which case the function will simply return site means
# to fully bootstrap sites must also be resampled with replacement

# inputs: 

# ds = dataset to be resampled, a data frame with soil cores as rows and properties as columns 
#      In practice this code will only work for mass-aggregated data with the right column names
# sites = character vector of sites
# props = character vector, each string is a soil property to be summarized
# calcs = character vector, each string is a calculation to be performed on the corresponding soil property
# na.rm = omit NAs? (T/F) 
# boot = bootstrap requested? (T/F)

# outputs: a data frame with one row per site and one column per prop/calc

resample_cores = function(ds,sites,props,calcs,na.rm,boot){
  
  # apply spatial paring to cores
  ds$pair = rep(NA,nrow(ds))
  
  # the pairs are manually assigned. 
  # pairing corresponds to experimental blocks or to spatial pairing (across the fence)
  # not all sites were paired
  # each pair is arbitrarily assigned a number 1-3
  ds$pair[ds$coreID %in% c("TX1","NCP1","KB1","WI1") | ds$coreID %in% c("TX4","NCP4","KB4","WI4")] = 1
  ds$pair[ds$coreID %in% c("TX2","NCP2","KB2","WI2") | ds$coreID %in% c("TX5","NCP5","KB5","WI5")] = 2
  ds$pair[ds$coreID %in% c("TX3","NCP3","KB3","WI3") | ds$coreID %in% c("TX6","NCP6","KB6","WI6")] = 3
  ds$is_paired = !is.na(ds$pair)
  
  # pre-allocate a data frame for storing results
  site_calcs = data.frame(matrix(NA,length(sites),length(props)))
  
  # perform operations on a site
  
  for(i in 1:length(sites)){
    
    # choose site i
    site = sites[i]
    
    # 14C end member 
    SG_EM1 = ds$SG_fast[ds$site==site]
    SG_EM2 = ds$SG_slow[ds$site==site]
    SG_EM = mean((SG_EM1 + SG_EM2)/2)
    
    # data from site i
    site_DT = ds[ds$site==site,]
    
    # is site paired?
    paired = mean(site_DT$is_paired)
    
    # produce a random resample
    if(boot){
      if(paired){
        
        # if paired, randomly sample pairs with replacement (create indexing vector)
        cores = merge(site_DT,data.frame(pair=sample(unique(site_DT$pair),3,replace=T)))[,"coreID"]
        
      }else{
        
        # if not paired, randomly sample cores in each vegetation type with replacement (create indexing vector)
        cores = c(sample(site_DT$coreID[site_DT$cover=="DR"],replace=T),
                  sample(site_DT$coreID[site_DT$cover=="SR"],replace=T))
      }
      
      # use core index vector to resample the data 
      rs_DT = ds[match(cores,ds$coreID),]
    }else{
      
      # if bootstrapping not requested do not resample
      rs_DT = site_DT
    }
    
    # get means in each vegetation type
    mu_DT = aggregate(rs_DT[,colnames(rs_DT)%in% props],list(rs_DT$cover),mean,na.rm=na.rm)
    
    # get mean silt + clay content
    slcl = mean(rs_DT$slcl)
    
    # perform calculations property by property
    
    # vector for 
    D_DT =  rep(NA,length(props))
    for(p in 1:length(props)){
      
      # the mean property under switchgrass
      DR_DT = c(t(mu_DT[mu_DT$Group.1=="DR",props[p]]))
      
      # the mean property under row crops
      SR_DT = c(t(mu_DT[mu_DT$Group.1=="SR",props[p]]))
      
      # evaluate expression for requested calculation on property p
      D_DT[p] = eval(parse(text=calcs[p]))
    }
    
    # fill in row with claulated value
    site_calcs[i,] = D_DT
  }
  
  # create variable name
  vnames = paste(props,calcs,sep="_")
  colnames(site_calcs) = vnames
  
  return(site_calcs)
}



# boot_sites()
# function to resample sites

# three components:

# (1) this is the "outer" bootstrapping operation for obtaining CIs nonparametrically
# first, sites are resampled with replacement
# then, for each random draw of sites, cores within each vegetation type are resampled with replacement
# both mean and median values acorss sites are calculated.
# nsim governs the number of bootstrap replicates
# output is a data frame which rows corresponding to replicates and columns corresponding to props/calcs

# (2) this function also performs correlation analysis
# cor 1 is a vector of indices of biogeochemical response variables of interest
# cor 2 is a vector of indices of environmental variables

# (3) finally, this function can perform sampling for permutation testing

# inputs:

# sites = character vector of sites
# props = character vector, each string is a soil property to be summarized
# calcs = character vector, each string is a calculation to be performed on the corresponding soil property
# cor1 = indices of variables for correlation analysis, such as carbon and root stocks
# cor2 = indices of environmental variables
# na.rm = omit NAs? (T/F) 
# boot = bootstrap requested? (T/F)
# ss = sample size (defaults to number of sites)
# permute = do permutation for correlation analysis? (T/F)

# outputs:
# a data frame with nsim rows, a mean and a median column for each prop/calc, and a column for each correlation
# each row is a random resample of the data



boot_sites = function(sites,nsim,ds,props,calcs,cor1,cor2,na.rm=T,boot=T,ss=length(sites),permute=F){
  
  # preallocate matrices for storing across-site means, medians, and correlation coefficients
  mean_tab = matrix(NA,nsim,length(props))
  med_tab = matrix(NA,nsim,length(props))
  cor_tab = matrix(NA,nsim,length(cor1)*length(cor2))
  
  # iterate through nsim bootstrap replicates
  for(i in 1:nsim){
    
    # s_sites is a random sample of sites, with replacement
    # samples size = ss (defaults to length(sites))
    s_sites = sample(sites,ss,replace=T)
    
    # apply the resample_cores function to the list of sites
    # this bootstraps the cores within site, applying pairing as appropriate
    # returns a data frame with one row per site and one column per property/calculation
    site_calcs = resample_cores(ds,sites=s_sites,props,calcs,na.rm,boot)
    
    # use apply() to get the mean and median value for each property/calculation
    mean_pars = apply(site_calcs,2,mean)
    med_pars = apply(site_calcs,2,median)
    
    # bootstrap correlation statistics
    # preallocate for correlation analysis
    full_cor = rep(NA,length(cor1)*length(cor2))
    cornames = NULL
    vnames = paste(props,calcs,sep="_")
    
    # run correlation analysis if cor1 and cor2 are supplied
    if(!is.null(cor1) & !is.null(cor2)){
      for(j in 1:length(cor1)){
        for(k in 1:length(cor2)){
          
          # if permutation is requested randomly reshuffle one of the two variables
          if(permute){
            site_calcs[,c(cor1[j])] = sample(site_calcs[,c(cor1[j])],replace=F)
          }
          
          # obtain spearman's rho for each combination of variables in cor1 and cor2 
          full_cor[(j-1)*length(cor2)+k] = cor(site_calcs[,c(cor1[j],cor2[k])],method="spearman")[1,2]
          
          # construct variable name for storing results
          cornames = c(cornames,paste("cor",vnames[cor1[j]],vnames[cor2[k]],sep="_"))
          
        }
      }
    }
    
    # store results
    mean_tab[i,] = mean_pars
    med_tab[i,] = med_pars
    cor_tab[i,] = full_cor
  }
  
  # append results
  sims = data.frame(mean_tab,med_tab,cor_tab)
  
  # add column names
  colnames(sims) = c(paste("mean",vnames,sep="_"),paste("median",vnames,sep="_"),cornames)
  
  # return matrix with simulation results (nrow = nsim)
  return(sims)
}

