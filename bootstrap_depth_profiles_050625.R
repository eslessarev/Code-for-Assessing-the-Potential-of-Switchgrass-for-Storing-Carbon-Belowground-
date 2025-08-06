# bootstrap_depth_profiles
# Eric Slessarev
# Deeply Rooted
# 4/30/25

# this script performs the following tasks:
# (1) taking DR_dat as an input, applies mass aggregation code to get stocks at the following mass intervals:
#     0-420 kg m-2
#     420-840 kg m-2
#     840-1400 kg m-2
#     0-1400 kg m-2
# (2) site level data are merged with mass-aggregated data
# (3) site-level correction for silt and clay content is applied
# (4) bootstrapping routine is applied
# (5) confidence intervals, rho statistics, and a few p values are computed

# bootstrapping is done manually using home-brewed functions
# the procedure is nested / blocked, so too complicated for boot()

# load libraries
library(coxed)

# load dataset
setwd("~")
DR_dat = read.csv("DR_layers.csv")
DR_sites = read.csv("DR_sites.csv")

# source sub-scripts
source("~/get_14C_EM_042525.R")
source("~/gapfill_masscalcs_043025.R")
source("~/mass_aggregate_050625.R")
source("~/resampling_functions_050525.R")

# get 14C end member value for each site (based on time of planting. Uses soilR)
DR_sites = get_14C_EM(DR_sites)

# ESM calculations

# specify input properties, summary approach, and output variable names
properties = c("pctOC","Rpct_gf","RCpct_gf","TOCpct_gf","clay_tot","sand_tot","silt_tot",
               "pH","eCa","eMg","eK","eNa","eAl","ECEC","D95_obs",
               "D14C","d13C","clay_tot","sand_tot","silt_tot")
quantities = c(rep("cumulative_mass",7),
               rep("mass_weighted_avg",8),
               rep("C_mass_weighted_avg",2),rep("mass_weighted_avg",3))
shortnames = c("Cinv","Rinv","RCinv","TOCinv","clay","sand","silt",
               "pH","eCa","eMg","eK","eNa","eAl","ECEC","D95_obs",
               "D14C","d13C","clay_pct","sand_pct","silt_pct")

# aggregate data into cumulative mass bins
DR1400 = mass_aggregate(DR_dat,0,1400,properties=properties,quantities=quantities,shortnames=shortnames)
DR420 = mass_aggregate(DR_dat,0,420,properties=properties,quantities=quantities,shortnames=shortnames)
DR840 = mass_aggregate(DR_dat,0,840,properties=properties,quantities=quantities,shortnames=shortnames)
DR420_840 = mass_aggregate(DR_dat,420,840,properties=properties,quantities=quantities,shortnames=shortnames)
DR840_1400 = mass_aggregate(DR_dat,840,1400,properties=properties,quantities=quantities,shortnames=shortnames)

# append site level data
DR1400 = merge(DR1400,DR_sites,"site")
DR420 = merge(DR420,DR_sites,"site")
DR840 = merge(DR840,DR_sites,"site")
DR420_840 = merge(DR420_840,DR_sites,"site")
DR840_1400 = merge(DR840_1400,DR_sites,"site")

# apply silt and clay correction
apply_slcl_cor = function(ds){
  
  # sum of silt and clay
  ds$slcl = ds$silt + ds$clay
  
  # site level mean silt + clay
  slcl_sitemeans = aggregate(ds$slcl,list(ds$site),mean)
  
  # attach the site mean as a new column to the inputs dataset
  ds$slcl_sitemean = slcl_sitemeans$x[match(ds$site,slcl_sitemeans$Group.1)]
  
  # calculate mass C / mass(silt + clay)
  ds$Cinv_norm = ds$Cinv/ds$slcl
  
  # corrected mass of C, assuming each observation to be the same as the site mean
  ds$Cinv_crt = ds$Cinv_norm*ds$slcl_sitemean
  return(ds)
}

DR1400 = apply_slcl_cor(DR1400)
DR420 = apply_slcl_cor(DR420)
DR840 = apply_slcl_cor(DR840)
DR420_840 = apply_slcl_cor(DR420_840)
DR840_1400 = apply_slcl_cor(DR840_1400)

# list of sites to include (all sites)
Asites = c("RR","ST","PDF","TX","MSU","NCP","NCC","NY","KB","IL","WI","SD")

# character vector: each string is a soil property to be summarized
props=c("Cinv_norm","Cinv","RCinv","TOCinv","D14C","d13C","D95_obs",
        "slcl","slcl","eCa","ECEC","pH","Cinv","MAP","MAT","cultivar","duration",
        "D14C","D95_obs","D95_obs","Cinv","Cinv","RCinv","RCinv","Cinv_crt","Cinv_crt")


# character vector: each string is a calculation to be performed on the corresponding soil property

# DR_DT = switchgrass, SR_DT = row crops, SG_EM = switchgrass 14C end member
calcs=c("(DR_DT-SR_DT)*slcl",rep("DR_DT-SR_DT",7),rep("(DR_DT+SR_DT)/2",9),"(SR_DT - SG_EM)",
        "DR_DT","SR_DT","DR_DT","SR_DT","DR_DT","SR_DT","DR_DT","SR_DT")

# indices of variables for correlation analysis: carbon and root stocks
cor1 = c(1,3)

# environmental variables
cor2 = c(1:17)

# number of random draws
n = 5000

# perform calcs without bootstrapping (raw values for each calc)
Asites_420_raw = resample_cores(DR420,Asites,props,calcs,na.rm=T,boot=F)
Asites_420_840_raw = resample_cores(DR420_840,Asites,props,calcs,na.rm=T,boot=F)
Asites_840_1400_raw = resample_cores(DR840_1400,Asites,props,calcs,na.rm=T,boot=F)
Asites_1400_raw = resample_cores(DR1400,Asites,props,calcs,na.rm=T,boot=F)

# run bootstrapping simulations

cat("bootstrapping 0-420 cm data\n\n")
Asites_420_sims = boot_sites(Asites,n,DR420,props,calcs,cor1,cor2)
cat("bootstrapping 420-840 cm data\n\n")
Asites_420_840_sims = boot_sites(Asites,n,DR420_840,props,calcs,cor1,cor2)
cat("bootstrapping 840-1400 cm data\n\n")
Asites_840_1400_sims = boot_sites(Asites,n,DR840_1400,props,calcs,cor1,cor2)
cat("bootstrapping 0-1400 cm data\n\n")
Asites_1400_sims = boot_sites(Asites,n,DR1400,props,calcs,cor1,cor2)

# run permutation test 
cat("permuting 0-1400 cm data\n\n")
Asites_1400_perm = boot_sites(Asites,n,DR1400,props,calcs,1,5,boot=F,permute=T)

# append_TOC_cor
# it is easier to calculate and append total below ground C after the bootstrapping
# the bootstrapping code can't handle multi-component variables this complex
# TOC corrected = texture corrected SOC plus root biomass C
append_TOC_cor = function(ds,boot=T){
  if(boot){
    ds = cbind(ds$`mean_Cinv_norm_(DR_DT-SR_DT)*slcl` + ds$`mean_RCinv_DR_DT-SR_DT`,ds)
  }else{
    ds = cbind(ds$`Cinv_norm_(DR_DT-SR_DT)*slcl` + ds$`RCinv_DR_DT-SR_DT`,ds)
  }

  return(ds)
}

# append TOC_cor to bootstrap replicates 
Asites_420_sims = append_TOC_cor(Asites_420_sims)
Asites_420_840_sims = append_TOC_cor(Asites_420_840_sims)
Asites_840_1400_sims = append_TOC_cor(Asites_840_1400_sims)
Asites_1400_sims = append_TOC_cor(Asites_1400_sims)

# append TOC_cor to raw data (not bootstrapped)
Asites_420_raw = append_TOC_cor(Asites_420_raw,boot=F)
Asites_420_840_raw = append_TOC_cor(Asites_420_840_raw,boot=F)
Asites_840_1400_raw = append_TOC_cor(Asites_840_1400_raw,boot=F)
Asites_1400_raw = append_TOC_cor(Asites_1400_raw,boot=F)

# wrapper function for getting BCA confidence intervals
bca_dropna = function(x,conflvl){bca(x[!is.na(x)],conflvl)}

# get BCA confidence intervals from bootstrap replicates
Asites_420_cis = t(apply(Asites_420_sims,2,bca_dropna,c(0.95)))
Asites_420_840_cis = t(apply(Asites_420_840_sims,2,bca_dropna,c(0.95)))
Asites_840_1400_cis = t(apply(Asites_840_1400_sims,2,bca_dropna,c(0.95)))
Asites_1400_cis = t(apply(Asites_1400_sims,2,bca_dropna,c(0.95)))

# get permutation test value for the one correlation that looks significant
rho_obs_14C = cor(Asites_1400_raw$`Cinv_norm_(DR_DT-SR_DT)*slcl`,Asites_1400_raw$`D14C_DR_DT-SR_DT`,method="spearman")

# number of correlations evaluated
n_test =  24 

# Bonferoni correction
p_adj = (sum(Asites_1400_perm$`cor_Cinv_norm_(DR_DT-SR_DT)*slcl_D14C_DR_DT-SR_DT`>rho_obs_14C)+1)/(n+1)*n_test

# paired t test for "priming" effect
t.test(-Asites_1400_raw[,6]/Asites_1400_raw[,19],Asites_1400_raw[,2]/Asites_1400_raw[,26],paired=T)


