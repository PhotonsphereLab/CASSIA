data.direct <- "~/Documents/CASSIA/data"

######
## ratios_p
######

ratios_p <- data.frame(matrix(nrow = 9, ncol = 2))
names(ratios_p) <- c("Hyde", "Lettosuo")
# Lettosuo: The multiplier between a cylinder (with diam=D0, height=h0) and the total biomass of stem, coarse roots and branches
ratios_p[1,] <- c(0.6, 0.6, 0.55) # form_factor
# Lettosuo: Helmisaari et al. 2006 Tree physiology -> 2.0 for VT, 3.8 for MT, 5.7 for OMT. Very nice curve for needles / fine roots vs. fine root N %
# leads now to ~ 100 gC m-2 (roots < 2 mm) but ressult lower than in Leppälammi-Kujansuu et al. (2013, Plant Soil) where they found ca 225 gC m-2 (roots < 2 mm) in control and 300-350 in fertilized
# ca 225 gC m-2 (roots < 2 mm) in control and 300-350 in fertilized (Leppälammi-Kujansuu et al. 2013, Plant Soil)
ratios_p[2,] <- c(NA,1/2.9) # needle_fineroot_ratio
# depends on tree size, specicies and site
ratios_p[3,] <- c(0.8, 0.8, 0.8) # sapwood.share
ratios_p[4,] <- c(4.3, 1, 2.6) # height_growth_coefficient repeated value, Variö: leader shoot length / average measurement shoot length (average over years)
ratios_p[5,] <- c(1.6, 1, 0.8) # diameter_growth_coefficient repeated value
ratios_p[6,] <- c(5.5, 1.28, NA) # height_growth_coefficient repeated value max if growth decreases
ratios_p[7,] <- c(3.8, 0.88, NA) # height_growth_coefficient repeated value min if growth decreases
ratios_p[8,] <- c(1.9, 1.19, NA) # diameter_growth_coefficient repeated value max if growth decreases
ratios_p[9,] <- c(1.5, 0.94, NA) # diameter_growth_coefficient repeated value min if growth decreases
row.names(ratios_p) <- c("form_factor", "needle_fineroot_ratio", "sapwood.share",
                       "height_growth_coefficient", "diameter_growth_coefficient",
                       "height_growth_coefficient_max", "height_growth_coefficient_min",
                       "diameter_growth_coefficient_max", "diameter_growth_coefficient_min")
save(ratios_p, file = paste0(data.direct, "/ratios_p.RData"))

######
## GPP approximations - same for both sites, but GPP ref is the vairable name for Lettosuo
######

# The GPP sum in previous July-August (1996-2019 as modelling years are 1997-2020) to be used in LS-estimation. (g C / m2)(sum of the two months) NOTE! 1996 is missing, thus the value is app. the mean of all time
GPP_previous_sum <- cbind(1997:2020, c(460, 497.1, 431.3, 410.3, 451.6, 473.7, 453.4, 437.3, 448.0, 436.3, 397.0, 461.4, 420.4, 500.7, 476.2, 518.1, 529.0, 483.1, 481.3,  494.5,  463.6,  484.4, 447.9, 476.6))
# Daily GPP in 2009 (g C / m2) (1.1. - 31.12.), used in LD-estimation (new cell). E.g. daily average GPP could be used as well.
GPP_ref <- c(0.07,0.06,0.00,0.00,0.00,0.00,0.00,0.00,0.05,0.12,0.04,0.00,0.00,0.12,0.07,0.00,0.00,0.00,0.12,0.00,0.05,0.08,0.00,0.02,0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.06,0.07,0.08,0.12,0.00,0.00,0.02,0.00,0.01,0.00,0.00,0.00,0.10,0.00,0.07,0.01,0.07,0.06,0.20,0.12,0.00,0.00,0.06,0.01,0.00,0.08,0.16,0.14,0.05,0.31,0.16,0.06,0.13,0.19,0.08,0.00,0.02,0.17,0.21,0.36,0.41,0.41,0.24,0.20,0.11,0.45,0.27,0.23,0.15,0.08,0.27,0.11,0.40,0.15,0.28,0.15,0.44,0.21,0.65,0.72,1.19,0.47,1.06,1.62,1.49,1.01,1.42,1.75,1.16,1.39,1.49,1.05,1.14,1.12,1.04,1.17,0.84,1.06,1.95,1.92,1.99,2.84,3.60,3.68,4.06,4.62,4.03,3.87,4.92,3.07,4.45,3.46,5.08,4.48,3.33,5.20,4.21,5.32,4.67,6.14,5.25,6.19,5.73,5.25,4.21,5.26,5.50,7.52,6.48,7.31,7.24,6.67,6.08,8.29,7.06,6.74,6.59,8.83,9.85,6.74,1.89,5.62,6.57,8.35,8.29,8.88,8.53,7.65,8.65,6.79,8.35,4.17,4.97,8.53,9.52,5.66,4.29,9.83,8.57,8.28,9.10,7.66,7.95,8.27,8.19,10.59,10.13,10.29,10.21,9.59,9.61,10.04,8.60,8.77,7.17,4.58,8.78,9.39,7.77,6.32,9.12,9.44,8.34,9.63,9.19,11.36,4.01,10.24,8.99,9.64,9.19,7.23,9.35,10.18,9.72,9.40,9.42,8.00,7.97,8.40,7.90,9.93,9.70,9.77,9.96,9.00,9.50,9.31,8.27,3.40,7.94,8.37,8.37,3.95,6.32,7.10,7.90,7.93,7.72,8.08,6.24,6.27,6.47,3.99,5.82,5.09,4.33,6.66,5.44,2.38,5.53,6.69,4.46,5.98,3.28,5.33,2.86,5.33,5.98,5.28,5.17,3.88,4.95,5.46,3.84,4.77,4.01,3.83,4.84,3.47,2.38,3.53,4.04,3.13,3.51,2.91,3.17,2.80,3.35,3.77,2.41,2.61,1.92,1.59,2.77,1.10,2.60,2.14,2.15,1.34,1.36,1.90,1.24,1.20,0.90,0.68,0.88,0.83,1.23,1.57,0.84,0.82,0.77,0.62,0.32,0.31,0.61,1.13,0.12,0.64,0.17,0.80,0.61,0.47,0.54,0.06,0.20,0.08,0.00,0.00,0.00,0.02,0.00,0.14,0.15,0.18,0.26,0.18,0.16,0.10,0.04,0.40,0.15,0.15,0.18,0.13,0.20,0.09,0.17,0.16,0.03,0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.04,0.03,0.04,0.04,0.00,0.00,0.06,0.00,0.09,0.04,0.00,0.04)

save(GPP_previous_sum, file = paste0(data.direct, "/GPP_previous_sum.RData"))
save(GPP_ref, file = paste0(data.direct, "/GPP_ref.RData"))

######
## parameters_p
######
parameters_p <- data.frame(matrix(nrow = 56, ncol = 3))
names(parameters_p) <- c("Hyde", "Lettosuo", "Väriö")
#### Respiration
# Needles Q10
parameters_p[1,] <- c(1.898,1.898,1.898)  # Q10.N
# Needles R0
parameters_p[2,] <- c(0.00267, 0.0020, 0.004005) # Rm.N
# Wood (stem + brances + transport roots) Q10
parameters_p[3,] <- c(1.74788, 1.74788, 1.74788) # Q10.S
# Wood (stem + brances + transport roots) R0
parameters_p[4,] <- c(5.5576 * 10^-5, 5.5576 * 10^-5, 0.000083364) # Rm.S
# Fine roots Q10
parameters_p[5,] <- c(2.5575, 2.9662, 2.0244) # Q10.R
# Fine roots R0
parameters_p[6,] <- c(0.00958, 0.0059, 0.00945) # Rm.R

#### Gorwth
# Lettosuo: (as for pine, needs to be changed!)
# root growth beginning
parameters_p[7,] <- c(-2.5, -2.5, -3) # sR0
# root growth cessation
parameters_p[8,] <- c(30, 30, 25) # sRc

#### Mycorrhiza
# Hyde: 0.3, backed out from Hyde_daily_original (its mycorrhiza_daily = P * 0.3
# exactly, every day checked) - the value here had drifted to 0.1, which was
# silently starving mycorrhiza allocation and inflating starch. Lettosuo/Väriö
# have no equivalent reference run to check against, so left at 0.1.
parameters_p[9,] <- c(0.3, 0.1, 0.1) # growth.myco
# years
# Lettosuo: years, control site, 0.92 warmed, fertilized, irrigated - depends on nutrient availability, soil temperature etc. (Leppälammi-Kujansuu et al. 2014, Plant and soil) -affects probably also root mass!
parameters_p[10,] <- c(1.7, 2.01, 2) # root.lifetime

#### Shoots
# Lettosuo: parameters_p from 2015 and 2016, temperature sum calculated from 1.1.
# Hyde: parameters_p from 2008, temperature sum calculated from 1.1.
parameters_p[11,] <- c(10, 10, 10) # HH0
parameters_p[12,] <- c(-1.359200388, -4.12008, -1.44) # sH0
parameters_p[13,] <- parameters_p[14,] <- c(8.226401284, 8.226401284, 9.0) # LH, LH0
parameters_p[15,] <- c(14.59636279, 12.8328, 10.0) # sHc ## TODO: This value will change if the divers are set to specific values

#### Needles
# Lettosuo: parameters_p from 2015 and 2016
# Hyde: parameters_p from 2008
parameters_p[16,] <- c(-8.37584, -3.56589, -5.6) # sN0
parameters_p[17,] <- parameters_p[18,] <- c(1.849493, 1.849493, 3.5) # LN, LN0 n_lenght/(0.5*sNc)
parameters_p[19,] <- c(5.263883, 7.60671, 4.327) # sNc ## TODO: This value will change if the divers are set to specific values
parameters_p[20,] <- c(1, 1, 1) # HN0, initial needle lenght mm

#### Diameter
# Lettosuo: parameters_p from 2007, 2008 and 2009, L not correct!
parameters_p[21,] <- c(-3.724083738, -3.5, -2.434161213) # sD0.Trad
# Hyde LD0 (2026-11-27 investigation, restored to its original value):
# checked against Schiestl-Aalto et al. (2015) Table 2 (L_D0 = 1.793
# cells/day) and briefly changed to that, but Schiestl-Aalto et al.
# (2019) Table 3 explicitly revises L_D0 down to 1.3, re-calibrated
# against real measured growth from the SAME site, 2011-2015 (overlapping
# d_increment's own 2010-2015 core-drilling window), as more reliable
# than the 2015 value. The original 1.293443902 here already matches that
# later, more validated 2019 calibration (to more decimal places than
# the paper itself reports) - not the superseded 2015 one - so restored
# as-is rather than rounded to the paper's "1.3".
parameters_p[22,] <- parameters_p[23,] <- c(1.293443902, 1.9, 2.9) # LD, LD0
# sDc = S_D^c ("secondary growth cessation"), Schiestl-Aalto et al. (2015)
# Table 2 - the development-stage threshold at which cambial growth stops
# (also sets the peak/width of the secondary-growth response function f_D,
# their Eqn 17). Fit per site from 2009 microcore tracheid-count data
# (Excel Solver, GRG Nonlinear, MSE-minimised, storage assumed non-limiting
# i.e. k=1 during the fit) - a data fit, not an independent measurement.
parameters_p[24,] <- c(5.077004992, 5.2, 4.093829285) # sDc ## TODO: This value will change if the divers are set to specific values
parameters_p[25,] <- c(NA, 8.8, NA) # sDc.T.count

# Lettosuo: Duration parameters_p, determined with year 2009 data C:/LocalData/schiestl/CASSIA/CASSIA_spruce/shoot_measurements/kaikki.xlsx
# duration of early wood cell enlargement,
parameters_p[26,] <- c(10.68685877, 5.5, 10.25174759) # tau.Ee
# duration of late wood cell enlargement
parameters_p[27,] <- c(8.789131263, 4.8, 4.510400352) # tau.El
# duration of early wood cell wall formation
parameters_p[28,] <- c(25.29448857, 17.8, 51.60724145) # tau.We
# duration of late wood cell wall formation
parameters_p[29,] <- c(35.12148687, 19.2, 17.76015932) # tau.Wl

# GPP effect on the daily value of parameter LD
parameters_p[30,] <- c(5, 5, 5) # tau.GPP
# Division to early wood and late wood
# Lettosuo: Probably varies with site fertility (Lundgren et al. 2004 Cell Wall thickness and tangential and radial... Silva Fennica). Check late wood shares also from Jyske et al. 2008 Silva Fennica: Wood density within Norway spruce stems, latewood share should be 12-22 % (high in outer rings)
parameters_p[31,] <- c(1.95, 1.8, 1.95) # Uggla

#### Buds
# Bud growth begins at 20.6.
parameters_p[32,] <- c(171, 171, 181) # sB0
parameters_p[33,] <- c(85, 85, 60) # sBc
parameters_p[34,] <- c(0.005, 0.005, 0.003) # LB

#### Xylogenesis
#### Cell diameters
# early wood cell diameter Havimo, M. et al. 2008, Silva Fennica (32.4 in Saren et al. 2001: Structural variation of tracheid... Journal of structural biology)
parameters_p[35,]<-c(35.7*10^-6, 32.1*10^-6, 30*10^-6) # cell.d.ew
# late wood cell diameter Havimo, M. et al. 2008, Silva Fennica
parameters_p[36,]<-c(24.2*10^-6, 27.5*10^-6, 20*10^-6) # cell.d.lw
# cell length of early wood (m) (M?kinen et al. 2008)   # Average of measured, varies between rings - may vary between provenances. (3.1 in Saren et al. 2001: Structural variation of tracheid... Journal of structural biology)
parameters_p[37,]<- c(2.59*10^-3, 2.89*10^-3, 2.59*10^-3) # cell.l.ew
# cell length of late wood (m) (M?kinen et al. 2008)   # Average of measured, varies between rings - may vary between provenances.
parameters_p[38,]<- c(2.73*10^-3, 2.97*10^-3, 2.73*10^-3) # cell.l.lw

# kg C m-3 , 1500/1114kg m-3, Relationships between the intra-ring wood density assessed by X-ray densitometry and optical anatomical measurements in conifers. Consequences for the cell wall apparent density determination
parameters_p[39,]<- c(114/2, 1140/2, 1114/2) # cell.wall.density.ew
# kg C m-3 , 1500/1114kg m-3, Relationships between the intra-ring wood density assessed by X-ray densitometry and optical anatomical measurements in conifers. Consequences for the cell wall apparent density determination
parameters_p[40,]<-c(114/2, 1360/2, 1114/2) 	# cell.wall.density.lw

# TODO: cell.wall.desity is only defined for all in pine

# Havimo, M. et al. 2008, Silva Fennica (3.1 in Saren et al. 2001: Structural variation of tracheid... Journal of structural biology)
parameters_p[41,]<-c(2.61*10^-6,3.1*10^-6,2.61*10^-6) # wall.thickness.ew
# Havimo, M. et al. 2008, Silva Fennica
parameters_p[42,]<-c(5.23*10^-6,3.88*10^-6,5.23*10^-6) # wall.thickness.lw

# Comes from cell volume / tauE
# this is part of the equations for pine, should check this for spruce as well
parameters_p[43,] <- c(NA, 5.49*10^-13, NA) # cell.volume.growth.per.day.ew
# Comes from cell volume / tauE
parameters_p[44,] <- c(NA,4.62*10^-13, NA)  # cell.volume.growth.per.day.lw

parameters_p[45,] <- c(400, 400, 400)	# kg m-3, Scots pine, density_tree # TODO: this should be in common!
parameters_p[46,] <- c(0.5, 0.5, 0.5)	# kg kg-1, carbon_share # TODO: this should be in common!

parameters_p[47,] <- c(0.175, 0.175, 0.154) # D0, diameter in the beginning (m)	(Hyy and Lsuo 2015, Väriö 2001)
parameters_p[48,] <- c(17.9, 17.9, 9.5) #h0, height in the beginning (m)
# Hyde: needles stay alive for three years - Schiestl-Aalto, Ryhti, Mäkelä,
# Peltoniemi, Bäck & Kulmala (2019, Frontiers in Forests and Global Change),
# p.4: "Needle longevity at our site is 3 years" (from litter measurements
# at Hyytiälä); matches the unfootnoted z = 3 yr in Schiestl-Aalto et al.
# (2015) Table 3.
# Lettosuo: Helmisaari et al. 2006 Tree physiology -> 2.0 for VT, 3.8 for MT, 5.7 for OMT. Very nice curve for needles / fine roots vs. fine root N %
# leads now to ~ 100 gC m-2 (roots < 2 mm) but result lower than in Leppälammi-Kujansuu et al. (2013, Plant Soil) where they found ca 225 gC m-2 (roots < 2 mm) in control and 300-350 in fertilized
# ca 225 gC m-2 (roots < 2 mm) in control and 300-350 in fertilized (Leppälammi-Kujansuu et al. 2013, Plant Soil)
parameters_p[49,] <- c(3, 5, 5) # n_age, needles stay alive for X years
# average needle length between years, mm
parameters_p[50,] <- c(34.241, 13, 39.2) # n_lenght, needle length is on average
# average length growth (with trend removed)
parameters_p[51,] <- c(309.0938, 309.0938, 120.00) # h_increment, mean height increment (for Väriö 2010-2015)
# m2 kg-1 ICOS 2018, half of total needle area / needle mass
parameters_p[52,] <- c(13, 5.5, 13) # SLA
parameters_p[53,] <- c(0.07446064, NA, 0.02) # LR0

# Repola parameters
parameters_p[54,] <- c(-6.303, NA, NA) # b0_repo
parameters_p[55,] <- c(14.472, NA, NA) # b1_repo
parameters_p[56,] <- c(-3.976, NA, NA) # b2_repo

parameters_p[57,] <- c(0.02, NA, NA) # lower_bound_needles
parameters_p[58,] <- c(0.03, NA, NA) # lower_bound_phloem
parameters_p[59,] <- c(0.05, NA, NA) # lower_bound_roots
parameters_p[60,] <- c(0.03, NA, NA) # lower_bound_xylem_sh
parameters_p[61,] <- c(0.1, NA, NA) # lower_bound_xylem_sh
parameters_p[62,] <- c(3, NA, NA) # tau_emergancy_needles
parameters_p[63,] <- c(3, NA, NA) # tau_emergancy_phloem
parameters_p[64,] <- c(3, NA, NA) # tau_emergancy_roots
parameters_p[65,] <- c(3, NA, NA) # tau_emergancy_xylem_sh
parameters_p[66,] <- c(3, NA, NA) # tau_emergancy_xylem_st

parameters_p[67,] <- c(0.01, NA, NA) # lower_bound_W
parameters_p[68,] <- c(3, NA, NA) # tau_emergancy

parameters_p[69,] <- c(0.109, NA, 0.109) # uk_repo TODO
parameters_p[70,] <- c(0.118, NA, 0.118) # eki_repo TODO
parameters_p[71,] <- c(3, NA, NA) # stem_no TODO
parameters_p[72,] <- c(79, NA, NA) # diameter_start_day

parameters_p[73,] <- c(4.5, NA, NA) # If we assume that the growth is around linear before 2001 and the value 15 years before 1998 is taken

# Rows 74-75 (GPP_mean, GPP_initial) were already present in the shipped
# data/parameters_p.RData but missing from this build script - backfilled
# here 2026-11-09 so re-running this script reproduces the real shipped
# data exactly. Values taken from the installed parameters_p as of that
# date; no further provenance recovered beyond that.
parameters_p[74,] <- c(463.8833, NA, NA) # GPP_mean
parameters_p[75,] <- c(481.3, NA, NA) # GPP_initial

# Rows 76-85: pipe-model-family structural-balance correction exponents
# (Makela 1999 eqn 28) and litter-nitrogen parameters, moved here from
# being separate CASSIA_cpp() arguments 2026-11-09 so CASSIA_cpp()'s only
# non-toggle arguments are the big parameter/common/etc. tables (see
# R/CASSIA_cpp.R's @param parameters doc and inst/include/final_parameters.h).
# None of these are independently site-calibrated for Lettosuo/Väriö - see
# each row's own comment for whether the single sourced value is treated
# as Hyde-specific (NA elsewhere, matching this script's existing
# convention for e.g. b0_repo) or as a generic default applied uniformly.
parameters_p[76,] <- c(5, NA, NA) # tau_H - Makela (1999) eqn 28 damping exponent for height_diameter_correction; RSS-fit against real SMEAR height/diameter (1998-2022 Hyde run), see manuscript/paper_plan.Rmd Working Notes
parameters_p[77,] <- c(5, 5, 5) # tau_R - same mechanism for root_leaf_correction; not independently calibrated, defaults to tau_H's value
parameters_p[78,] <- c(5, 5, 5) # tau_N - same mechanism for leaf_mass_correction; not independently calibrated, defaults to tau_H/tau_R's value
parameters_p[79,] <- c(2.163312, NA, NA) # sLc_litter - VESTIGIAL as of 2026-11-10: width of the old fS^2-accumulator/Makela-bell needle litter mechanism, superseded by the skew-normal design (rows 86-88 below, see development_notebooks/leaf_mass_correction.Rmd Sect. 5.1). No longer read by any C++ mechanism, nor by the notebook (its fitting comparison has since been condensed to a static summary); kept purely as a record of what the skew-normal design replaced.
# theta_N_* (rows 80-82, 92-95 below): kg N/kg C, 2026-12-03 - previously mg
# N/g dry mass (the literature's own reporting units), converted here
# (value_mgPerG/1000/carbon_share) so every use site (nitrogen debit,
# litter N, nitrogen_storage()'s capacity check) can multiply directly
# against a kg-C growth/litter amount for kg N, instead of repeating that
# conversion at each call site. carbon_share = 0.5 for all three sites, so
# the conversion factor (/1000/0.5 = *0.002) is the same throughout.
# Live tissue (PhotonsphereLab tree-density-input 99e8e34, 2026-11-29, agreed with the author 2026-11-25;
# re-applied in her units 2026-12-08): theta_N_* are LIVE-tissue N concentrations, used for the growth N
# costs and the N balance (sugar_model.cpp) and as the gross N of litter; retrans_* are resorption fractions
# on a CONCENTRATION basis, so litter N concentration = theta_N_* x (1 - retrans_*). With the litter value
# 4.9 as theta_N_needles and the per-needle resorption 0.73, the resorbed N was removed twice (needle litter
# C:N ~378 instead of the measured ~104, Korhonen et al. 2013 Table 2).
parameters_p[80,] <- c(12, NA, NA) * 0.002 # theta_N_needles - live (green) needle N concentration (12 mg N/g dry mass), measured on site, Palmroth and Hari (2001), as used in Korhonen et al. (2013, Biogeosciences 10:1083-1095, doi:10.5194/bg-10-1083-2013) Table 1
parameters_p[81,] <- c(7.7, NA, NA) * 0.002 # theta_N_roots - fine root N concentration, Helmisaari et al. (2007), Scots pine stand near SMEAR II, quoted in Korhonen et al. (2013) Sect. 4.2 (7.7 mg N/g dry mass)
parameters_p[82,] <- c(42.5, 42.5, 42.5) * 0.002 # theta_N_myco - Hogberg et al. (2021, New Phytologist), via Plant-FATE's nc_myco (42.5 mg N/g dry mass = 0.085 kg N/kg C - matches nc_myco directly, no conversion loss)
parameters_p[83,] <- c(1 - 4.9/12, NA, NA) # retrans_needles - resorption on a concentration basis: 1 - litter/live = 1 - 4.9/12 = 0.592 (needle litter 4.9 mg N/g, Korhonen et al. 2013 Table 2, Hyytiala 2006-2008; live 12 mg N/g, Table 1); litter N = 0.024 x 0.408 = 0.0098 kg N/kg C (C:N ~102, measured ~104)
parameters_p[84,] <- c(0.2, 0.2, 0.2) # retrans_roots - fine-root N concentration decline, control to fully senescent, Wojciechowska et al. (2020, Tree Physiology 40:987-1000), Populus trichocarpa - real measured value, not this site/species, applied generically
parameters_p[85,] <- c(0.0, 0.0, 0.0) # retrans_myco - 0 by default: resorption has no clean biological analogue for a fungal symbiont's own shed tissue

# Rows 86-88 (2026-11-10): needle litter's skew-normal timing, replacing
# sLc_litter/the fS^2-accumulator mechanism above - see
# development_notebooks/leaf_mass_correction.Rmd Sect. 5.1. omega/alpha
# fitted once (multi-start optim(), cumulative-proportion RMSE) against
# 2006-2016 Hyytiala litter-trap data, same procedure already used for
# sLc_litter; xi_offset fitted the same way, 1-D optimize(). Hyde-specific
# (NA elsewhere), matching sLc_litter's own convention - none independently
# calibrated for Lettosuo/Vario.
parameters_p[86,] <- c(83.3, NA, NA) # omega_litter - skew-normal scale (days)
parameters_p[87,] <- c(-25.22, NA, NA) # alpha_litter - skew-normal shape (skewness)
parameters_p[88,] <- c(4.8, NA, NA) # xi_offset_litter - added to the prior year's fS<0.5 crossing day to get this year's skew-normal location (days)

# Row 89 (2026-11-16, REMOVED 2026-12-03): root_turnover_years used to live
# here - introduced as a separate, fittable parameter for
# actual_growth.cpp's root_turnover litter calc, default 3 (Hyde), NA
# elsewhere, because root.lifetime (row 10 above) was at the time only
# read by growth.cpp's dead root_as_Ding = FALSE branch and reusing it
# directly risked an unvalidated value silently changing live output.
# Both parameters represent the same biological quantity (fine-root
# lifespan); root_turnover_years was always a placeholder pending the real
# fit root.lifetime already had (Leppälammi-Kujansuu et al. 2014:
# 1.7/2.01/2 years for Hyde/Lettosuo/Väriö). Merged into root.lifetime
# alone - actual_growth.cpp now reads parameters.root_lifetime for both
# the growth-rate and the litter-turnover role, which also fills in the
# previously-NA Lettosuo/Väriö litter-turnover rates. This row is
# deliberately left vacant rather than renumbering every row below it.

# Row 90 (2026-11-20): d_increment, the ring-width equivalent of
# h_increment (row 51), for growth_proxy_height = FALSE
# (function_structures.h, growth.cpp) - see
# development_notebooks/needle_vigor_signal.Rmd. Hyde value (cols 1-2) is
# the mean annual ring-width increment (mm, single radius) over the same
# 2010-2015 window h_increment uses, from the real increment-core data
# (CASSIA_Calibration/Processed_Data/Core Drilling 2012/2014/2016.txt,
# years 2010-2015 pooled across all three files, N=431, mean=1.1901mm).
# Väriö (col 3) has no equivalent core data on hand yet - placeholder,
# reusing the Hyde value pending a real Väriö-specific fit.
parameters_p[90,] <- c(1.1901, 1.1901, 1.1901) # d_increment, mean ring-width increment (Hyde 2010-2015; Väriö placeholder)
# Live-tissue N concentrations for the growth N costs (2026-11-29; replace literals in sugar_model.cpp,
# which used litter values from Korhonen et al. 2013 Table 2).

# Row 91 (2026-12-03): mycorrhiza_turnover_years - the structural litter/
# death rate of mycorrhiza's standing biomass pool (actual_growth.cpp's
# root_turnover block). Previously mycorrhiza litter reused root.lifetime
# outright, i.e. the fungal partner was assumed to turn over at exactly the
# same rate as fine roots. Meyer et al. (2010), already cited for this in
# the disconnected Mycofon parameter set
# (data-raw/Mycorrhizal_Model_Parameters.R), give TWO readings: extraradical
# mycelium (ERM, the hyphal network - the structure CASSIA's lumped
# "mycorrhiza" pool represents, grown via a direct sugar allocation
# (growth.myco) rather than tracked as colonized root tissue), 10-100 days
# (midpoint 50, used here - matches that same Mycofon set's
# turnover_ERM = 1/50); and fungal MANTLE turnover, 625 days - the
# alternative reading if this pool represented root-associated fungal
# sheath rather than free hyphae. ERM is the structurally correct reading
# for this pool and is what's used.
#
# Note (2026-12-03-04 false start, corrected): this was briefly switched to
# the 625-day MANTLE reading to close a standing-biomass ECM:fine-root
# ratio gap against Wallander et al. (2001, New Phytologist 151(3):
# 753-760)'s observed 1-2 range (also independently close to the disconnected
# Mycofon set's own optimal_root_fungal_biomass_ratio = 0.9,
# data-raw/Mycorrhizal_Model_Parameters.R). That was the wrong fix: the real
# bug was actual_growth.cpp reusing this same structural rate as a
# RELEASE-RATE throttle on mycorrhiza's labile carbon reserve (a different,
# faster-cycling physical quantity than standing structural tissue) -
# confirmed empirically (sweeping growth.myco from 0.3 to 12.4 left realized
# growth completely unchanged at the 50-day reading, since the reserve just
# piled up unconverted under that throttle). Fixed at the actual coupling
# (actual_growth.cpp, 2026-12-04 - the reserve is now the full day's supply,
# not rate-limited by this parameter), which lets growth.myco actually
# govern mycorrhiza's magnitude again - see orchimic/TASKS.md task #9 for
# the resulting ECM:fine-root ratio this now gives at the correct ERM
# reading. Applied uniformly across sites (no site-specific data, same
# convention as theta_N_myco/retrans_myco above).
parameters_p[91,] <- c(50/365.25, 50/365.25, 50/365.25) # mycorrhiza_turnover_years

# Rows 92-95 (2026-12-03): theta_N_bud/wall/height/all - nitrogen_storage()'s
# (sugar_model.cpp) per-organ capacity thresholds, moved out of that
# function's hardcoded switch so they're real, fittable parameters like
# theta_N_needles/roots/myco already are (needles/roots/mycorrhiza now
# reuse those directly instead of a separate number - see nitrogen_storage()).
# kg N/kg C, same conversion as theta_N_needles/roots/myco above - values
# unchanged from the prior hardcoded mg N/g dry mass defaults otherwise.
# theta_N_bud identified 2026-12-03: `bud` is CASSIA's cone/reproductive
# pool (cone_biomass_standing accumulates from it, function_structures.h) -
# 2.1 mg N/g dry mass matches Korhonen et al. (2013, Biogeosciences
# 10:1083-1095) Table 2's "Cones and seeds" litter fraction at Hyytiala
# 2006-2008 exactly (N = 2.1 +/- 0.2 mg N/g dry mass, C:N = 221 +/- 18).
# wall/height/all below: still none independently sourced, applied
# uniformly across sites.
parameters_p[92,] <- c(2.1, 2.1, 2.1) * 0.002 # theta_N_bud (2.1 mg N/g dry mass) - Korhonen et al. (2013) Table 2, "Cones and seeds"
parameters_p[93,] <- c(0.72, 0.72, 0.72) * 0.002 # theta_N_wall - stem wood N concentration (0.72 mg N/g dry mass), Malkonen (1974), as used in Korhonen et al. (2013) Table 1 (live tissue, 99e8e34; was the old hard-coded 4.5)
parameters_p[94,] <- c(0.72, 0.72, 0.72) * 0.002 # theta_N_height - stem wood N concentration (0.72 mg N/g dry mass), Malkonen (1974), as used in Korhonen et al. (2013) Table 1 (live tissue, 99e8e34; was the old hard-coded 4.5)
parameters_p[95,] <- c(4.0, 4.0, 4.0) * 0.002 # theta_N_all (4.0 mg N/g dry mass)

# Rows 96-97 (2026-12-04): sM0/sMc - mycorrhiza's own onset/cessation
# thresholds for growth.cpp's development-stage timing (state.sM/fM),
# an independent copy of sR0/sRc (rows 7-8) rather than mycorrhiza reusing
# root's directly. Set to the same values as sR0/sRc per site for now, so
# there is no behavioural change yet - this is the parameter pair to
# retune (e.g. shift later to get an autumn-peaking window) per orchimic/
# TASKS.md task #9's open seasonality question, without touching root's
# own timing.
parameters_p[96,] <- parameters_p[7,] # sM0
parameters_p[97,] <- parameters_p[8,] # sMc

# Row 98 (2026-12-04): LM0 - mycorrhiza's own potential-growth rate scale
# (growth.cpp: LM = LM0/mycorrhiza_turnover_years, the same construction as
# LR = LR0/root_lifetime), replacing growth.cpp's mycorrhiza ceiling (GM)
# reusing LR directly. LR0 itself (row 53) has no independent literature
# source either (unsourced in this file, like LD0/LN0/LH0 - all originally
# fitted via Excel Solver against real growth data, Schiestl-Aalto et al.
# 2015) - LM0 is fitted the same way, here against the standing ECM:
# fine-root biomass ratio (Wallander et al. 2001's observed 1-2, also close
# to the disconnected Mycofon parameter set's optimal_root_fungal_biomass_
# ratio = 0.9) since no direct growth-rate measurement exists for this pool.
#
# Calibrated by sweeping LM0 on a real Hyde run (root_turnover = TRUE,
# nitrogen_change = TRUE, 2015-2017, mycorrhiza_turnover_years at the ERM
# reading): the system has a real, sensible self-limiting economy, not a
# free dial - myco_allocation (sugar_model.cpp) only credits carbon to
# mycorrhiza while the tree's own needle sugar/starch pool sits above a
# threshold, so a hungrier mycorrhiza (larger LM0) draws that pool down
# faster, closing its own funding window sooner (confirmed: total realized
# growth equals total credit exactly at every LM0 tested, and total credit
# itself shrinks as LM0 rises - 3.17 kg C at LM0=1.5 down to 0 at LM0 >= 3.5,
# where the credit gate stops opening at all). The final-day ECM:fine-root
# ratio peaks around LM0 ~1-1.5 (2.5-3.2, above Wallander's range) and
# crosses into the observed 1-2 band around LM0 2.0-2.5; LM0 = 2 (ratio 1.73
# final-day) is the value used, comfortably inside that range and well clear
# of the credit-collapse edge (~3.5+).
parameters_p[98,] <- c(2, 2, 2) # LM0

# Row 99 (2026-12-04): nitrogen_balance0 - the tree's shared nitrogen_balance
# pool's initial value, moved here from being a bare `nitrogen_balance = 25`
# argument on CASSIA_cpp() itself (R/CASSIA_cpp.R) - every other initial-pool
# value already lives in this table or sperling_p (starch0/sugar0/etc.), this
# was the one exception. Same value (25) applied to all sites, matching the
# single literal default this replaces - no real per-site data exists for
# this either, same convention as several rows above. Confirmed
# (development_notebooks/nitrogen_scenarios.Rmd) that sweeping this value
# alone doesn't meaningfully test anything - nitrogen_uptake() (orchimic/
# TASKS.md task #1) swamps any starting value within about a year regardless
# of where it began - so this is an initial condition, not a useful scenario
# knob; override it the same way as any other parameter (copy parameters_p,
# set parameters_updated["nitrogen_balance0", site] <- x) if needed.
parameters_p[99,] <- c(25, 25, 25) # nitrogen_balance0

# Row 100 (2026-12-06): no_trees - stand density (trees/ha), used only as a
# per-hectare-to-per-stem unit-conversion divisor (growth.cpp/CASSIA.cpp),
# not a dynamic stand-density model (no self-thinning/mortality mechanism
# exists anywhere in this codebase). Moved here from being a bare
# `no_trees = 1010` default on CASSIA_cpp() itself, for the same reason
# nitrogen_balance0 was - the one stand-level initial value not living in
# this table alongside every other site-specific parameter. HF_China's
# previous `if (site == "HF_China") no_trees <- 1044` override is not
# replicated here - `site` was never actually used to select a parameter-
# table column for anything else either (every parameter always reads
# position 1 regardless), so that override was already an inconsistent
# special case; override `no_trees` the same way as any other parameter if
# running that site (no column for it exists in this table at all).
#
# Hyde changed 1010 -> 650 (2026-12-07): cross-checked directly against
# real data - real pine_foliage_biomass_ICOS (kg/ha) divided by real
# LAI_pine_ICOS (both independent smearII_data measurements, no model
# involved) gives leaf_mass/LAI ~= 0.58 (2008-2018); CASSIA's own fixed
# conversion (carbon_share*10000/(SLA*no_trees)) only reproduces that with
# no_trees ~= 663, not 1010 - confirmed via
# development_notebooks/fapar_leaf_area_comparison.Rmd. 650 also sits
# close to real stand density over the same ICOS years (648-748/ha,
# `tree density pine`, smearII_data). A single fixed value, not
# time-varying - this is one average tree with no self-thinning/
# competition modeled, not a population whose density should track the
# real stand's own decline over time. Lettosuo/Väriö left at 1010 -
# no equivalent real data checked for those sites.
parameters_p[100,] <- c(650, 1010, 1010) # no_trees

# Row 101 (2026-12-07): mycorrhized_fraction - fraction of the fine-root
# system colonized by ectomycorrhizal fungi (sugar_model.cpp's
# nitrogen_uptake()). Helmisaari et al. (2009, Tree Physiology 29:
# 445-456) - boreal Scots pine/Norway spruce sites including Juupajoki
# (Hyytiälä's own municipality): "all the short roots... were EcM",
# ">90% of all root tips in the organic layer were mycorrhizal". Same
# value applied to all three sites - no site-specific colonization data
# checked.
parameters_p[101,] <- c(0.90, 0.90, 0.90) # mycorrhized_fraction

# Row 102 (2026-12-08): stand_planting_year - used with the simulation's
# own calendar year (growth.cpp/actual_growth.cpp) to compute stand age,
# which now drives mycorrhiza_turnover_years dynamically (see
# mycorrhiza_turnover_years_from_age(), growth.cpp/CASSIA.h) instead of
# that parameter's own flat, static reading - orchimic task #12.
# Hyytiälä (Hyde)'s SMEAR II Scots pine stand was established in 1962
# (University of Helsinki SMEAR II site documentation,
# atm.helsinki.fi/smear/smear-ii) - real, confirmed. Lettosuo/Väriö left at
# the same value as a placeholder - no real establishment-year data on
# hand for either, same convention as several rows above (e.g.
# d_increment's Väriö placeholder).
parameters_p[102,] <- c(1962, 1962, 1962) # stand_planting_year

# Row 103 (2026-12-08): mycorrhiza_N_half_saturation - half-saturation
# constant (kg N) for nitrogen_transfer_from_mycorrhiza(), the fraction of
# mycorrhiza's available nitrogen (its own standing balance plus today's
# fresh capture) exported to the tree each day - orchimic task #17 fix,
# third version same day. Franklin (2014) eq. 13 defines this transfer as
# a pure N residual (uptake minus the fungus's own growth-N-cost), no
# sugar-payment term - replaces two earlier same-day attempts, both
# sugar-based (the original, and a false start that fed the standing
# balance through the sugar-calibrated constant, which isn't the right
# scale for a nitrogen quantity at all). No independent literature source
# for this specific constant. Swept against Wallander et al. (2001)'s
# observed ECM:fine-root standing-biomass ratio (1-2, the same real target
# mycorrhiza_turnover_years/task #12 uses) - but reaching that ratio this
# way only works by mycorrhiza retaining so much N (84%+) that the TREE's
# own N supply collapses, re-crashing root biomass back to the same
# problem fixed earlier the same day (confirmed: root held its full
# healthy ceiling, 1.2139 kg C/tree, through half_sat=3.0, then began
# dropping at 3.5, down to 0.09 kg C/tree - a ~93% collapse - by
# half_sat=12, which is where the ratio actually crosses into 1-2).
# Chosen value (3.0) is the largest tested that keeps root at its full
# ceiling - ratio stays at 0.20, well short of Wallander's 1-2, but that
# gap is left open rather than closed by trading away root's own health -
# closing it for real needs more total N captured (nitrogen_uptake()'s own
# capacity formula), not a different split of a fixed amount between
# mycorrhiza and the tree. See orchimic/TASKS.md task #17.
parameters_p[103,] <- c(3, 3, 3) # mycorrhiza_N_half_saturation

row.names(parameters_p) <- c("Q10.N", "Rm.NR", "Q10.S", "Rm.S", "Q10.R", "Rm.R", "sR0", "sRc", "growth.myco", "root.lifetime",
"HH0", "sH0", "LH", "LH0", "sHc", "sN0", "LN", "LN0", "sNc", "HN0", "sD0.Trad", "LD", "LD0", "sDc", "sDc.T.count",
"tau.Ee", "tau.El", "tau.We", "tau.Wl", "tau.GPP", "Uggla", "sB0", "sBc", "LB",
"cell.d.ew", "cell.d.lw", "cell.l.ew", "cell.l.lw", "cell.wall.density.ew", "cell.wall.density.lw",
"wall.thickness.ew", "wall.thickness.lw", "cell.volume.growth.per.day.ew", "cell.volumn.growth.per.day.lw",
"density_tree", "carbon_share", "D0", "h0", "n_age", "n_lenght", "h_increment", "SLA", "LR0", "b0_repo", "b1_repo", "b2_repo",
"lower_bound_needles", "lower_bound_phloem", "lower_bound_roots", "lower_bound_xylem_sh", "lower_bound_xylem_st",
"tau_emergancy_needles", "tau_emergancy_phloem", "tau_emergancy_roots", "tau_emergancy_xylem_sh", "tau_emergancy_xylem_st",
"lower_bound_W", "tau_emergancy", "uk_repo", "eki_repo", "stem_no", "diameter_start_day", "xylem_start_estimate",
"GPP_mean", "GPP_initial",
"tau_H", "tau_R", "tau_N", "sLc_litter", "theta_N_needles", "theta_N_roots", "theta_N_myco",
"retrans_needles", "retrans_roots", "retrans_myco",
"omega_litter", "alpha_litter", "xi_offset_litter", "root_turnover_years", "d_increment", "mycorrhiza_turnover_years",
"theta_N_bud", "theta_N_wall", "theta_N_height", "theta_N_all", "sM0", "sMc", "LM0", "nitrogen_balance0", "no_trees",
"mycorrhized_fraction", "stand_planting_year", "mycorrhiza_N_half_saturation")
save(parameters_p, file = paste0(data.direct, "/parameters_p.RData"))

######
## Splerling parameters_p
######
sperling_p <- data.frame(matrix(ncol = 3, nrow = 30))
names(sperling_p) <- c("Hyde", "Lettosuo", "Flakaliden_c")
sperling_p[1,] <- c(0.3246781, 0.40, 0.40) # starch0
sperling_p[2,] <- c(0.4184208, 0.35, 0.35) # sugar0
sperling_p[3,] <- c(0.03, NA, NA) # starch.needles0
sperling_p[4,] <- c(0.037, NA, NA) # starch.phloem0
sperling_p[5,] <- c(0.034, NA, NA) # starch.xylem.sh0
sperling_p[6,] <- c(0.166, NA, NA) # starch.xylem.st0
sperling_p[7,] <- c(0.057, NA, NA) # starch.roots0
sperling_p[8,] <- c(0.087, NA, NA) # sugar.needles0
sperling_p[9,] <- c(0.27, NA, NA) # sugar.phloem0
sperling_p[10,] <- c(0.014, NA, NA) # sugar.roots0
sperling_p[11,] <- c(0.0249, NA, NA) # sugar.xylem.sh0
sperling_p[12,] <- c(0.021, NA, NA) # sugar.xylem.st0
sperling_p[13,] <- sperling_p[14,] <- sperling_p[15,] <- sperling_p[16,] <- sperling_p[17,] <- sperling_p[29,] <- c(0.0, 0.0, 0.0) # Wala
sperling_p[18,] <- c(0.4211, 0.4211, NA) # carbon.sugar
sperling_p[19,] <- c(0.4444, 0.4444, NA) # carbon.starch
sperling_p[20,] <- sperling_p[21,] <- sperling_p[22,] <- sperling_p[23,] <- sperling_p[24,] <- sperling_p[30,] <- c(3, 3, 3) # alfa
sperling_p[25,] <- c(2, 2, 2) # tau.s
sperling_p[26,] <- c(2, 2, 2) # tau.t
sperling_p[27,] <- c(0.3246781, 0.40, 0.40) # starch00
sperling_p[28,] <- c(0.4184208, 0.35, 0.35) # sugar00
sperling_p[31,] <- c(3, NA, NA)   # Q10s As taken from a crop study for the tree study this model is based on I am assuming that these numbers can be generalised here as well
sperling_p[32,] <- c(1.8, NA, NA)  # Q10d As taken from a crop study for the tree study this model is based on I am assuming that these numbers can be generalised here as well
sperling_p[33,] <- c(0.23, NA, NA) # SCb kg C, just above lowest value in starch and sugar 15_16 -- JS notes
sperling_p[34,] <- c(0.41, NA, 0.35) # sugar.level, 23/9/2015, Sugar, starch and sugar 15_16 -- JS notes kg C, "assumed to equal SC at senescence"
sperling_p[35,] <- c(0.017, NA, NA) # Ad0.needles
sperling_p[36,] <- c(0.008, NA, NA) # Ad0.phloem
sperling_p[37,] <- c(2e-04, NA, NA) # Ad0.roots
sperling_p[38,] <- c(2e-04, NA, NA) # Ad0.xylem.sh
sperling_p[39,] <- c(0.047, NA, NA) # Ad0.xylem.st
sperling_p[40,] <- c(0.197, NA, NA) # lamda.needles
sperling_p[41,] <- c(0.05301, NA, NA) # lamda.phloem
sperling_p[42,] <- c(0.211, NA, NA) # lamda.roots
sperling_p[43,] <- c(0.00401, NA, NA) # lamda.xylem.sh
sperling_p[44,] <- c(0.00401, NA, NA) # lamda.xylem.st
sperling_p[45,] <- c(0.729, NA, NA) # delta.needles
sperling_p[46,] <- c(0.832, NA, NA) # delta.phloem
sperling_p[47,] <- c(0.853, NA, NA) # delta.roots
sperling_p[48,] <- c(0.762, NA, NA) # delta.xylem.sh
sperling_p[49,] <- c(0.294, NA, NA) # delta.xylem.st
sperling_p[50,] <- c(0.11, NA, NA) # percentage_needle_storage
sperling_p[51,] <- c(0.11, NA, NA) # percentage_phloem_storage
sperling_p[52,] <- c(0.11, NA, NA) # percentage_xylem_sh_storage
sperling_p[53,] <- c(0.11, NA, NA) # percentage_xylem_st_storage
sperling_p[54,] <- c(0.11, NA, NA) # percentage_roots_storage
sperling_p[55,] <- c(0.3, NA, NA) # myco.thresh

row.names(sperling_p) <- c("starch0", "sugar0", "starch.needles0", "starch.phloem0", "starch.xylem.sh0", "starch.xylem.st0", "starch.roots0",
                     "sugar.needles0", "sugar.phloem0", "sugar.roots0", "sugar.xylem.sh0", "sugar.xylem.st0",
                     "Wala.needles", "Wala.phloem", "Wala.xylem.sh", "Wala.xylem.st", "Wala.roots",
                     "carbon.sugar", "carbon.starch",
                     "alfa.needles", "alfa.phloem", "alfa.xylem.sh", "alfa.xylem.st", "alfa.roots",
                     "tau.s", "tau.t", "starch00", "sugar00", "Wala", "alfa", "Q10s", "Q10d", "SCb", "sugar.level",
                     "Ad0.needles", "Ad0.phloem", "Ad0.roots", "Ad0.xylem.sh", "Ad0.xylem.st",
                     "lamda.needles", "lamda.phloem", "lamda.roots", "lamda.xylem.sh", "lamda.xylem.st",
                     "delta.needles", "delta.phloem", "delta.roots", "delta.xylem.sh", "delta.xylem.st",
                     "percentage_needle_storage", "percentage_phloem_storage", "percentage_xylem_sh_storage", "percentage_xylem_st_storage", "percentage_roots_storage", "myco.thresh")

save(sperling_p, file = paste0(data.direct, "/sperling_p.RData"))

#######
## common_p parameters_p
#######

common_p <- data.frame(matrix(ncol = 16, nrow = 1))
# parameter of function g
common_p[1,1] <- 0.185 # a
# parameter of function g
common_p[1,2] <- 18.4	# b
# root temperature factor
common_p[1,3] <- 0 # TR0
# abs_zero
common_p[1,4] <- 273.15

# Soil water potential and conductance
# Duursma et al 2008 Table 2: A-hirzon (Note. wrong units), Right ones: H?ltt? et al. 2009 Table 2
common_p[1,5]<-4.14	# b.s
# H?ltt? et al. 2009 Table 2
common_p[1,6]<-0.62	#theetta.FC
# MPa H?ltt? et al. 2009 Table 2, note psi.s should be psi.e
common_p[1,7]<--680/10^6 # phi.e
# mol m-1 s-1 MPa-1, H?ltt? et al 2009, Table 2
common_p[1,8]<-24.5	# K.sat
#index (m root m-2), H?ltt? et al 2009
common_p[1,9]<-5300	# R.length
#kg mol-1, H?ltt? et al 2009
common_p[1,10]<-0.018	# M.H2O
#m, H?ltt? et al 2009
common_p[1,11]<-4.25*10^-3	# r.cyl
#m, H?ltt? et al 2009
common_p[1,12]<-3.0*10^-3	# r.root

#  to prevent from dividing with zero
common_p[1,13] <- 0.00000000000001 # ypsilon

# Growth respiration, share of growth
# Needles
common_p[1,14]<-0.35 # Rg.N
# Wood
common_p[1,15]<-0.3	# Rg.S
# Fine roots
common_p[1,16]<-0.35 # Rg.R

common_p[1,17]<-8.314 # gas.const
common_p[1,18]<-12.01	# M.C g / mol
common_p[1,19]<-1.008 # M.H
common_p[1,20]<-16 # M.O
common_p[1,21]<-2000000 # osmotic.sugar.conc Osmotic sugar concentration 2 MPa H?ltt? et al. 2000
common_p[1,22]<-0.02174605
common_p[1,23]<-1.95

names(common_p) <- c("a", "b", "TR0", "abs_zero", "b.s", "theetta.FC", "phi.e", "K.sat", "R.length",
                     "M.H20", "r.cyl", "r.root", "ypsilon", "Rg.N", "Rg.S", "Rg.R", "gas.const", "M.C", "M.H",
                     "M.O", "osmotic.sugar.conc", "m_N", "Uggla")
save(common_p, file = paste0(data.direct, "/common_p.RData"))

######
## Repola
######

# Equation's from J Repola, 2009

repo_p <- data.frame(matrix(ncol = 5, nrow = 1))
repo_p[1,1]<--6.303 # b0.repo
repo_p[1,2]<-14.472 # b1.repo
repo_p[1,3]<--3.976 # b2.repo
repo_p[1,4]<-0.109 # uk.repo
repo_p[1,5]<-0.118 # eki.repo
names(repo_p) <- c("b0.repo", "b1.repo", "b2.repo", "uk.repo", "eki.repo")
save(repo_p, file = paste0(data.direct, "/repo_p.RData"))

######
## Leap year
######
leap_years <- c(1952, 1956, 1960, 1964, 1968, 1972, 1976, 1980, 1984, 1988, 1992, 1996, 2004, 2008, 2012, 2016)
save(leap_years, file = paste0(data.direct, "/leap_years.RData"))

######
## Weather data for Hyde data between 2010 and 2019 - Timeseries data generated from the SPP model
######

# Included in the data, but RData generation done locally so not included in this file.

