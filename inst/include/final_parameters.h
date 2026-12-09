#ifndef FINAL_PARAMETERS_H
#define FINAL_PARAMETERS_H

/*
 * CASSIA Structures
 */

struct CASSIA_parameters {
  double Q10_N;
  double Rm_N;
  double Q10_S;
  double Rm_S;
  double Q10_R;
  double Rm_R;
  double sR0;
  double sRc;

  // Mycorrhiza's own onset/cessation thresholds (2026-12-04), an exact
  // copy of sR0/sRc at the same default values per site - growth.cpp uses
  // these to accumulate a separate development-stage variable (state.sM)
  // and seasonal window (state.fM) for mycorrhiza, instead of reusing
  // root's state.sR/state.fR directly as it did before. Same values today
  // (so no behavioural change yet), but independently tunable - see
  // orchimic/TASKS.md task #9 (mycorrhiza's seasonal timing is currently
  // only root's borrowed timing; this is the parameter pair meant to let
  // it diverge, e.g. toward a later/autumn-shifted window).
  double sM0;
  double sMc;

  double growth_myco;

  // Root lifetime (years, Leppälammi-Kujansuu et al. 2014). Two roles:
  // growth.cpp's root_as_Ding = FALSE branch uses it as a growth-rate
  // denominator (LR = LR0/root_lifetime); actual_growth.cpp's
  // root_turnover litter calc uses it as the standing-pool turnover time
  // (1/root_lifetime spread over the May-Oct window). These were two
  // separate parameters (root_lifetime here, root_turnover_years =
  // 3 years for Hyde) until merged 2026-12-03 - same underlying
  // biological quantity (fine-root lifespan), no reason for the growth
  // equation and the litter equation to each fit their own number. Also
  // fills in real Lettosuo/Väriö values (2.01/2) where root_turnover_years
  // had none.
  double root_lifetime;

  double HH0;
  double sH0;
  double LH;
  double LH0;
  double sHc;
  double sN0;
  double LN;
  double LN0;
  double sNc;
  double HN0;
  double sD0_Trad;
  double LD;
  double LD0;
  double sDc;
  double sDc_T_count;
  double tau_Ee;
  double tau_El;
  double tau_We;
  double tau_Wl;
  double tau_GPP;
  double Uggla;
  double sB0;
  double sBc;
  double LB;
  double cell_d_ew;
  double cell_d_lw;
  double cell_l_ew;
  double cell_l_lw;
  double cell_wall_density_ew;
  double cell_wall_density_lw;
  double wall_thickness_ew;
  double wall_thickness_lw;
  double cell_volume_growth_per_day_ew;
  double cell_volume_growth_per_day_lw;
  double density_tree;
  double carbon_share;
  double D0;
  double h0;
  double n_age;
  double n_length;
  double h_increment;
  double d_increment; // ring-width equivalent of h_increment, for growth_proxy_height = FALSE (function_structures.h)
  double SLA;
  double LR0;

  // Mycorrhiza's own potential-growth rate scale (2026-12-04), the same
  // role LR0 plays for roots (LM = LM0/mycorrhiza_turnover_years, mirroring
  // LR = LR0/root_lifetime, growth.cpp) - previously growth.cpp's mycorrhiza
  // ceiling (state.ecto's potential, GM) reused LR directly, meaning no
  // amount of growth.myco-credited carbon could ever grow mycorrhiza past
  // roughly root's own rate: the ceiling, not the carbon credit, was the
  // binding constraint (confirmed empirically - sweeping growth.myco over
  // two orders of magnitude left realized growth completely unchanged).
  // LR0 itself has no independent literature source either (unsourced in
  // data-raw/building_data.R, same as LD0/LN0/LH0 - all originally fitted
  // via Excel Solver against real growth data, Schiestl-Aalto et al. 2015)
  // - LM0 is the same kind of quantity, fitted here against the
  // ECM:fine-root standing-biomass ratio (Wallander et al. 2001's observed
  // 1-2, also close to the disconnected Mycofon parameter set's own
  // optimal_root_fungal_biomass_ratio = 0.9) rather than against direct
  // growth-rate measurements, since none exist for this pool.
  double LM0;

  double mycorrhiza_threshold;
  double starch0;
  double sugar0;
  double starch_needles0;
  double starch_phloem0;
  double starch_xylem_sh0;
  double starch_xylem_st0;
  double starch_roots0;
  double sugar_needles0;
  double sugar_phloem0;
  double sugar_roots0;
  double sugar_xylem_sh0;
  double sugar_xylem_st0;
  double starch_needles00;
  double starch_phloem00;
  double starch_xylem_sh00;
  double starch_xylem_st00;
  double starch_roots00;
  double sugar_needles00;
  double sugar_phloem00;
  double sugar_roots00;
  double sugar_xylem_sh00;
  double sugar_xylem_st00;
  double Wala_needles;
  double Wala_phloem;
  double Wala_xylem_sh;
  double Wala_xylem_st;
  double Wala_roots;
  double carbon_sugar;
  double carbon_starch;
  double alfa_needles;
  double alfa_phloem;
  double alfa_xylem_sh;
  double alfa_xylem_st;
  double alfa_roots;
  double tau_s;
  double tau_t;
  double starch00;
  double sugar00;
  double Wala;
  double alfa;
  double Q10s;
  double Q10d;
  double SCb;
  double sugar_level;
  double Ad0_needles;
  double Ad0_phloem;
  double Ad0_roots;
  double Ad0_xylem_sh;
  double Ad0_xylem_st;
  double lambda_needles;
  double lambda_phloem;
  double lambda_roots;
  double lambda_xylem_sh;
  double lambda_xylem_st;
  double delta_needles;
  double delta_phloem;
  double delta_roots;
  double delta_xylem_sh;
  double delta_xylem_st;
  double lower_bound_needles;
  double lower_bound_phloem;
  double lower_bound_roots;
  double lower_bound_xylem_sh;
  double lower_bound_xylem_st;
  double tau_emergancy_needles;
  double tau_emergancy_phloem;
  double tau_emergancy_roots;
  double tau_emergancy_xylem_sh;
  double tau_emergancy_xylem_st;
  double percentage_needle_storage;
  double percentage_xylem_sh_storage;
  double percentage_xylem_st_storage;
  double percentage_phloem_storage;
  double percentage_roots_storage;
  double lower_bound_W;
  double tau_emergancy;
  double b0_repo;
  double b1_repo;
  double b2_repo;
  double uk_repo;
  double eki_repo;
  double stem_no;
  double m_R_tot;
  double diameter_start_day;
  double GPP_mean;
  double GPP_initial;

  // Pipe-model-family structural-balance correction exponents (Makela 1999
  // eqn 28) and litter-nitrogen parameters, moved here from Settings
  // 2026-11-09 so CASSIA_cpp()'s only non-toggle arguments are the big
  // parameter/common/etc. tables - see data-raw/building_data.R for
  // sources/references and R/data.R's parameters_p doc.
  double tau_H;
  double tau_R;
  double tau_N;
  double sLc_litter;

  // The tree's shared nitrogen_balance pool's initial value (2026-12-04) -
  // previously a bare `nitrogen_balance = 25` argument on CASSIA_cpp()
  // itself, the one initial-pool value not living in this table alongside
  // every other one (starch0/sugar0/etc., sperling_p). Moved here for the
  // same reason tau_H/tau_R/tau_N/sLc_litter above were (2026-11-09): a
  // real per-site initial condition belongs in the parameter table, not a
  // hardcoded one-size-fits-all literal in the R signature - confirmed
  // (development_notebooks/nitrogen_scenarios.Rmd) that sweeping this value
  // doesn't meaningfully test anything on its own anyway, since
  // nitrogen_uptake() (orchimic/TASKS.md task #1) swamps any starting
  // value within about a year regardless of where it began.
  double nitrogen_balance0;

  // Stand density (trees per hectare), used only as a per-hectare-to-
  // per-stem unit-conversion divisor (growth.cpp/CASSIA.cpp:
  // photosynthesis_per_stem = GPP / no_trees * 10000/1000) - not a
  // dynamic stand-density model (no self-thinning/mortality mechanism
  // exists anywhere in this codebase; stored as a plain double here like
  // every other parameter, cast to int where used). Previously a bare
  // `no_trees = 1010` default on CASSIA_cpp() itself, with the only place
  // `site` had any real effect anywhere in the model being a hardcoded
  // `if (site == "HF_China") no_trees <- 1044` override (2026-12-06) -
  // every other parameter already reads from position/row 1 of whatever
  // table is passed regardless of `site`, so that override was already
  // inconsistent with how the rest of the model treats `site` (which does
  // not otherwise select a parameter-table column at all - a separate,
  // larger limitation not addressed here). Moved into this table for the
  // same reason nitrogen_balance0 was: a real per-site value belongs here,
  // not a hardcoded literal/conditional in the R signature. Same value
  // (1010) applied to Hyde/Lettosuo/Väriö, matching the prior default;
  // HF_China's 1044 override is no longer applied automatically - pass a
  // parameters table with `no_trees` set to 1044 in its first column if
  // running that site specifically, the same way any other
  // not-really-`site`-selected parameter already has to be handled.
  double no_trees;

  // Fraction of the fine-root system colonized by ectomycorrhizal fungi
  // (sugar_model.cpp's nitrogen_uptake()) - when boolsettings.mycorrhiza
  // is TRUE, only the non-colonized (1 - mycorrhized_fraction) share of
  // root_biomass does its own direct N uptake, since the colonized share
  // relies on the fungal partner instead; when mycorrhiza is FALSE, the
  // full root system does its own uptake (no fungus to defer to) and
  // mycorrhized_fraction has no effect. Helmisaari et al. (2009, Tree
  // Physiology 29:445-456) - boreal Scots pine/Norway spruce sites
  // (including Juupajoki, Hyytiälä's own municipality): "all the short
  // roots... were EcM", ">90% of all root tips in the organic layer were
  // mycorrhizal". Same value applied to all three sites - no site-
  // specific colonization data checked.
  double mycorrhized_fraction;

  // Calendar year the stand was established (2026-12-08) - used with the
  // simulation's own current year to compute stand age, which now drives
  // mycorrhiza_turnover_years_from_age() (growth.cpp/CASSIA.h) instead of
  // the flat, static mycorrhiza_turnover_years reading below - orchimic
  // task #12. Hyde = 1962, Hyytiälä's real SMEAR II Scots pine stand
  // establishment year (University of Helsinki SMEAR II site
  // documentation); Lettosuo/Väriö share the same value as a placeholder,
  // no real establishment-year data on hand for either.
  double stand_planting_year;

  // Half-saturation constant (kg N) for nitrogen_transfer_from_mycorrhiza()
  // (sugar_model.cpp) - the fraction of mycorrhiza's available nitrogen
  // (standing balance + today's fresh capture) exported to the tree each
  // day, orchimic task #17 fix, 2026-12-08. No independent literature
  // source - fitted against Wallander et al. (2001)'s observed ECM:root
  // biomass ratio (1-2) instead, same target as mycorrhiza_turnover_years.
  double mycorrhiza_N_half_saturation;

  // theta_N_needles/roots/myco: kg N/kg C (2026-12-03) - multiply directly
  // against a kg-C growth/litter amount for kg N. Previously mg N/g dry
  // mass (the literature's own units); see data-raw/building_data.R.
  // Live-tissue values (growth N costs, gross litter N); retrans_* are
  // resorption on a concentration basis (2026-11-29, re-applied 2026-12-08).
  double theta_N_needles;
  double theta_N_roots;
  double theta_N_myco;
  double retrans_needles;
  double retrans_roots;
  double retrans_myco;

  // Needle litter timing (2026-11-10): skew-normal over day-of-year,
  // replacing the earlier sLc_litter/fS^2-accumulator design - see
  // development_notebooks/leaf_mass_correction.Rmd Sect. 5.1. omega/alpha
  // fitted once against 2006-2016 Hyytiala litter-trap data; xi_offset is
  // added to the prior year's fS<0.5 crossing day each year (actual_growth.cpp).
  double omega_litter;
  double alpha_litter;
  double xi_offset_litter;

  // Mycorrhizal turnover time (years), actual_growth.cpp's root_turnover
  // daily litter fraction. 2026-12-03, Meyer et al. (2010).
  double mycorrhiza_turnover_years;

  // sugar_model.cpp's nitrogen_storage(): tissue N-content capacity
  // thresholds (kg N/kg C), one per organ, now real parameters instead of
  // hardcoded literals - needles/roots/mycorrhiza reuse the existing
  // theta_N_needles/theta_N_roots/theta_N_myco above rather than a
  // separate number. 2026-12-03.
  double theta_N_bud;
  double theta_N_wall;
  double theta_N_height;
  double theta_N_all;
};

struct CASSIA_common {
  double a;
  double b;
  double TR0;
  double abs_zero;
  double b_s;
  double theetta_FC;
  double phi_e;
  double K_sat;
  double R_length;
  double M_H20;
  double r_cyl;
  double r_root;
  double ypsilon;
  double Rg_N;
  double Rg_S;
  double Rg_R;
  double gas_const;
  double M_C;
  double M_H;
  double M_O;
  double osmotic_sugar_conc;
  double m_N;
  double Uggla;
};

struct CASSIA_ratios {
  double form_factor;
  double needle_fineroot_ratio;
  double sapwood_share;
  double height_growth_coefficient;
  double diameter_growth_coefficient;
  double height_growth_coefficient_max;
  double height_growth_coefficient_min;
  double diameter_growth_coefficient_max;
  double diameter_growth_coefficient_min;
};

struct phydro_canopy_parameters {
  // Photosynthesis
  double alpha; // Cost for photosynthesis
  double gamma; // Cost for water
  double infra_translation; // Conversion from area biomass ratio to nitrogen price
  double kphio; // Quantum yield
  double rd; // Dark respiration
  double a_jmax; // Nitorgen to jmax ratio

  double p50_leaf;        ///< Leaf or whole-plant hydraulic vulnerability [MPa] (calculated from Xylem P50 and Safety margin)
  double K_leaf;          ///< Leaf conductivity [m]
  double b_leaf;          ///< Shape parameter of leaf vulnerabilty curve [-]
  double cbio;            // kg biomass per mol CO2 = 12.011 gC / mol CO2 * 1e-3 kgC/gC * 2.04 kg biomass/kg

  // Environment
  int n_layers;
  double total_crown_area;
  std::vector<double> z_star;
  std::vector<double> fapar_tot;
  std::vector<double> canopy_openness;

  // Canopy
  double m;
  double n;
  double zm_H; // qm, zm_H Precomputed Geometric parameters
  double qm;
  double fg; // fg upper canopy gap fraction
  double k_light;

  // Weather
  double tau_weather;
  double dt;
};

/*
 * PRELES structure
 */

//struct p1 {
//  double soildepth = 413.0;
//  double ThetaFC = 0.45;
//  double ThetaPWP = 0.118;
//  double tauDrainage = 3.0;
//};

//  GPP model
//struct p2 {
//  double beta = 0.7457;
//  double tau = 10.93;
//  double S0 = -3.063;
//  double Smax = 17.72;
//  double kappa = -0.1027;
//  double gamma = 0.03673;
//  double soilthres = 0.7779; // used for fW with ETmodel = 2 | 4 | 6
//  double bCO2 = 0.5; // used for fW with ETmodel = 1 | 3 | 5
//  double xCO2 = -0.364; // used for fW with ETmodel = 1 | 3 | 5;
//  double t0 = -999; // Birch phenology parameters: 26th Feb = 57 DOY
//  double tcrit = -999; // (Linkosalo et al)           1.5 C
//  double tsumcrit = -999; //                                 134  C
//};

// ET-model
//struct p3 {
//  double beta = 0.2715;
//  double kappa = 0.8351;
//  double chi = 0.07348;
//  double soilthres = 0.9996; // used for fW with ETmodel = 2 | 4
//  double nu = 0.4428;
//};

// Rain and Snow models: interception and melting of snow
//struct p4 {
//  double MeltCoef = 1.2;
  // double Ifrac;
  //  double I0 = 0.33;
  //  double CWmax = 4.970496;
  //  double SnowThreshold = 0.0;
  //  double T_0 = 0.0;
  //};

// Storage components
//struct p5 {
//  double SW = 160.0; // Soilw water at beginning
//  double CW = 0.0; // Canopy water
//  double SOG = 0.0; // Snow on Ground
//  double S = 20.0; // State of temperature acclimation
//};

//struct p6 {
//  double cvGPP; // Coefficients of variation for GPP, ET and SW
//  double cvET;  // Used in MCMC-calibration only
//  double cvSW;
//};

struct p7 {
  double a = 0.1; // gradient
  double b = 0; // intercept
};

#endif
