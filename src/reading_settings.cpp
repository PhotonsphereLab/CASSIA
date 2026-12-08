#include "CASSIA.h"
using namespace Rcpp;

// Function to convert an Rcpp::List to a Settings struct
Settings parseSettings(Rcpp::List settingsList) {
  Settings settings;

  // Access elements by name and assign to struct
  settings.storage_reset = Rcpp::as<bool>(settingsList["storage_reset"]);
  settings.soil_water_reset = Rcpp::as<bool>(settingsList["soil_water_reset"]);
  settings.storage_grows = Rcpp::as<bool>(settingsList["storage_grows"]);

  settings.LN_estim = Rcpp::as<bool>(settingsList["LN_estim"]);
  settings.mN_varies = Rcpp::as<bool>(settingsList["mN_varies"]);

  settings.LD_estim = Rcpp::as<bool>(settingsList["LD_estim"]);
  settings.sD_estim_T_count = Rcpp::as<bool>(settingsList["sD_estim_T_count"]);

  settings.LH_estim = Rcpp::as<bool>(settingsList["LH_estim"]);
  settings.growth_decreases = Rcpp::as<bool>(settingsList["growth_decreases"]);
  settings.needle_mass_grows = Rcpp::as<bool>(settingsList["needle_mass_grows"]);
  settings.height_diameter_correction = Rcpp::as<bool>(settingsList["height_diameter_correction"]);
  settings.growth_proxy_height = Rcpp::as<bool>(settingsList["growth_proxy_height"]);
  settings.spinup_years = settingsList.containsElementNamed("spinup_years") ?
    Rcpp::as<int>(settingsList["spinup_years"]) : 0;
  settings.root_leaf_correction = Rcpp::as<bool>(settingsList["root_leaf_correction"]);
  settings.root_turnover = Rcpp::as<bool>(settingsList["root_turnover"]);
  settings.leaf_mass_correction = Rcpp::as<bool>(settingsList["leaf_mass_correction"]);
  settings.leaf_area_from_leaf_mass = Rcpp::as<bool>(settingsList["leaf_area_from_leaf_mass"]);
  settings.cone_turnover = Rcpp::as<bool>(settingsList["cone_turnover"]);
  // tau_H/tau_R/tau_N/sLc_litter/theta_N_*/retrans_* moved to
  // CASSIA_parameters (2026-11-09) - read in structures_read.cpp's
  // make_CASSIA_parameters() instead.

  settings.phloem_trigger = Rcpp::as<bool>(settingsList["phloem_trigger"]);
  settings.mycorrhiza = Rcpp::as<bool>(settingsList["mycorrhiza"]);
  settings.root_as_Ding = Rcpp::as<bool>(settingsList["root_as_Ding"]);

  settings.organ_level_sugar = Rcpp::as<bool>(settingsList["organ_level_sugar"]);
  settings.myco_model = Rcpp::as<bool>(settingsList["myco_model"]);
  settings.xylogensis_option = Rcpp::as<bool>(settingsList["xylogenesis"]);

  settings.environmental_effect_xylogenesis = Rcpp::as<bool>(settingsList["environment_effect_xylogenesis"]);

  settings.photosynthesis_as_input = Rcpp::as<bool>(settingsList["photosynthesis_as_input"]);
  settings.phydro = Rcpp::as<bool>(settingsList["ecoevolutionary"]);
  settings.fAPAR_Tian = Rcpp::as<bool>(settingsList["fAPAR_Tian"]);

  settings.photoparameters = Rcpp::as<int>(settingsList["photoparameters"]);
  settings.temp_rise = Rcpp::as<bool>(settingsList["temp_rise"]);
  settings.drought = Rcpp::as<bool>(settingsList["drought"]);
  settings.Rm_acclimation = Rcpp::as<bool>(settingsList["Rm_acclimation"]);

  settings.preles = Rcpp::as<bool>(settingsList["preles"]);
  settings.phydro = Rcpp::as<bool>(settingsList["phydro"]);

  settings.CASSIA_graphs = Rcpp::as<bool>(settingsList["CASSIA_graphs"]);
  settings.tests = Rcpp::as<bool>(settingsList["tests"]);
  settings.etmodel = Rcpp::as<bool>(settingsList["etmodel"]);
  settings.LOGFLAG = Rcpp::as<bool>(settingsList["LOGFLAG"]);

  settings.soil_moisture_effect_on_shoot = Rcpp::as<bool>(settingsList["soil_moisture_effect_on_shoot"]);
  settings.soil_moisture_effect_on_needles = Rcpp::as<bool>(settingsList["soil_moisture_effect_on_needles"]);
  settings.soil_moisture_effect_on_diameter = Rcpp::as<bool>(settingsList["soil_moisture_effect_on_diameter"]);
  settings.driver_N = Rcpp::as<std::vector<int>>(settingsList["driver_N"]);
  settings.driver_H = Rcpp::as<std::vector<int>>(settingsList["driver_H"]);
  settings.driver_D = Rcpp::as<std::vector<int>>(settingsList["driver_D"]);

  return settings;
}
